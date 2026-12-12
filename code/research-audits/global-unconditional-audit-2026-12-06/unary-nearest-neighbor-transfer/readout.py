"""Bind completed native certificates and verify original-coordinate words only."""
from fractions import Fraction as F
from pathlib import Path
import json,struct,time
import exact as e
from record_io import digest,write

def load(p):return json.loads(Path(p).read_text())
def header(path,case,coset,record,parameter_hash):
    n,p=case['n'],case['p'];size=136+12*n
    with path.open('rb') as f:data=f.read(size)
    assert len(data)==size and data[:8]==b'NNTBL001'
    words=struct.unpack_from('<10I',data,8)
    assert words==(1,record['case_index'],record['coset_index'],record['first_index'],n,p,3,n,record['first_digit']%(1<<32),0)
    cells,offers=struct.unpack_from('<QQ',data,48);assert cells==record['cells'] and offers==record['transition_offers']
    assert data[64:128].decode('ascii')==parameter_hash
    lengths=struct.unpack_from('<'+'I'*n,data,128);assert list(lengths)==list(map(len,coset['digits']))
    offsets=struct.unpack_from('<'+'Q'*(n+1),data,128+4*n);assert offsets[0]==0 and offsets[-1]==cells
    assert all(offsets[i+1]-offsets[i]==2*p*lengths[i] for i in range(n))
    assert path.stat().st_size==record['table_bytes']==size+12*cells and record['payload_bytes']==12*cells
    return size

def readout(panel,preparation,backend,run,panel_hash,preparation_hash,backend_hash):
    begun=time.monotonic();run=Path(run);parameter_hash=digest(run/'parameters.txt')
    assert preparation['status']=='COMPLETE' and preparation['panel_sha256']==panel_hash
    assert parameter_hash==preparation['parameters_sha256']==backend['parameters_sha256']
    assert backend['status'] in ('COMPLETE','BUDGET','ERROR');cases=preparation['cases']
    expected=[]
    for case in cases:
        for coset in case['cosets']:
            for fi,z in enumerate(coset['digits'][0]):expected.append((case['input']['index'],coset['index'],fi,z))
    done=backend['completed_contexts'];assert 0<=done<=len(expected)==backend['expected_contexts']
    refs=[];per_case=[[] for _ in cases];work=dict(verified_words=0,original_gram_terms=0,coordinate_matrix_terms=0,table_header_bytes=0,hashed_table_bytes=0)
    for index in range(done):
        name=f'context_{index:04d}.json';path=run/name;record=load(path)
        ci,oi,fi,z=expected[index];case=cases[ci];coset=case['cosets'][oi];n,p=case['n'],case['p']
        assert record['index']==index and (record['case_index'],record['coset_index'],record['first_index'],record['first_digit'])==(ci,oi,fi,z)
        assert record['representative']==coset['representative'] and record['table']==f'table_{index:04d}.bin'
        table=run/record['table'];work['table_header_bytes']+=header(table,case,coset,record,parameter_hash)
        ref=dict(index=index,path=name,sha256=digest(path),table=record['table'],table_sha256=digest(table),table_bytes=table.stat().st_size)
        work['hashed_table_bytes']+=table.stat().st_size
        terms=record['terminal_costs'];assert len(terms)==len(coset['digits'][-1])
        finite=[(x,k) for k,x in enumerate(terms) if x is not None]
        if not finite:
            assert all(record[k] is None for k in ('minimum','terminal_state','path_states','numerator_word'))
        else:
            minimum,k=min(finite);terminal=(coset['target_syndrome']*len(terms)+k)*2+1
            assert record['minimum']==minimum and record['terminal_state']==terminal
            nums=record['numerator_word'];states=record['path_states'];assert len(nums)==len(states)==n and any(nums)
            digits=[];syndrome=0;epsilon=0
            for i,(numerator,state) in enumerate(zip(nums,states)):
                assert numerator in coset['numerators'][i];digit=coset['numerators'][i].index(numerator);zz=coset['digits'][i][digit];digits.append(zz)
                syndrome=(syndrome+case['syndrome'][i]*zz)%p;epsilon=int(epsilon or numerator!=0)
                assert state==(syndrome*len(coset['digits'][i])+digit)*2+epsilon
            assert digits[0]==z and nums[0]==coset['numerators'][0][fi] and states[-1]==terminal
            scaled=3*sum(t*t for t in nums)+2*sum(nums[i]*nums[i-1] for i in range(1,n))-2*nums[0]*nums[-1]
            assert scaled==minimum and all(abs(t)<=3*p for t in nums)
            physical=[F(t,p) for t in nums];bi=e.mat(case['B_inverse']);word=e.col(bi*e.mat([[t] for t in physical]),0)
            assert all(t.denominator==1 for t in word);word=[int(t) for t in word]
            g=e.mat(case['input']['G']);energy=e.energy(g,word);assert energy==F(minimum,p*p)>0
            assert e.col(e.mat(case['input']['B'])*e.mat([[t] for t in word]),0)==tuple(physical)
            ref.update(original_word=word,energy=energy,physical_numerators=nums)
            work['verified_words']+=1;work['original_gram_terms']+=n*n;work['coordinate_matrix_terms']+=2*n*n
        refs.append(ref);per_case[ci].append((record,ref))
    output=[]
    for ci,case in enumerate(cases):
        source=case['input'];initial=case['incumbent'];upper=F(initial['energy']);word=initial['word'];physical=initial['physical'];best_context=None
        best_scaled=None;best_seen=None;best_terminal=None
        for rec,ref in per_case[ci]:
            if rec['minimum'] is None:assert not rec['improves_incumbent'];continue
            energy=F(ref['energy']);assert rec['improves_incumbent']==(energy<upper)
            if energy<upper:upper=energy;word=ref['original_word'];physical=[F(t,case['p']) for t in rec['numerator_word']]
            if best_scaled is None or rec['minimum']<best_scaled:best_scaled=rec['minimum'];best_seen=rec['index'];best_terminal=rec['terminal_state']
        complete=len(per_case[ci])==case['context_count'];summary=backend['cases'][ci]
        assert summary['case_index']==ci and summary['completed_contexts']==len(per_case[ci]) and summary['expected_contexts']==case['context_count']
        assert summary['minimum']==best_scaled and summary['context_index']==best_seen and summary['terminal_state']==best_terminal
        if complete:
            assert best_seen is not None and F(best_scaled,case['p']**2)<=F(initial['energy'])
            chosen=next(ref for rec,ref in per_case[ci] if rec['index']==best_seen)
            upper=F(chosen['energy']);word=chosen['original_word'];physical=[F(t,case['p']) for t in chosen['physical_numerators']];best_context=best_seen
            lower=upper;status='EXACT'
        else:lower=F(source['inherited_lower']);status='UNKNOWN'
        assert lower<=upper and e.energy(e.mat(source['G']),word)==upper
        result=dict(index=ci,id=source['id'],status=status,lower=lower,upper=upper,word=word,physical=physical,complete=complete,
                    completed_contexts=len(per_case[ci]),expected_contexts=case['context_count'],minimum_context=best_context)
        write(run/f'readout_case_{ci}.json',e.encode(dict(panel_sha256=panel_hash,preparation_sha256=preparation_hash,backend_sha256=backend_hash,result=result)))
        output.append(result)
    status='COMPLETE' if backend['status']=='COMPLETE' and done==len(expected) and all(c['complete'] for c in output) else 'PARTIAL'
    result=dict(status=status,panel_sha256=panel_hash,preparation_sha256=preparation_hash,backend_sha256=backend_hash,parameters_sha256=parameter_hash,
                cases=output,contexts=refs,work=work,seconds=time.monotonic()-begun)
    result['max_recorded_numeric_bits']=e.bits(result);return e.encode(result)
