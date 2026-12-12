"""Frozen arithmetic replay and direct ideal checks; no solver import or rerun."""
from pathlib import Path
from hashlib import sha256
from itertools import product
import json,re,subprocess,time
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def main():
    started=time.monotonic()
    freeze=json.loads((HERE/'freeze.json').read_text())
    for name,h in freeze['sha256'].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest()==h
    result=json.loads((HERE/'results.json').read_text())
    process=json.loads((HERE/'process.json').read_text())
    comparison=json.loads((HERE/'comparison.json').read_text())
    assert json.loads(process['stdout'])==result and process['returncode']==0
    archive={}
    for line in (HERE/'original_check.out').read_text().splitlines():
        match=re.match(r'^(F|E|FE) cutoff (\d+) denominator (\d+) cosets (\d+) center_pass (\d+) DFS_nodes (\d+)$',line)
        if match:
            name,*v=match.groups();archive[name]={'header':list(map(int,v))}
        elif line.startswith('  signed ') and archive:
            archive[name]['theta']=list(map(int,line.split()[1:]))
        elif line.startswith('  integral ') and archive:
            archive[name]['integral']=list(map(int,line.split()[1:]))
    gp=['check(ok,msg)=if(!ok,error(msg));','K=nfinit(x^64+1);z=Mod(x,K.pol);',
        'P=vector(4,j,idealhnf(K,257,z-[9,248,200,57][j]));',
        'UF=idealdiv(K,idealmul(K,P[1],P[2]),idealmul(K,P[3],P[4]));',
        'UE=idealdiv(K,idealmul(K,P[1],P[4]),idealmul(K,P[3],P[2]));',
        'II=[UF,UE,idealmul(K,UF,UE)];',
        'AA=[idealmul(K,P[1],P[2]),idealmul(K,P[1],P[4]),idealpow(K,P[1],2)];']
    totals={};cases=[]
    for i,c in enumerate(result['cases']):
        old=archive[c['name']];w=c['work'];cap=c['cutoff'];N=257**2
        assert c['theta']==old['theta'] and c['integral_theta']==old['integral']
        assert [c[k] for k in ('cutoff','denominator','cosets','center_pass')]==old['header'][:4]
        polynomial=[1]+[0]*cap
        for _ in range(64):
            polynomial=[polynomial[e]+(2*polynomial[e-1] if e>=1 else 0)+(2*polynomial[e-4] if e>=4 else 0) for e in range(cap+1)]
        ball=sum(polynomial);tasks=(c['center_pass']-1)//128;sites=1 if c['name']=='FE' else 2
        assert w['fractional_nodes']==old['header'][4]-ball
        assert w['fractional_child_attempts']==w['fractional_cap_rejects']+w['fractional_nodes']-tasks
        assert w['fractional_syndrome_updates']==sites*(w['fractional_nodes']-tasks)
        assert w['initial_syndrome_coefficients']==64*sites*tasks
        assert w['dp_transition_attempts']==5*w['dp_active_states']==w['dp_energy_rejects']+w['dp_updates']
        assert w['dp_created_states']==w['dp_witness_codes_stored']
        assert w['dp_cells_scanned']==w['dp_count_cells_cleared']==64*(cap+1)*N
        assert w['dp_cells_initialized']==4*(cap+1)*N
        assert w['ids_scanned']==w['orbit_marks']==N
        assert w['representatives']==517 and w['centered_coefficients']==64*517
        assert w['witness_root_checks']==64-sites
        assert w['witness_coefficient_checks']==64*(1+w['witness_root_checks'])
        mu=next(e for e in range(1,cap+1) if c['theta'][e])
        assert c['minimum']==mu and c['signed_minimum_count']==c['theta'][mu]
        numerator=c['witness_numerator'];d=c['witness_denominator']
        assert sum(a*a for a in numerator)==mu*d*d and d==c['denominator']
        word='+'.join(f'({a})*z^{j}' for j,a in enumerate(numerator) if a)
        gp += [f'w=({word})/{d};',
               f'check(idealadd(K,II[{i+1}],w)==II[{i+1}],"literal membership");',
               f'check(idealintersect(K,II[{i+1}],matid(64))==AA[{i+1}],"zero fiber");',
               f'check(idealnorm(K,AA[{i+1}])==66049,"index");',
               f'check(trace(w*subst(lift(w),x,1/z))/64=={mu},"energy");']
        assert sum(c[k] for k in ('preprocessing_seconds','dp_seconds','fractional_seconds','verification_seconds'))<=c['total_seconds']+2e-6
        for k,v in w.items():totals[k]=totals.get(k,0)+v
        cases.append({'name':c['name'],'theta':c['theta'],'minimum':mu,'zero_DFS_replaced':ball})
    gp += ['print("PASS");quit;']
    checked=subprocess.run(['gp','-fq','-s','600000000'],input='\n'.join(gp)+'\n',text=True,capture_output=True,timeout=15)
    attempts_path=HERE/'independent_pari_attempts.json'
    attempts=json.loads(attempts_path.read_text()) if attempts_path.exists() else [
        {'status':'CHECKER_SETUP_FAILURE','reason':'Initial independent control used the default 8 MB PARI stack, which overflowed, and conj(POLMOD), which GP rejects. No solver was rerun. Corrected to an explicit 600 MB stack and cyclotomic substitution x -> 1/x.'}]
    attempts.append({'returncode':checked.returncode,'stdout':checked.stdout,'stderr':checked.stderr})
    attempts_path.write_text(json.dumps(attempts,indent=2)+'\n')
    assert checked.returncode==0 and not checked.stderr and checked.stdout=='PASS\n',(checked.stdout,checked.stderr)
    expected={'dp_cells_scanned':67634176,'dp_transition_attempts':86597640,'dp_energy_rejects':52952218,'dp_updates':33645422,'dp_created_states':17763055,'fractional_nodes':443205,'fractional_child_attempts':10911989,'fractional_cap_rejects':10468944}
    assert all(totals[k]==v for k,v in expected.items())
    words=[]
    for j,u in product(range(64),(-2,-1,1,2)):
        word=[0]*64;word[j]=u;words.append(word)
    for signs in product((-1,1),repeat=5):
        word=[0]*64
        for j,u in zip((0,15,31,47,63),signs):word[j]=u
        words.append(word)
    for word in words:
        code=0
        for j,u in enumerate(word):
            if u:code=512*code+4*(j+1)+{-2:0,-1:1,1:2,2:3}[u]
        assert code<2**45
        decoded=[0]*64
        while code:
            code,digit=divmod(code,512);j,sign=divmod(digit,4)
            assert 1<=j<=64 and decoded[j-1]==0
            decoded[j-1]=(-2,-1,1,2)[sign]
        assert decoded==word
    assert 4*6*257**2*8==12681408
    assert sum(c['total_seconds'] for c in result['cases'])<=result['whole_program_seconds']+1e-6
    assert result['whole_program_seconds']<=process['elapsed_seconds']==comparison['compile_excluded_executable_wall_seconds']
    return {'status':'PASS','scope':'Frozen arithmetic/accounting replay and direct PARI ideal checks; no solver timing rerun.',
            'cases':cases,'literal_ideal_and_zero_fiber_checks':True,'packed_word_controls':len(words),
            'freeze_hashes_checked':len(freeze['sha256']),'totals':expected,
            'dense_array_bytes':12681408,'recorded_wall_seconds':process['elapsed_seconds'],
            'recorded_internal_seconds':result['whole_program_seconds'],
            'checker_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),'seconds':time.monotonic()-started}
if __name__=='__main__':
    out=main();(HERE/'independent_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
