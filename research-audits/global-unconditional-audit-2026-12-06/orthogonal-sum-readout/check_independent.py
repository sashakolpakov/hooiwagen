"""Independent projector/index, primitive-child, and bounded-recognizer audit."""
import copy,hashlib,importlib.util,json,sys,time
from fractions import Fraction as F
from math import gcd,lcm
from pathlib import Path
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;OLD=ROOT/'arithmetic-rounded-products'
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module
u=load('independent_original_matrix_helpers',OLD/'check_independent.py')
v=load('independent_sparse_unary_verifier',ROOT/'sparse-factor-unary-theta/check_independent.py')
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def vec(a):return [int(x) for row in u.ints(a).tolist() for x in row]
def orbit(j,w,n):
    cols=[]
    for _ in range(n):cols.append(vec(w));w=j*w
    return u.mat(list(zip(*cols)))
def image_hnf(p):
    rr=[row for row in u.ints(p).transpose().hnf().tolist() if any(row)]
    return u.mat(list(zip(*rr)))
def division_count(z):
    a=z[0];steps=0
    for b in z[1:]:
        if not b:continue
        while b:a,b=b,a-(a//b)*b;steps+=1
        a=abs(a)
    return steps
def check_result(data,r,completed=True):
    inp=data['input'];n=int(inp['n']);d=2*n;g0=u.mat(inp['G']);j=u.mat(inp['J']);basis=u.mat(data['U'])
    assert g0==g0.transpose();u.ldl(g0);u.ints(j);u.ints(basis);assert abs(basis.det())==1
    assert j.transpose()*g0*j==g0 and u.mpow(j,n)==-u.eye(d)
    den=lcm(*(x.denominator for row in u.rows(g0) for x in row));g=den*g0;u.ints(g)
    assert r['n']==n and r['metric_denominator']==den and r['energy_content']==u.content(g)
    assert r['status'] in ('EXACT','UNKNOWN')
    energies=[int(u.energy(g,u.col(basis,k))) for k in range(d)];seed=min(range(d),key=lambda k:energies[k])
    assert r['initial_basis_energies']==energies and r['initial_index']==seed
    best=energies[seed];bestword=u.col(basis,seed)
    def accept(word):
        nonlocal best,bestword
        u.ints(word);assert any(vec(word));en=u.energy(g,vec(word))
        if en<best:best=int(en);bestword=vec(word)
    attempts=r['attempts'];assert len(attempts)<=d;selected=None
    for k,rec in enumerate(attempts):
        w=u.vector(u.col(basis,k));vv=orbit(j,w,n);assert vv.rank()==n
        pp=vv*(vv.transpose()*g*vv).inv()*vv.transpose()*g
        assert pp*pp==pp and pp.transpose()*g==g*pp and pp*j==j*pp
        pd=lcm(*(x.denominator for row in u.rows(pp) for x in row))
        assert rec==dict(column=k,orbit_rank=n,projector_denominator=pd,integral=pd==1)
        if pd==1:
            assert k==len(attempts)-1;selected=pp
    assert r['counts']['projector_attempts']==len(attempts)
    details=dict(id=data['id'],status=r['status'],projectors=len(attempts),children=len(r['children']),recognizers=[],normalization_contents=[])
    if selected is None:
        assert 'selected_projector' not in r and 'split' not in r and not r['children'] and r['status']=='UNKNOWN'
        if completed:assert len(attempts)==d and r['phase']=='finished'
    else:
        assert r['selected_column']==len(attempts)-1 and u.mat(r['selected_projector'])==selected
    if 'split' in r:
        assert selected is not None;split=r['split'];ps=[selected,u.eye(d)-selected]
        bb=[u.mat(a) for a in split['image_bases']];assert len(bb)==2
        for p,b in zip(ps,bb):
            u.ints(b);assert b.nrows()==d and b.ncols()==n and b==image_hnf(p) and p*b==b
        t=u.hs(*bb);ti=t.inv();u.ints(ti)
        assert abs(t.det())==1 and t==u.mat(split['completion']) and ti==u.mat(split['completion_inverse'])
        assert bb[0].transpose()*g*bb[1]==u.mat([[0]*n for _ in range(n)])
        jt=ti*j*t;u.ints(jt);assert jt==u.mat(split['transported_action'])
        assert all(jt[a,b]==0 for a in range(d) for b in range(d) if (a<n)!=(b<n))
        assert len(r['children'])<=2
        for ci,child in enumerate(r['children']):
            assert child['index']==ci;projected=ps[ci]*basis
            es=[int(u.energy(g,u.col(projected,k))) for k in range(d)]
            chosen=min((k for k in range(d) if es[k]>0),key=lambda k:es[k])
            assert child['projected_energies']==es and child['chosen_column']==chosen
            coords=ti*u.vector(u.col(projected,chosen));u.ints(coords)
            assert all(coords[k,0]==0 for k in range(d) if not ci*n<=k<(ci+1)*n)
            z=[int(coords[ci*n+k,0]) for k in range(n)];divisor=gcd(*z);zp=[x//divisor for x in z]
            assert child['coordinates']==z and child['coordinate_gcd']==divisor and child['primitive_coordinates']==zp
            q=u.mat(child['row_completion']);s=u.mat(child['column_completion']);u.ints(q);u.ints(s)
            assert q*s==u.eye(n) and abs(q.det())==1 and q*u.vector(zp)==u.vector([1]+[0]*(n-1)) and u.col(s,0)==zp
            assert child['bezout_divisions']==division_count(zp)
            bp=bb[ci]*s;gp=bp.transpose()*g*bp;action=s.inv()*u.mat([[jt[ci*n+a,ci*n+b] for b in range(n)] for a in range(n)])*s
            u.ints(gp);u.ints(action);assert bp==u.mat(child['basis']) and gp==u.mat(child['gram']) and action==u.mat(child['action'])
            assert j*bp==bp*action and action.transpose()*gp*action==gp and u.mpow(action,n)==-u.eye(n)
            content=gcd(*(int(x) for row in gp.tolist() for x in row));gn=gp/content;u.ints(gn)
            assert content>0 and child['content']==content
            expected=dict(id=data['id']+f'/child-{ci}',G=child['normalized_input']['G'],J=child['normalized_input']['J'])
            assert child['normalized_input']==expected and u.mat(expected['G'])==gn and u.mat(expected['J'])==action
            det=gn.det();grid=u.content(gn);bound=child['cheap_bound'];lb=bound['lower_bound']
            assert u.Q(bound['determinant'])==u.Q(det) and bound['energy_content']==grid and lb%grid==0 and (lb-grid)**n<det<=lb**n
            assert child['scaled_lower_bound']>=content*lb
            details['normalization_contents'].append(content);accept(u.vector(u.col(bp,0)))
        # The producer prepares both components before any recognizer call.
        if any(c['status']!='PREPARED' for c in r['children']):assert len(r['children'])==2
        calls=0
        for ci,child in enumerate(r['children']):
            low=child['content']*child['cheap_bound']['lower_bound'];status=child['status']
            if status=='PREPARED':
                assert not completed and 'recognition' not in child and child['scaled_lower_bound']==low
                continue
            if low>=best:
                assert status=='RESOLVED_BY_BOUND' and 'recognition' not in child and child['scaled_lower_bound']==low
                continue
            calls+=1
            if 'recognition' not in child:
                assert not completed and status=='RECOGNIZING' and child['scaled_lower_bound']==low
                continue
            call=child['recognition'];record=call.get('record');process=call['process']
            normal=bool(process['returncode']==0 and not process['timed_out'] and record and record.get('process_status')=='PASS')
            result=record['result'] if normal else call.get('checkpoint')
            detail=dict(child=ci,normal_completion=normal,process_returncode=process['returncode'],timed_out=process['timed_out'])
            if result and not result.get('malformed'):
                detail['verification']=v.verify_record(child['normalized_input'],result,normal)
                word=result.get('witness',result.get('seed'))
                if word is not None:accept(u.mat(child['basis'])*u.vector(word))
            if normal and result['status']=='EXACT':
                assert status=='EXACT' and child['normalized_minimum']==result['minimum']
                assert child['scaled_minimum']==child['scaled_lower_bound']==child['content']*result['minimum']
            else:assert status=='UNKNOWN' and child['scaled_lower_bound']==low
            details['recognizers'].append(detail)
        assert r['counts']['unary_calls']==calls
        if completed:
            assert len(r['children'])==2 and all(c['status'] not in ('PREPARED','RECOGNIZING') for c in r['children']) and r['phase']=='finished'
            resolved=all(c['scaled_lower_bound']>=best for c in r['children'])
            assert (r['status']=='EXACT')==resolved
        if r['status']=='EXACT':
            assert len(r['children'])==2 and all(c['scaled_lower_bound']>=best for c in r['children'])
            assert r['scaled_minimum']==best and u.Q(r['minimum'])==F(best,den)
    else:
        assert not r['children'] and r['status']=='UNKNOWN'
        if completed:assert selected is None
    assert r['counts']['image_hnfs']==(2 if 'split' in r else 0)
    assert r['counts']['primitive_completions']==r['counts']['content_normalizations']==len(r['children'])
    assert r['counts']['projected_column_energies']==d*len(r['children'])
    assert r['counts']['bezout_divisions']==sum(c['bezout_divisions'] for c in r['children'])
    if 'split' not in r:assert r['counts']['unary_calls']==0
    inc=r['incumbent'];assert inc['scaled_energy']==best and u.Q(inc['energy'])==F(best,den)
    assert inc['witness']==[int(x) for x in bestword] and u.energy(g,inc['witness'])==best and any(inc['witness'])
    details['incumbent']=best;details['original_metric_incumbent']=str(F(best,den))
    return details

def check_inputs(panel):
    oldpanel=json.loads((OLD/'panel.json').read_text());u.check_panel(oldpanel)
    assert len(panel['cases'])==len(oldpanel['cases'])==8
    for index,(data,original) in enumerate(zip(panel['cases'],oldpanel['cases'])):
        assert set(data)=={'id','input','U','source'} and data['id']==original['id'] and data['input']==original
        path=OLD/f'run/case_{index}.json';record=json.loads(path.read_text());r=record['result'];source=data['source']
        assert record['process_status']=='PASS' and record['input_sha256']==sha(OLD/'panel.json')
        assert data['U']==r['preparation']['U']
        assert source['input_panel_sha256']==sha(OLD/'panel.json') and source['case_sha256']==sha(path) and source['case_path']==str(path.relative_to(ROOT))
        process=json.loads((OLD/f'run/case_{index}_process.json').read_text())
        assert source['old_metric_preparation_seconds']==r['preparation']['seconds'] and source['old_worker_process_seconds']==process['seconds']
        assert source['old_lll_complete']==r['preparation']['lll_complete'] and source['old_unimodular_verified']==r['preparation']['unimodular_verified']
    assert panel['inherited_fixture_and_seal_seconds']==json.loads((OLD/'freeze_process.json').read_text())['seconds']

def main():
    started=time.perf_counter();out=Path(sys.argv[1]);panelpath=HERE/'panel.json';panel=json.loads(panelpath.read_text());check_inputs(panel)
    report=json.loads((out/'results.json').read_text());assert len(report['cases'])==8
    assert report['inherited_metric_preparation_seconds']==sum(x['source']['old_metric_preparation_seconds'] for x in panel['cases'])
    assert report['inherited_full_worker_process_seconds']==sum(x['source']['old_worker_process_seconds'] for x in panel['cases'])
    assert report['inherited_fixture_and_seal_seconds']==panel['inherited_fixture_and_seal_seconds'] and report['inherited_cost_scope']==panel['inherited_cost_scope']
    checks=[];complete=[];partial=False
    for index,(entry,data) in enumerate(zip(report['cases'],panel['cases'])):
        assert entry['id']==data['id'];record=entry.get('record')
        normal=bool(record and not record.get('malformed') and record.get('process_status')=='PASS')
        if not normal:record=entry.get('checkpoint');partial=True
        if record and not record.get('malformed'):
            assert record['id']==data['id'] and record['input_sha256']==sha(panelpath)
            result=record['result'];detail=check_result(data,result,normal);detail['source']='final_record' if normal else 'checkpoint';checks.append(detail)
            if normal:complete.append((data,result))
            for ci,child in enumerate(result['children']):
                if 'recognition' not in child:continue
                prefix=out/f'children_{index}'/f'unary_{ci}'
                assert json.loads(prefix.with_suffix('.input.json').read_text())==child['normalized_input']
                assert json.loads(prefix.with_suffix('.process.json').read_text())==child['recognition']['process']
                for key,suffix in [('record','.json'),('checkpoint','.checkpoint.json')]:
                    path=prefix.with_suffix(suffix);saved=child['recognition'].get(key)
                    if saved and not saved.get('malformed'):assert json.loads(path.read_text())==saved
        else:checks.append(dict(id=data['id'],source='no_valid_checkpoint',status='unverified_failure'))
        if entry['process']['returncode']!=0 or entry['process']['timed_out']:partial=True
    corruptions=[]
    for kind in ('projector_denominator','primitive_completion','scaled_lower_bound'):
        eligible=[(d,r) for d,r in complete if r['attempts'] and (kind=='projector_denominator' or r['children'])]
        if not eligible:corruptions.append(dict(kind=kind,status='not_exercised'));continue
        data,result=eligible[0];bad=copy.deepcopy(result)
        if kind=='projector_denominator':bad['attempts'][0]['projector_denominator']+=1
        elif kind=='primitive_completion':bad['children'][0]['column_completion'][0][0]=str(u.Q(bad['children'][0]['column_completion'][0][0])+1)
        else:bad['children'][0]['scaled_lower_bound']+=1
        try:check_result(data,bad)
        except (AssertionError,ValueError,ZeroDivisionError):corruptions.append(dict(kind=kind,status='rejected'))
        else:raise AssertionError('accepted corruption '+kind)
    frozen=json.loads((HERE/'freeze.json').read_text());assert all(sha(HERE/p)==h for p,h in frozen['hashes'].items())
    answer=dict(status='PARTIAL' if partial else 'PASS',panel_sha256=sha(panelpath),results_sha256=sha(out/'results.json'),cases=checks,corruptions=corruptions,sealed_hashes_unchanged=len(frozen['hashes']),seconds=time.perf_counter()-started)
    with (out/'independent_results.json').open('x') as f:json.dump(answer,f,indent=2)
    return int(partial)
if __name__=='__main__':raise SystemExit(main())
