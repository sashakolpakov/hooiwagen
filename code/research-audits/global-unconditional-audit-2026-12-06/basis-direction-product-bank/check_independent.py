"""Independent original-coordinate flag replay; imports no producer."""
import copy,hashlib,importlib.util,json,sys,time
from fractions import Fraction as F
from math import comb,lcm
from pathlib import Path
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'arithmetic-rounded-products'
spec=importlib.util.spec_from_file_location('prior_independent_helpers',OLD/'check_independent.py')
u=importlib.util.module_from_spec(spec);spec.loader.exec_module(u)
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check_result(data,r):
    inp=data['input'];n=inp['n'];d=2*n;original=u.mat(inp['G']);j=u.mat(inp['J']);u.ints(j)
    assert original==original.transpose() and u.mpow(j,n)==-u.eye(d) and j.transpose()*original*j==original
    den=lcm(*(x.denominator for row in u.rows(original) for x in row));g=original*den;u.ints(g);u.ldl(g)
    assert r['n']==n and r['metric_denominator']==den and r['energy_content']==u.content(g)
    assert r['status'] in ('UNKNOWN','EXACT');witness=r['witness'];assert any(witness) and all(isinstance(x,int) for x in witness)
    assert u.energy(g,witness)==r['incumbent'] and F(r['incumbent_original_metric'])==F(r['incumbent'],den)
    prep=r['preparation'];basis=u.mat(data['U']);u.ints(basis);assert abs(basis.det())==1 and basis==u.mat(prep['U'])
    c=u.mat(data['C']);ci=u.mat(prep['C_inverse']);assert c==u.mat(prep['C']) and c*ci==u.eye(d)
    zero=(F(0),)*n;one=(F(1),)+(F(0),)*(n-1);zeta=tuple(F(k==1) for k in range(n))
    assert j*c==c*u.bd(u.multmat(zeta),u.multmat(zeta))
    gram=c.transpose()*g*c;assert gram==u.mat(prep['chart_gram']) and prep['source']==data['source']
    h=[[u.field(x) for x in row] for row in prep['H']];hi=[[u.field(x) for x in row] for row in prep['H_inverse']]
    blocks=[[u.multmat(h[a][b]).transpose() for b in range(2)] for a in range(2)]
    assert gram==u.vs(u.hs(*blocks[0]),u.hs(*blocks[1]))
    for a in range(2):
        for b in range(2):
            assert h[a][b]==u.conj(h[b][a])
            assert u.add(u.mul(h[a][0],hi[0][b]),u.mul(h[a][1],hi[1][b]))==(one if a==b else zero)
    energies=[u.energy(g,u.col(basis,k)) for k in range(d)];assert energies==prep['basis_energies']
    initial=min(energies);cap=initial-u.content(g);assert r['cap']==cap and r['incumbent']<=initial
    assert r['work']['total_charged']==sum(r['work']['counts'].values())
    assert all(isinstance(x,int) and x>=0 for x in r['work']['counts'].values())
    details=dict(status=r['status'],incumbent=r['incumbent'],columns=len(r['columns']),flags=len(r['flags']),evaluations=len(r['evaluations']),images=len(r['images']),children=len(r['children']),unary_replayed_nodes=0)
    if cap<u.content(g):
        assert r['incumbent']==initial and not r['columns']
        if r['status']=='EXACT':assert r['minimum']==initial and F(r['minimum_original_metric'])==F(initial,den)
        else:assert r['phase']=='prepared'
        return details
    flags=[];keys={};assignments=[];assert len(r['columns'])<=d
    for index,record in enumerate(r['columns']):
        assert record['index']==index and record['energy']==energies[index]
        w=u.vector(u.col(basis,index));vectors=[];z=w
        for _ in range(n):vectors.append(u.col(z,0));z=j*z
        orbit=u.mat(list(zip(*vectors)));assert orbit.rank()==n
        coords=u.col(ci*w,0);v=(tuple(coords[:n]),tuple(coords[n:]));assert list(map(list,v))==[[F(x) for x in row] for row in record['direction']]
        raw_map=orbit.transpose()*g;in_chart=raw_map*c
        a=(tuple(u.col(in_chart,0)),tuple(u.col(in_chart,n)));b=(u.neg(v[1]),v[0])
        assert [a,b]==[tuple(u.field(x) for x in pair) for pair in record['raw_forms']]
        assert u.hs(u.multmat(a[0]),u.multmat(a[1]))*ci==raw_map
        bmap=u.hs(u.multmat(b[0]),u.multmat(b[1]))*ci
        assert bmap.rank()==n and bmap*orbit==u.mat([[0]*n for _ in range(n)])
        assert record['original_flag_identities_verified'] is True
        scales=[next(x for x in form if x!=zero) for form in (a,b)]
        assert scales==[u.field(x) for x in record['normalization_scalars']]
        an,bn=u.normform(a),u.normform(b);assert u.eta(hi,an,bn)==zero;key=tuple(sorted((an,bn)))
        if key not in keys:keys[key]=len(flags);flags.append(dict(first_column=index,columns=[],forms=(an,bn)))
        k=keys[key];flags[k]['columns'].append(index);assignments.append(k)
        assert record['flag_index']==k and record['reversed']==((an,bn)!=flags[k]['forms'])
    assert len(flags)==len(r['flags'])
    for expected,actual in zip(flags,r['flags']):
        assert expected['first_column']==actual['first_column'] and expected['columns']==actual['columns']
        assert expected['forms']==tuple(tuple(u.field(x) for x in pair) for pair in actual['forms'])
    images=[u.check_image(x,ci,n) for x in r['images']]
    assert r['work']['counts'].get('gaussian_euclidean_divisions',0)>=sum(x[2] for x in images)
    assert len(r['evaluations'])<=len(flags);passing=[]
    for index,record in enumerate(r['evaluations']):
        assert record['flag_index']==index;forms=flags[index]['forms'];ia,ib=record['images']
        assert (images[ia][0],images[ib][0])==forms
        a,b=forms;aa=u.eta(hi,a,a);bb=u.eta(hi,b,b);cross=u.eta(hi,a,b)
        assert cross==zero==u.field(record['eta_cross']) and [aa,bb]==[u.field(x) for x in record['eta_diagonals']]
        kappas=[u.realnorm(aa)/images[ia][1],u.realnorm(bb)/images[ib][1]]
        assert len(record['singles'])==2
        for k,(kap,test) in enumerate(zip(kappas,record['singles'])):
            score=kap*cap**(n//2);assert F(test['kappa'])==kap and F(test['score'])==score and test['passes']==(score<1)
            if score<1:passing.append((index,'single_a' if k==0 else 'single_b',[forms[k]]))
        local=u.scale(u.mul(aa,bb),F(1,4));kap=u.realnorm(local)/(images[ia][1]*images[ib][1]);score=kap*cap**n;pair=record['pair']
        assert kap==kappas[0]*kappas[1]/4**(n//2)
        assert u.field(pair['local'])==local and F(pair['kappa'])==kap and F(pair['score'])==score and pair['passes']==(score<1)
        if score<1:passing.append((index,'pair',list(forms)))
        assert [x['r'] for x in record['fock_powers']]==[1,2,4]
        for power in record['fock_powers']:
            t=power['r'];value=kap**t*F(4**t,comb(2*t,t))**(n//2)
            assert F(power['kappa'])==value and F(power['score'])==value*cap**(n*t)
            assert F(power['inherited_power_score'])==(kap*2**(n//2)*cap**n)**t
    if r['bank_complete']:
        assert len(r['columns'])==d and len(r['evaluations'])==len(flags)
        assert r['passing_covers']==[dict(flag_index=i,kind=k) for i,k,f in passing]
        assert r['work']['counts']['basis_direction_columns']==d
        assert r['work']['counts']['unique_flag_evaluations']==len(flags)
        assert r['work']['counts']['certificate_tests']==3*len(flags)
        assert r['work']['counts']['fock_power_diagnostics']==3*len(flags)
    else:assert not r.get('cover') and not r['children'] and r['status']=='UNKNOWN'
    if 'cover' in r:
        assert r['bank_complete'] and passing;index,kind,forms=passing[0];cover=r['cover']
        assert cover['flag_index']==index and cover['kind']==kind and forms==[tuple(u.field(x) for x in pair) for pair in cover['forms']]
        assert len(r['children'])<=len(forms)
        for record,form in zip(r['children'],forms):details['unary_replayed_nodes']+=u.check_child(record,form,c,g,j,cap)
        if r['status']=='EXACT':
            assert len(r['children'])==len(forms) and all(x['status']!='unresolved' for x in r['children'])
            assert r['minimum']==r['incumbent']==min([initial]+[x['incumbent'] for x in r['children']])
            assert F(r['minimum_original_metric'])==F(r['minimum'],den)
    else:
        assert not r['children'] and r['status']=='UNKNOWN'
        if r['bank_complete'] and r['phase']=='finished':assert not passing
    return details

def check_inputs(panel):
    oldpanel=json.loads((OLD/'panel.json').read_text());u.check_panel(oldpanel)
    assert len(panel['cases'])==len(oldpanel['cases'])==8
    for index,(data,original) in enumerate(zip(panel['cases'],oldpanel['cases'])):
        assert set(data)=={'id','input','U','C','source'} and data['id']==original['id'] and data['input']==original
        path=OLD/f'run/case_{index}.json';record=json.loads(path.read_text());r=record['result']
        assert record['process_status']=='PASS' and record['input_sha256']==sha(OLD/'panel.json')
        assert data['U']==r['preparation']['U'] and data['C']==r['chart']['C']
        source=data['source'];assert set(source)=={'input_panel_sha256','case_sha256','case_path','old_metric_preparation_seconds','old_worker_process_seconds','old_lll_complete','old_unimodular_verified'}
        assert source['input_panel_sha256']==sha(OLD/'panel.json') and source['case_sha256']==sha(path)
        assert source['case_path']==str(path.relative_to(HERE.parent))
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
    checked=[];complete=[];partial=False
    for index,(entry,data) in enumerate(zip(report['cases'],panel['cases'])):
        assert entry['id']==data['id'];record=entry.get('record')
        if record and not record.get('malformed') and record.get('process_status')=='PASS':
            assert record['id']==data['id'] and record['input_sha256']==sha(panelpath)
            result=record['result'];detail=check_result(data,result);detail.update(id=data['id'],source='final_record');checked.append(detail);complete.append((data,result))
            if entry['process']['returncode']!=0 or entry['process']['timed_out']:partial=True
        else:
            partial=True;checkpoint=entry.get('checkpoint')
            if checkpoint and not checkpoint.get('malformed'):
                assert checkpoint['id']==data['id'] and checkpoint['input_sha256']==sha(panelpath)
                detail=check_result(data,checkpoint['result']);detail.update(id=data['id'],source='partial_checkpoint');checked.append(detail)
            else:checked.append(dict(id=data['id'],source='no_valid_checkpoint',status='unverified_failure'))
    corruptions=[]
    for kind in ('raw_flag','pair_score','child_witness'):
        eligible=[(d,r) for d,r in complete if r['columns'] and r['evaluations'] and (kind!='child_witness' or r['children'])]
        if not eligible:corruptions.append(dict(kind=kind,status='not_exercised'));continue
        data,result=eligible[0];bad=copy.deepcopy(result)
        if kind=='raw_flag':bad['columns'][0]['raw_forms'][0][0][0]=str(F(bad['columns'][0]['raw_forms'][0][0][0])+1)
        elif kind=='pair_score':bad['evaluations'][0]['pair']['score']=str(F(bad['evaluations'][0]['pair']['score'])+1)
        else:bad['children'][0]['witness']=[0]*len(bad['children'][0]['witness'])
        try:check_result(data,bad)
        except AssertionError:corruptions.append(dict(kind=kind,status='rejected'))
        else:raise AssertionError('accepted corruption '+kind)
    freeze=json.loads((HERE/'freeze.json').read_text());assert all(sha(HERE/p)==h for p,h in freeze['hashes'].items())
    output=dict(status='PARTIAL' if partial else 'PASS',panel_sha256=sha(panelpath),results_sha256=sha(out/'results.json'),cases=checked,
                corruptions=corruptions,sealed_hashes_unchanged=len(freeze['hashes']),seconds=time.perf_counter()-started)
    with (out/'independent_results.json').open('x') as stream:json.dump(output,stream,indent=2)
    return int(partial)
if __name__=='__main__':raise SystemExit(main())
