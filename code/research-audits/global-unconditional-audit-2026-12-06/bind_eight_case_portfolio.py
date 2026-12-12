"""Read-only saved-certificate binding; executes no historical code or solver."""
from fractions import Fraction
import hashlib,json,os,tempfile,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent
DEST=HERE/'eight_case_portfolio_bindings.json'
RAW={}

def blob(relative):
    path=(HERE/relative).resolve()
    if path not in RAW:RAW[path]=path.read_bytes()
    return RAW[path]
def sha(relative):return hashlib.sha256(blob(relative)).hexdigest()
def load(relative):return json.loads(blob(relative))
def binding(relative):return {'path':relative,'sha256':sha(relative),'bytes':len(blob(relative))}
def successful(process):assert process['returncode']==0 and not process['timed_out']
def core(case):return {k:case[k] for k in ('id','n','G','J')}
def minimum(value):
    q=Fraction(str(value));assert q.denominator==1 and q>0;return int(q)
def attained(case,value,word):
    assert len(word)==len(case['G']) and any(word) and all(type(x) is int for x in word)
    q=sum(Fraction(str(case['G'][i][j]))*x*y for i,x in enumerate(word) for j,y in enumerate(word))
    assert q==value
    return dict(original_gram_energy=str(q),original_word=word,original_energy_checked=True)
def manifest(directory):
    name=directory+'/freeze.json';record=load(name);entries=[]
    for relative,digest in record['hashes'].items():
        path=directory+'/'+relative;assert sha(path)==digest,path
        entries.append(dict(path=path,sha256=digest))
    return dict(**binding(name),checked_entries=len(entries),entries=entries)

def multi(directory,index,original):
    panel_path=directory+'/panel.json';panel=load(panel_path)
    received=panel['cases'][index]
    assert core(original)==(core(received) if directory=='arithmetic-rounded-products' else received['input'])
    if directory!='arithmetic-rounded-products':assert received['id']==original['id']
    results_path=directory+'/run/results.json';results=load(results_path);entry=results['cases'][index]
    record_path=directory+'/run/case_'+str(index)+'.json';record=load(record_path)
    assert entry['record']==record and entry['id']==original['id'] and entry['checkpoint'] is None
    assert record['id']==original['id'] and record['input_sha256']==sha(panel_path) and record['process_status']=='PASS'
    process_path=directory+'/run/case_'+str(index)+'_process.json'
    assert entry['process']==load(process_path);successful(entry['process'])
    outer=load(directory+'/run/process.json');assert outer['status']=='PASS';successful(outer)
    independent_path=directory+'/run/independent_results.json';independent=load(independent_path)
    assert independent['status']=='PASS'
    if directory=='arithmetic-rounded-products':
        assert independent['binding']['cases_bound_to_public_constructions']==8
        independent_binding_scope='Original verifier stores case/construction binding, not aggregate-result SHA; this report binds both saved files and the matching case fields.'
    else:
        assert independent['panel_sha256']==sha(panel_path) and independent['results_sha256']==sha(results_path)
        independent_binding_scope='Stored independent panel and aggregate-result SHA bindings verified.'
    checked=independent['cases'][index];assert checked['id']==original['id'] and checked['status']=='EXACT'
    result=record['result'];assert result['status']=='EXACT'
    if directory=='orthogonal-sum-readout':
        value=minimum(result['minimum']);word=result['incumbent']['witness']
        assert minimum(result['incumbent']['energy'])==value
        assert minimum(checked['original_metric_incumbent'])==value
    else:
        value=minimum(result['minimum_original_metric']);word=result['witness']
        assert Fraction(str(result['minimum']))/result['metric_denominator']==value
        assert Fraction(str(checked['incumbent']))/result['metric_denominator']==value
    return dict(method=directory,minimum=value,input_equal=True,independent_status='PASS',certificate_status='EXACT',
        independent_binding_scope=independent_binding_scope,
        certificate=binding(record_path),input_record=binding(panel_path),aggregate_results=binding(results_path),
        independent_result=binding(independent_path),freeze=binding(directory+'/freeze.json'),
        case_process=binding(process_path),outer_process=binding(directory+'/run/process.json'),
        **attained(original,value,word))

def syndrome(original):
    directory='graph-syndrome-lift';ip=directory+'/input.json';data=load(ip)
    assert data['id']==original['id'] and data['input']==core(original)
    rp=directory+'/run/results.json';results=load(rp);record_path=directory+'/run/result.json';record=load(record_path)
    assert results['record']==record and results['checkpoint'] is None;successful(results['worker'])
    assert record['input_sha256']==sha(ip) and record['process_status']=='PASS'
    result=record['result'];assert result['status']=='EXACT'
    value=minimum(result['minimum']);assert result['proved_lower_bound']==value==result['incumbent']['energy']
    independent_path=directory+'/run/independent_results.json';independent=load(independent_path)
    assert independent['status']=='PASS' and independent['results_sha256']==sha(rp) and independent['input_sha256']==sha(ip)
    certificate=independent['certificate'];assert certificate['returned_status']=='EXACT' and certificate['attained_incumbent']==value
    assert certificate['complete_context_coverage']
    outer=load(directory+'/run/process.json');assert outer['status']=='PASS';successful(outer)
    return dict(method=directory,minimum=value,input_equal=True,independent_status='PASS',certificate_status='EXACT',
        certificate=binding(record_path),input_record=binding(ip),aggregate_results=binding(rp),
        independent_result=binding(independent_path),freeze=binding(directory+'/freeze.json'),
        outer_process=binding(directory+'/run/process.json'),**attained(original,value,result['incumbent']['witness']))

def fallback(original):
    directory='coupled-exact-gram-fallback';ip=directory+'/input.json';data=load(ip)
    assert data['input']==core(original)
    rp=directory+'/run/results.json';results=load(rp);record_path=directory+'/run/producer.json';record=load(record_path)
    assert results['record']==record and record['input_sha256']==sha(ip) and record['process_status']=='PASS'
    successful(results['preparation']);successful(results['producer'])
    value=minimum(record['minimum']);assert record['status']=='EXACT' and record['lower_bound']==record['upper_bound']==value
    assert record['stop_code']==0 and record['search_complete']
    independent_path=directory+'/run/independent_results.json';independent=load(independent_path)
    assert independent['status']=='PASS' and independent['results_sha256']==sha(rp)
    assert independent['freeze_sha256']==sha(directory+'/freeze.json')
    assert independent['mathematical_status']=='EXACT' and independent['minimum']==value and independent['tree_verified']
    assert independent['validated_upper_bound']==independent['lower_bound']==value
    assert independent['replayed_counts']==record['counts']
    outer=load(directory+'/run/process.json');assert outer['status']=='PASS';successful(outer)
    return dict(method=directory,minimum=value,input_equal=True,independent_status='PASS',certificate_status='EXACT',
        certificate=binding(record_path),input_record=binding(ip),aggregate_results=binding(rp),
        independent_result=binding(independent_path),freeze=binding(directory+'/freeze.json'),
        outer_process=binding(directory+'/run/process.json'),**attained(original,value,record['witness']))

def main():
    started=time.perf_counter();assert not DEST.exists()
    report=dict(status='PARTIAL',scope='Read-only composition of immutable exact certificates; no solver, optimizer or old checker execution.',
        cases=[],alternate_case5_certificates=[],manifests=[])
    try:
        original_path='arithmetic-rounded-products/panel.json';panel=load(original_path);assert len(panel['cases'])==8
        report['original_panel']=binding(original_path)
        directories=['arithmetic-rounded-products','basis-direction-product-bank','graph-syndrome-lift','orthogonal-sum-readout','coupled-exact-gram-fallback']
        report['manifests']=[manifest(d) for d in directories]
        for i,case in enumerate(panel['cases']):
            if i in (0,1,4,5):certificate=multi('basis-direction-product-bank',i,case)
            elif i==2:certificate=syndrome(case)
            elif i==3:certificate=fallback(case)
            else:certificate=multi('orthogonal-sum-readout',i,case)
            digest=hashlib.sha256(json.dumps(core(case),sort_keys=True,separators=(',',':')).encode()).hexdigest()
            report['cases'].append(dict(index=i,original_id=case['id'],ring_degree=case['n'],real_dimension=len(case['G']),
                original_input_json_sha256=digest,**certificate))
        for directory in ('arithmetic-rounded-products','orthogonal-sum-readout'):
            alternative=multi(directory,5,panel['cases'][5]);assert alternative['minimum']==report['cases'][5]['minimum']
            report['alternate_case5_certificates'].append(alternative)
        report.update(status='PASS',exact_cases=8,total_cases=8,minima=[r['minimum'] for r in report['cases']],
            hash_entries_checked=sum(m['checked_entries'] for m in report['manifests']),
            direct_original_witness_checks=10)
    except Exception as exc:report.update(status='FAIL',reason=repr(exc),traceback=traceback.format_exc())
    report['script_sha256']=sha(Path(__file__).name)
    report['unique_files_read']=len(RAW);report['unique_bytes_read']=sum(len(x) for x in RAW.values())
    report['seconds']=time.perf_counter()-started
    with tempfile.NamedTemporaryFile(mode='w',dir=HERE,prefix='eight_case_portfolio_bindings.pending.',delete=False) as f:
        temporary=Path(f.name);json.dump(report,f,sort_keys=True,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.link(temporary,DEST);temporary.unlink()
    print(json.dumps({k:report.get(k) for k in ('status','exact_cases','minima','hash_entries_checked','direct_original_witness_checks','seconds','reason')}))
    return int(report['status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
