"""One signed-integer read-only scan of four frozen Bellman arrays."""
from array import array
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'coupled-bellman-potentials'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def publish(p,data):
    tmp=p.with_name(p.name+'.tmp.'+str(os.getpid()))
    with tmp.open('x') as f:json.dump(data,f,sort_keys=True,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.link(tmp,p);tmp.unlink()
def main():
    started=time.perf_counter();out=HERE/'run';seal=read(HERE/'freeze.json')
    for name,digest in seal['hashes'].items():assert sha(HERE/name)==digest,name
    frozen=read(OLD/'freeze.json')
    for name,digest in frozen['hashes'].items():assert sha(OLD/name)==digest,name
    saved=read(OLD/'run/results.json');verified=read(OLD/'run/independent_results.json');prep=saved['preparation']
    assert verified['status']=='PASS' and verified['results_sha256']==sha(OLD/'run/results.json') and verified['freeze_sha256']==sha(OLD/'freeze.json')
    assert prep['n']==16 and prep['Q']==8 and prep['D']==6 and prep['cap']==44 and prep['incumbent']==45
    assert len(saved['passes'])==4 and verified['completed_passes']==4 and saved['arrays']==verified['arrays']
    data=[];bindings=[];count=prep['M']*prep['P']
    for k,meta in enumerate(saved['passes'],1):
        name='pass_'+str(k)+'.u16';p=OLD/'run'/name;raw=p.read_bytes();digest=hashlib.sha256(raw).hexdigest()
        assert meta['pass']==k and meta['array']==name and meta['entries']==count and not meta['passing']
        assert len(raw)==2*count and digest==meta['array_sha256']
        inventory=next(v for v in saved['arrays'] if v['name']==name);assert inventory['bytes']==len(raw) and inventory['sha256']==digest
        values=array('H');assert values.itemsize==2;values.frombytes(raw)
        if sys.byteorder!='little':values.byteswap()
        assert len(values)==count;data.append(values);bindings.append(dict(name=name,sha256=digest,bytes=len(raw)))
    del raw
    acquisition_seconds=time.perf_counter()-started;hist={};eligible=0;best=None;minimum_index=None;minimum_values=None;minimum_differences=None
    h1,h2,h3,h4=data
    for index in range(count):
        a=int(h1[index])
        if a>prep['cap']:continue
        b=int(h2[index]);c=int(h3[index]);d=int(h4[index]);diff=(a,b-a,c-b,d-c);value=max(diff)
        eligible+=1;hist[str(value)]=hist.get(str(value),0)+1
        if best is None or value<best:best=value;minimum_index=index;minimum_values=[0,a,b,c,d];minimum_differences=list(diff)
    assert eligible==saved['passes'][0]['eligible_count']==sum(hist.values())
    if best is not None:assert best==min(map(int,hist)) and max(minimum_differences)==best
    lower=prep['cap']+1 if best is None else min(best,prep['cap']+1)
    old_summary=max((p['minimum']+p['pass']-1)//p['pass'] for p in saved['passes']);old_summary=min(old_summary,prep['cap']+1)
    combined=max(lower,old_summary);state=None
    if minimum_index is not None:
        residue=minimum_index//prep['P'];z=residue;digits=[]
        for _ in range(prep['D']):digits.append(z%prep['Q']);z//=prep['Q']
        state=dict(index=minimum_index,residue_index=residue,residue_digits=digits,previous_coefficient=minimum_index%prep['P']-prep['X'],values=minimum_values,differences=minimum_differences,maximum=best)
    report=dict(status='PASS',scope='Posthoc same-state cover from fixed arrays; no Bellman or optimizer rerun.',
        boundary_indices_visited=count,eligible_count=eligible,value_reads=count+3*eligible,arrays=bindings,
        histogram=hist,L=best,minimizing_state=state,cap=prep['cap'],incumbent=prep['incumbent'],
        gap_cover_lower_bound=lower,saved_telescoping_lower_bound=old_summary,combined_lower_bound=combined,
        threshold_excluded=lower>prep['cap'],certified_minimum=prep['incumbent'] if lower>prep['cap'] else None,
        acquisition_seconds=acquisition_seconds,seconds=time.perf_counter()-started,
        inherited_wrapper_seconds=read(OLD/'run/process.json')['seconds'],freeze_sha256=sha(HERE/'freeze.json'),
        source_result_sha256=sha(OLD/'run/results.json'),source_independent_sha256=sha(OLD/'run/independent_results.json'))
    publish(out/'result.json',report)
    print(json.dumps({k:report[k] for k in ('status','L','combined_lower_bound','incumbent','threshold_excluded','seconds')}))
if __name__=='__main__':main()
