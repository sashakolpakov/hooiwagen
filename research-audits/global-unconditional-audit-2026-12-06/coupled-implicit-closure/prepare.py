"""Bind saved proofs/input, not old main routines or a new supplied anchor set."""
import os,time
from pathlib import Path
from record_io import read,sha,write
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
STAGES=('coupled-bellman-potentials','coupled-bellman-gap-cover','coupled-sparse-anchor-closure',
        'coupled-sparse-closure-batch','coupled-component-closure')
def prepare(out):
    started=time.perf_counter();frozen=read(HERE/'freeze.json')
    for name,digest in frozen['hashes'].items():assert sha(HERE/name)==digest,name
    old=ROOT/STAGES[0];gap=ROOT/STAGES[1];prior=ROOT/STAGES[-1]
    source=read(old/'input.json');saved=read(old/'run/results.json');checked=read(old/'run/independent_results.json')
    assert checked['status']=='PASS' and checked['results_sha256']==sha(old/'run/results.json')
    preceding=read(prior/'run/results.json');proof=read(prior/'run/independent_results.json')
    assert proof['status']=='PASS' and proof['global_lower_bound']==34 and proof['upper_bound']==45
    assert proof['results_sha256']==sha(prior/'run/results.json') and proof['freeze_sha256']==sha(prior/'freeze.json')
    r=preceding['record']['result'];assert r['complete'] and r['global_lower_bound']==34 and r['upper_bound']==45
    hist=read(gap/'run/result.json');assert hist['status']=='PASS'
    assert hist['source_result_sha256']==sha(old/'run/results.json')
    A=sum(value for key,value in hist['histogram'].items() if int(key)<=44);assert A==1329427
    p=saved['preparation'];assert (p['n'],p['Q'],p['D'],p['P'],p['X'],p['M'],p['cap'],p['incumbent'])==(16,8,6,19,9,262144,44,45)
    assert len(p['U_coeff'])==len(p['V_coeff'])==7 and p['U_coeff'][0]==1
    G=source['input']['G'];word=p['witness']
    assert any(word) and sum(word[i]*int(G[i][j])*word[j] for i in range(32) for j in range(32))==45
    arrays=[]
    for k,meta in enumerate(saved['passes'],1):
        path=old/'run'/f'pass_{k}.u16';assert meta['array']==path.name
        assert path.stat().st_size==2*p['M']*p['P'] and sha(path)==meta['array_sha256']
        arrays.append(dict(path=str(path),sha256=meta['array_sha256'],bytes=path.stat().st_size))
    inherited=[]
    for name in STAGES:
        directory=ROOT/name
        inherited.append(dict(stage=name,seal_seconds=read(directory/'freeze_process.json')['seconds'],
                              wrapper_seconds=read(directory/'run/process.json')['seconds']))
    values=[p['n'],p['Q'],p['D'],p['P'],p['X'],p['M'],44,A]+p['U_coeff']+p['V_coeff']
    target=out/'parameters.txt'
    temporary=target.with_name(target.name+'.tmp.'+str(os.getpid()))
    with temporary.open('x') as stream:
        stream.write(' '.join(map(str,values))+'\n');stream.flush();os.fsync(stream.fileno())
    os.link(temporary,target);temporary.unlink()
    record=dict(model={k:p[k] for k in ('n','Q','D','P','X','M','U_coeff','V_coeff','H')},threshold=44,
                expected_anchors=A,arrays=arrays,original_input=source['input'],original_witness=word,
                original_energy=45,lower_bound=34,source={str(path.relative_to(ROOT)):sha(path) for path in (
                    old/'input.json',old/'run/results.json',old/'run/independent_results.json',gap/'run/result.json',
                    prior/'run/results.json',prior/'run/independent_results.json')},
                inherited_stages=inherited,original_costs=source['source'],parameters_sha256=sha(target),
                seconds=time.perf_counter()-started)
    write(out/'prepare.json',record);return record
