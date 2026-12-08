#!/usr/bin/env python3
"""Independent complete anchor and monotone-rank edge verification.

Only the pinned earlier independent provenance helper is imported. No
producer, old main, Bellman pass, SCC algorithm, or closure DP is invoked.
"""
import copy
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import time

sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
PRIOR=ROOT/'coupled-component-closure'
BATCH=ROOT/'coupled-sparse-closure-batch'
STAGES=('coupled-bellman-potentials','coupled-bellman-gap-cover','coupled-sparse-anchor-closure',
        'coupled-sparse-closure-batch','coupled-component-closure')
class Incomplete(Exception):pass

def load(path):return json.loads(path.read_text())
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        while True:
            block=f.read(1<<20)
            if not block:break
            h.update(block)
    return h.hexdigest()
def save(path,value):
    temp=path.with_name(path.name+'.tmp.'+str(os.getpid()))
    with temp.open('x') as f:
        json.dump(value,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.link(temp,path);temp.unlink()
def old_helper():
    spec=importlib.util.spec_from_file_location('pinned_rank_stream_provenance',BATCH/'check_independent.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module
def rejected(fn):
    try:fn()
    except (AssertionError,ValueError,KeyError):return True
    raise AssertionError('corruption was accepted')

def preparation_check(out):
    manifest=load(HERE/'freeze.json')
    for name,digest in manifest['hashes'].items():assert sha(HERE/name)==digest,name
    helper=old_helper();original,m,hist,unused_menu,unused_binding=helper.sources()
    old=helper.OLD
    old_input=load(old/'input.json')
    prior_manifest=load(PRIOR/'freeze.json')
    for name,digest in prior_manifest['hashes'].items():assert sha(PRIOR/name)==digest,name
    prior=load(PRIOR/'run/results.json');checked=load(PRIOR/'run/independent_results.json')
    assert checked['status']=='PASS' and checked['global_lower_bound']==34 and checked['upper_bound']==45
    assert checked['results_sha256']==sha(PRIOR/'run/results.json')
    assert checked['freeze_sha256']==sha(PRIOR/'freeze.json')
    r=prior['record']['result']
    assert r['complete'] and r['status']=='UNKNOWN' and r['global_lower_bound']==34 and r['upper_bound']==45
    if not (out/'prepare.json').exists():raise Incomplete('producer preparation is missing')
    p=load(out/'prepare.json')
    keys=('n','Q','D','P','X','M','U_coeff','V_coeff','H')
    assert p['model']=={key:m[key] for key in keys}
    assert p['original_input']==original and p['original_witness']==m['witness']
    assert p['threshold']==44 and p['lower_bound']==34 and p['original_energy']==45
    expected=sum(count for key,count in hist['histogram'].items() if int(key)<=44)
    assert p['expected_anchors']==expected==1329427
    word=p['original_witness']
    assert any(word) and sum(word[i]*int(original['G'][i][j])*word[j] for i in range(32) for j in range(32))==45
    paths=(old/'input.json',old/'run/results.json',old/'run/independent_results.json',
           helper.GAP/'run/result.json',PRIOR/'run/results.json',PRIOR/'run/independent_results.json')
    binding={str(path.relative_to(ROOT)):sha(path) for path in paths}
    assert p['source']==binding
    saved=load(old/'run/results.json');arrays=[]
    for k,rec in enumerate(saved['passes'],1):
        path=old/'run'/f'pass_{k}.u16'
        # The pinned helper already hashed these actual bytes during this check.
        assert rec['array']==path.name and path.stat().st_size==2*m['M']*m['P']
        arrays.append(dict(path=str(path),sha256=rec['array_sha256'],bytes=path.stat().st_size))
    assert p['arrays']==arrays
    inherited=[]
    for name in STAGES:
        directory=ROOT/name
        inherited.append(dict(stage=name,seal_seconds=load(directory/'freeze_process.json')['seconds'],
                              wrapper_seconds=load(directory/'run/process.json')['seconds']))
    assert p['inherited_stages']==inherited and p['original_costs']==old_input['source']
    expected_parameters=[m['n'],m['Q'],m['D'],m['P'],m['X'],m['M'],44,expected]+m['U_coeff']+m['V_coeff']
    assert list(map(int,(out/'parameters.txt').read_text().split()))==expected_parameters
    assert p['parameters_sha256']==sha(out/'parameters.txt')
    return p,m,old,binding

def coverage(counts):
    assert counts['actions']==2*1329427*9
    assert counts['prefixes']+counts['omitted_suffixes']==16*counts['actions']
    assert counts['cut_actions']+counts['full_actions']==counts['actions']
    assert 0<counts['prefixes']<=382874976<400000000
    assert 0<=counts['retained_edges']<=counts['prefixes']

def local_corruptions(out,stream,m,old):
    index=stream['anchor_example'];assert 0<=index<m['M']*m['P']
    values=[0]
    for k in range(1,5):
        with (old/'run'/f'pass_{k}.u16').open('rb') as f:
            f.seek(2*index);values.append(struct.unpack('<H',f.read(2))[0])
    with (out/'anchors.bits').open('rb') as f:
        f.seek(index//8);present=bool((f.read(1)[0]>>(index%8))&1)
    def anchor_check(value):assert value==(max(values[j+1]-values[j] for j in range(4))<=44)
    anchor_check(present);assert present
    with (out/'ranks.u32').open('rb') as f:
        f.seek(4*index);rank=struct.unpack('<I',f.read(4))[0]
    def rank_check(value):assert 0<=value<stream['signed_nodes']
    rank_check(rank)
    damaged=copy.deepcopy(stream);damaged['prefixes']+=1
    return dict(anchor_bit=rejected(lambda:anchor_check(not present)),
                signed_rank_sentinel=rejected(lambda:rank_check(0xffffffff)),
                cutoff_counter=rejected(lambda:coverage(damaged)))

def run_compile(out,deadline):
    executable=out/'independent_replay';assert not executable.exists()
    command=[os.environ.get('CXX','c++'),'-O3','-std=c++17',str(HERE/'replay.cpp'),'-o',str(executable)]
    start=time.perf_counter()
    completed=subprocess.run(command,capture_output=True,text=True,timeout=max(.01,deadline-time.perf_counter()))
    rec=dict(command=command,returncode=completed.returncode,stdout=completed.stdout,stderr=completed.stderr,
             seconds=time.perf_counter()-start,source_sha256=sha(HERE/'replay.cpp'))
    if executable.exists():rec['executable_sha256']=sha(executable)
    save(out/'independent_compile.json',rec)
    assert completed.returncode==0,'independent compilation failed'
    return executable

def main():
    start=time.perf_counter();deadline=start+118
    out=Path(sys.argv[1]).resolve();destination=out/'independent_results.json';assert not destination.exists()
    answer=dict(status='PARTIAL',global_lower_bound=34,upper_bound=45,
                complete=False,scope='Complete anchors and edges; no SCC recomputation or closure DP.')
    try:
        p,m,old,binding=preparation_check(out)
        answer['source']=binding;answer['freeze_sha256']=sha(HERE/'freeze.json')
        answer['prepare_sha256']=sha(out/'prepare.json')
        result=load(out/'results.json');answer['results_sha256']=sha(out/'results.json')
        for entry in result['artifact_inventory']:
            name=entry['file'];assert Path(name).name==name
            path=out/name
            assert path.stat().st_size==entry['bytes'] and sha(path)==entry['sha256'],name
        record=result['record']
        if not record or record.get('malformed'):raise Incomplete('producer worker record is missing or malformed')
        assert record==load(out/'result.json')
        if result['worker']['timed_out'] or result['worker']['returncode']!=0:
            raise Incomplete('producer process did not complete successfully')
        assert record['process_status']=='PASS',record.get('error','producer worker failed')
        assert record['preparation_sha256']==sha(out/'prepare.json')
        assert record['compile']['returncode']==0 and not record['compile']['timed_out']
        assert record['binary_sha256']==sha(out/'backend')
        assert record['backend_process']['returncode']==0 and not record['backend_process']['timed_out']
        for name,metadata in record['outputs'].items():
            assert name in ('anchors.bits','ranks.u32')
            assert metadata==dict(sha256=sha(out/name),bytes=(out/name).stat().st_size)
        if not (out/'backend_result.json').exists():raise Incomplete('producer backend result is missing')
        backend=load(out/'backend_result.json')
        assert record['backend']==backend
        assert result['checkpoint']==record['checkpoint']==load(out/'backend_checkpoint.json')
        assert backend['status']!='FAIL',backend.get('reason','producer failure')
        if not backend.get('complete',False):
            answer['reason']='producer graph is incomplete'
        else:
            assert set(record['outputs'])=={'anchors.bits','ranks.u32'}
            for name,size in [('anchors.bits',(m['M']*m['P']+7)//8),('ranks.u32',4*m['M']*m['P'])]:
                assert (out/name).stat().st_size==size
            executable=run_compile(out,deadline)
            seconds=deadline-time.perf_counter()-1;assert seconds>0
            target=out/'independent_stream.json';assert not target.exists()
            command=[str(executable),str(out/'parameters.txt'),str(out/'anchors.bits'),str(out/'ranks.u32'),
                     str(old/'run'),str(target),str(seconds)]
            began=time.perf_counter()
            done=subprocess.run(command,capture_output=True,text=True,timeout=max(.01,deadline-time.perf_counter()))
            save(out/'independent_stream_process.json',dict(command=command,returncode=done.returncode,
                 stdout=done.stdout,stderr=done.stderr,seconds=time.perf_counter()-began))
            if done.returncode==3:
                answer['reason']='independent stream budget reached';answer['stream_returncode']=done.returncode
                if target.exists():raise AssertionError('failed stream published a complete result')
            else:
                assert done.returncode==0,done.stderr or 'independent stream rejected'
                stream=load(target);assert stream['status']=='PASS' and stream['complete']
                coverage(stream)
                work=backend['work']
                for key in ('actions','prefixes','cut_actions','full_actions','omitted_suffixes','retained_edges'):
                    assert stream[key]==work[key],key
                assert stream['positive_anchors']==work['anchors']==1329427
                assert stream['signed_nodes']==work['signed_nodes']
                assert stream['survivors']==work['survivor_nodes']
                assert stream['positive_survivors']==work['positive_survivors']
                assert stream['self_negative_nodes']==work['self_negative_nodes']
                assert stream['rank_fibers']==work['rank_fibers']
                for key in ('cyclic_rank_fibers','matching_rank_nodes','matching_positive_nodes'):
                    assert stream[key]==work[key],key
                N=m['M']*m['P'];nodes=stream['signed_nodes'];bitbytes=(N+7)//8
                assert stream['scalar_reads']==4*N and stream['rank_values_checked']==N
                assert work['boundary_indices']==N and work['gate_states']==stream['gate_states']
                assert work['value_reads']==N+3*stream['gate_states']
                assert work['prefix_attempts']==work['prefixes']
                assert work['visited_nodes']==work['ranked_nodes']==nodes
                assert work['zero_states_precomputed']==m['M']
                assert 0<work['dfs_frames_max']<=nodes and 0<work['tarjan_stack_max']<=nodes
                assert work['buffer_bytes']==4*bitbytes+3*N*4+2*nodes*4+nodes*24+m['M']*5
                assert work['buffer_bytes']<=192*1024*1024
                assert backend['threshold']==44 and backend['prefix_limit']==400000000
                assert backend['buffer_limit']==192*1024*1024 and backend['scan_block_bytes']==524288
                exact=stream['survivors']==0
                assert backend['status']==('EXACT' if exact else 'UNKNOWN')
                assert backend['lower_bound']==(45 if exact else 34) and backend['upper_bound']==45
                corruptions=local_corruptions(out,stream,m,old)
                answer.update(status='PASS',complete=True,result_status=backend['status'],
                    global_lower_bound=45 if exact else 34,minimum=45 if exact else None,
                    anchors=stream['positive_anchors'],signed_nodes=stream['signed_nodes'],survivors=stream['survivors'],
                    matching_rank_nodes=stream['matching_rank_nodes'],matching_positive_nodes=stream['matching_positive_nodes'],
                    cyclic_rank_fibers=stream['cyclic_rank_fibers'],positive_survivors=stream['positive_survivors'],
                    work={key:stream[key] for key in ('scalar_reads','rank_values_checked','actions','prefixes',
                         'cut_actions','full_actions','omitted_suffixes','retained_edges','equal_rank_edges')},
                    corruption_spot_reads=4,corruptions_rejected=corruptions,
                    artifact_hashes={name:sha(out/name) for name in ('anchors.bits','ranks.u32','backend_result.json','independent_stream.json')})
                answer['producer_instrumentation']={key:work[key] for key in ('dfs_frames_max','tarjan_stack_max')}
    except Incomplete as error:
        answer['reason']=str(error)
    except subprocess.TimeoutExpired as error:
        answer['reason']='independent process deadline';answer['error']=str(error)
    except Exception as error:
        answer['status']='FAIL';answer['reason']=type(error).__name__+': '+str(error)
    answer['seconds']=time.perf_counter()-start;save(destination,answer)
    if answer['status']=='FAIL':raise SystemExit(1)

if __name__=='__main__':main()
