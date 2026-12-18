"""Traverse full verified original lower-form balls, up to three low-priority children."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import json,os,subprocess
from time import monotonic
from flint import fmpz_mat
from preflight import D,O,C,WORKER,PIN,PRIOR,read,save,sha,rows,wire,shape,Basis,wire_bytes
from run_affine import read_cursor,verify_geometry
from reference import ORDER

def call(item):
    assert os.getpriority(os.PRIO_PROCESS,0)==19
    d=D/'ready'/item['name']
    primary=wire_bytes(D/item['direct_source']['file'])
    assert primary==wire_bytes(O/item['origin']['fixture'])
    B=Basis.read(primary)
    assert B.sha==item['hnf_sha'] and [B.rank,B.index,B.seed]==item['fixture']
    bounds=(d/'bounds.txt').read_bytes()
    curs=(d/'cursor.txt').read_bytes()
    frame=(d/'frame.basis').read_bytes()
    assert sha(bounds)==item['descriptor_sha'] and sha(curs)==item['cursor_sha'] and sha(frame)==item['chosen']['basis_sha']
    A=fmpz_mat(rows(frame))
    assert abs(int(A.det()))==B.column[0]
    for v in A.tolist():B.verify(list(map(int,v)))
    q=item['known_attained']['q']
    B.verify(item['known_attained']['word'],q)
    s=shape(A,q)
    assert s.digest()==item['geometry'] and bounds==s.wire(item['node_allowance'])
    verify_geometry(A,s)
    begin,end=map(read_cursor,rows(curs))
    assert (begin,end)==((),None)
    output=D/'finished'/item['name']
    output.mkdir(parents=True)
    elapsed=monotonic()
    argv=['/usr/bin/time','-f','%U %S %e %M %x','-o',str(output/'time.txt'),
          'timeout','--signal=TERM','--kill-after=2s',str(item['wall_allowance']),
          str(WORKER),'--slice',str(d/'cursor.txt')]
    with (output/'stdout.txt').open('wb')as a,(output/'stderr.txt').open('wb')as b:
        code=subprocess.run(argv,input=bounds,stdout=a,stderr=b).returncode
    spent=monotonic()-elapsed
    stdout=(output/'stdout.txt').read_bytes()
    stderr=(output/'stderr.txt').read_bytes()
    clocks=(output/'time.txt').read_text().strip().splitlines()
    assert clocks
    user,sys,wall,rss,exit=clocks[-1].split()
    cpu=float(user)+float(sys)
    data={k:v for k,*v in(l.split()for l in stderr.splitlines()if l)}
    complete=(code==0 and data[b'closed-ball-slice']==[b'1']and data[b'order']==[ORDER.encode()]
        and data[b'status']==[b'end']and read_cursor(data[b'begin'])==begin and read_cursor(data[b'next'])==end
        and read_cursor(data[b'requested_end'])==end)
    n=int(data[b'nodes'][0])if b'nodes'in data else None
    if n is not None: assert 0<n<=item['node_allowance']
    ab=[l for l in stdout.splitlines(keepends=True)if l.endswith(b'\n')]
    if complete: assert len(ab)==int(data[b'leaves'][0])
    result=dict(fixture=item['fixture'],hnf=B.sha,geometry=item['geometry'],exit=code,complete=complete,visited=n,
        outputs=len(ab),stdout=sha(stdout),stderr=sha(stderr),clock_cpu=cpu,clock_wall=float(wall),wall_wrapper=spent,
        argv=argv,max_rss_kib=int(rss),trace_nodes_mode='root-through-right-EOF cursor')
    if complete:
        got=[]
        prev=None
        for r in ab:
            z=list(map(int,r.split()))
            assert len(z)==B.rank
            key=s.key(tuple(z[::-1]))
            assert s.key(begin)<=key<s.key(end)and (prev is None or prev<key)
            prev=key
            if not any(z):continue
            p=list(map(int,(fmpz_mat([z])*A).entries()))
            grade,t0=B.verify(p)
            if grade<=q:got.append(dict(q=grade,t0=t0,word=p,coefficients=z))
        assert got
        result['minimum_q']=min(a['q']for a in got)
        result['literal_half_shell_size']=sum(a['q']==result['minimum_q']for a in got)
    save(output/'result.json',result)
    print(item['name'],complete,n,len(ab),cpu,result.get('minimum_q'),flush=True)
    return result

def main():
    assert os.getpriority(os.PRIO_PROCESS,0)==19
    assert sha(WORKER.read_bytes())==PIN
    plan=read(D/'plan.json')
    picked=[v for v in plan['bounded_cases']if v['descriptors_present']]
    picked.sort(key=lambda v:(not v['primary'],v['rank'],v['fixture']))
    assert len({v['hnf_sha']for v in picked})==len(picked)
    print('launch order',[(v['name'],v['node_allowance'])for v in picked],flush=True)
    errors=[]
    values=[]
    with ThreadPoolExecutor(max_workers=plan['max_parallel'])as pool:
        started={pool.submit(call,v):v['name']for v in picked}
        for future in as_completed(started):
            try:values.append(future.result())
            except Exception as error:
                who=started[future]
                errors.append(dict(input=who,reason=repr(error)))
                print('failed',who,repr(error),flush=True)
    save(D/'finished/summary.json',dict(cases=values,errors=errors,plan=sha((D/'plan.json').read_bytes())))
    assert not errors
if __name__=='__main__':main()
