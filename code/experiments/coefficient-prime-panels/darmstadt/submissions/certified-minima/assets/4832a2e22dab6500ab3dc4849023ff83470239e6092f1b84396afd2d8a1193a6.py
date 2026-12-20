"""Complete Hooiwagen root-cursor proofs for four organizer SVP witnesses."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json,os,subprocess,sys

from flint import fmpz_mat
HERE=Path(__file__).resolve().parent
R=HERE.parent
C=R/'rank184-376-0-callback-head-TBJ7VySv'
F=R/'rank84-258-29-native-priced-section'
SUB=R/'signed-block-phase-validation/submissions'
WORKER=C/'closed-ball'
PIN='a4688bbb88033199f73b1453455bf59413a1a1bed58c3303fea1fa4e7c19ec60'
sys.path[:0]=[str(F),str(C),str(SUB)]
from verification import Basis,wire_bytes
from hall_assessment import svp_limit
from price_affine import shape,cursor
from run_affine import read_cursor,verify_geometry
from reference import ORDER

FIXTURES=('8-15-1703','12-21-1738','16-17-1734','32-51-1710')
NODE_LIMIT=120_000_000
WALL_LIMIT=55

def sha(b):return sha256(b).hexdigest()
def load(p):return json.loads(p.read_bytes())
def save(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def rows(b):return [list(map(int,row.split()))for row in b.splitlines()]

def certify(label):
    start=monotonic()
    case=HERE/label
    direct=load(case/'direct.json')
    raw=wire_bytes(case/'official.hnf.gz')
    assert raw==wire_bytes(case/'preflight.hnf.gz')
    h=Basis.read(raw)
    assert h.sha==direct['sha256'] and label==f'{h.rank}-{h.index}-{h.seed}'
    assert direct['generator_fields']=={'dimension':h.index,'seed':h.seed,'sent':'true'}
    cold=(case/'acquisition.json').read_bytes()
    source=load(case/'acquisition-clock.json')
    inspect=load(case/'exact-acquisition-readback.json')
    old=json.loads(cold)
    assert sha(cold)==source['source_sha'] and old['basis_source']=='cold HNF'
    assert old['input_sha256']==h.sha and old['support']==h.rank and old['organizer_approx_q_max']==h.cutoff
    assert old['runner_sha256']=='0d959fd146854ef24d5aad8ef96980efee470108bbba982755bb54aea0e1130c'
    assert inspect['case']['source_sha']==sha(cold) and inspect['verified_original_sha']==h.sha
    u=(case/'frame.basis').read_bytes()
    b=rows(u); a=fmpz_mat(b)
    assert sha(u)==old['initial_basis_sha256'] and abs(a.det())==h.column[0]
    assert len(b)==h.rank and all(len(v)==h.rank and h.verify(v) for v in b)
    candidate=old['qualifier']
    cap=candidate['q']
    assert h.verify(candidate['word'],cap)[1]==candidate['t0']
    assert cap<=svp_limit(h.rank,h.column[0])==old['organizer_svp_q_max']
    carrier=shape(a,cap)
    verify_geometry(a,carrier)
    descriptor=carrier.wire(NODE_LIMIT)
    (case/'bounds.txt').write_bytes(descriptor)
    marks=(cursor(())+cursor(None)).encode()
    (case/'cursor.txt').write_bytes(marks)
    assert tuple(map(read_cursor,rows(marks)))==((),None)
    prep_wall=monotonic()-start
    argv=['/usr/bin/time','-f','%U %S %e %M %x','-o',str(case/'time.txt'),
         'timeout','--signal=TERM','--kill-after=2s',str(WALL_LIMIT),str(WORKER),'--slice',str(case/'cursor.txt')]
    with (case/'native-stdout.txt').open('xb')as x,(case/'native-stderr.txt').open('xb')as y:
        p=subprocess.run(argv,input=descriptor,stdout=x,stderr=y)
    uc,sysc,elapsed,mem,rc=(case/'time.txt').read_text().strip().splitlines()[-1].split()
    stdout=(case/'native-stdout.txt').read_bytes()
    stderr=(case/'native-stderr.txt').read_bytes()
    e={tag:fields for tag,*fields in (r.split()for r in stderr.splitlines()if r)}
    complete=p.returncode==0 and e[b'status']==[b'end'] and read_cursor(e[b'next']) is None
    if not complete:
        save(case/'result.json',dict(fixture=label,complete=False,exit=p.returncode,
            outcomes={k.decode():[x.decode()for x in v]for k,v in e.items()}))
        return
    assert e[b'order']==[ORDER.encode()] and read_cursor(e[b'begin'])==() and read_cursor(e[b'requested_end']) is None
    assert e[b'closed-ball-slice']==[b'1']
    count=int(e[b'nodes'][0]); leaves=rows(stdout)
    assert 0<count<=NODE_LIMIT and len(leaves)==int(e[b'leaves'][0])
    got={}; zero=0; order=None
    for z in leaves:
        k=carrier.key(tuple(z[::-1]))
        assert carrier.key(())<=k<carrier.key(None)and(order is None or order<k)
        order=k
        if not any(z):
            zero+=1
            continue
        physical=list(map(int,(fmpz_mat([z])*a).entries()))
        q,t=h.verify(physical)
        if q<=cap:
            opp=tuple(-x for x in physical)
            assert tuple(physical) not in got and opp not in got
            got[tuple(physical)]=(q,t)
            got[opp]=(q,-t)
    assert zero==1 and got
    q=min(x[0]for x in got.values())
    shell=[dict(word=list(v),t0=x[1])for v,x in sorted(got.items())if x[0]==q]
    save(case/'result.json',dict(fixture=[h.rank,h.index,h.seed],hnf_sha=h.sha,complete=True,exit=p.returncode,
         cap=cap,minimum_q=q,shell=shell,through=[dict(word=list(v),q=x[0],t0=x[1])for v,x in sorted(got.items())],
         signed_count=len(got),native_visits=count,raw_leaves=len(leaves),raw_zeros=zero,
         desc_sha=sha(descriptor),cursor_sha=sha(marks),full_frame_sha=sha(u),
         geometry=carrier.digest(),archive_sha=sha(cold),worker_sha=PIN,argv=argv,
         native_stdout_sha=sha(stdout),native_stderr_sha=sha(stderr),prior_cpu=source['cp'],
         native_cpu_rounded=float(uc)+float(sysc),native_wall_rounded=float(elapsed),memory_kib=int(mem),
         native_cpu_ns={k:int(e[k.encode()][0])for k in ('setup_cpu_ns','validation_cpu_ns','walk_cpu_ns')},
         geometry_and_input_wall=prep_wall,total_wall=monotonic()-start))
    print(label,q,len(shell),len(got),count,flush=True)

def main():
    assert sha(WORKER.read_bytes())==PIN and os.getpriority(os.PRIO_PROCESS,0)==19
    with ThreadPoolExecutor(max_workers=3)as pool:
        list(pool.map(certify,FIXTURES))
    summary=[load(HERE/l/'result.json')for l in FIXTURES]
    save(HERE/'summary.json',summary)
    assert all(r['complete']for r in summary)

if __name__=='__main__':main()
