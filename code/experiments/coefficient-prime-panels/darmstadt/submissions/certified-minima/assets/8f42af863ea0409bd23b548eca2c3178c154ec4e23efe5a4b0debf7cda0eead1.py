"""Independent fixed descriptor verification and signed shell readback."""

import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import sys
import time

from flint import fmpz_mat as Z
from public_forms import pivots

N=70
ORDER=71
CAP=4141429
LIMIT=10_000_000_000
HNF="2737372692a482ef3b10ea7174df7a07504fa78d22ba062a7b50139bef899eab"
PRODUCER="68c857c9bb00f86365790af53f5fa91a4dc744b07fc0b81f1922a871d30c99f5"
KNOWN_BASES={
    "B64-terminal":"f697d7f1e514882806276632b646b5f2083b13aa3409cde462b43e8efa15e21d",
    "B52-terminal":"5a7ca27559fcab7a619012a700afc097a8ed5171816dc76b060606d646acc2e7",
    "B70-phase-save":"dfda8ae06af3164759a7e295d26fd3a5768a05d9651e9785fa3efdfdd54f3f55",
}
KERNEL="3ebf5510b3e2b6639ad985b74508ffde446ebfafc597517fe9c48cc109f2a0a4"


def h(raw):
    return sha256(raw).hexdigest()


def read_data(root,label):
    assert label in KNOWN_BASES
    original=gzip.decompress((root/"70-71-66.hnf.gz").read_bytes())
    assert h(original)==HNF
    lines=original.strip().splitlines()
    assert len(lines)==N+3 and lines[-3].strip()==b"]"
    assert tuple(map(int,lines[-2].split()))==(N,71,66)
    assert [int(v) for v in lines[-1].strip(b" []").split()]==[1]*ORDER
    O=[list(map(int,line.strip(b" []").split())) for line in lines[:N]]
    assert all(len(r)==N and all(r[j]==int(i==j) for j in range(1,N)) for i,r in enumerate(O))
    first=[row[0] for row in O]
    p=first[0]
    root_eval=-first[1]%p
    assert (sum(pow(root_eval,k,p) for k in range(ORDER)))%p==0
    frame=(root/f"{label}.basis").read_bytes()
    assert h(frame)==KNOWN_BASES[label]
    B=Z([list(map(int,line.split())) for line in frame.splitlines()])
    assert B.ncols()==B.nrows()==N and abs(B.det())==p
    assert all((int(row[0])-sum(int(a)*b for a,b in zip(row[1:],first[1:])))%p==0
               for row in B.tolist())
    return first,B,root_eval


def read_descriptor(wire):
    header,d,e,bounds,*rows=[list(map(int,line.split())) for line in wire.splitlines()]
    S,cap,limit=header
    assert S==32768 and cap==CAP and min(d)>0 and min(e)>0 and min(bounds)>=0
    assert len(rows)==len(d)==len(e)==len(bounds)==N
    assert all(len(row)==N and row[i]==S and not any(row[:i]) for i,row in enumerate(rows))
    return S,limit,d,e,bounds,rows


def mkform(rows,w):
    T=Z(rows)
    return T.transpose()*Z([[x*t for t in row] for x,row in zip(w,rows,strict=True)])


def physical_turn(w):
    # Multiplication by X modulo 1+X+...+X^70.
    return tuple(a-w[-1] for a in (0,*w[:-1]))


def arithmetic(first,word):
    q=sum(x*x for x in word)
    num=word[0]-sum(a*b for a,b in zip(word[1:],first[1:]))
    t,rem=divmod(num,first[0])
    assert not rem
    return q,t


def checksums(stage,files):
    (stage/"INPUT-SHA256SUMS").write_text("".join(
        f"{h((stage/name).read_bytes())}  {name}\n" for name in files))


def prepare(root,location,stage,label):
    before,wall=time.process_time(),time.monotonic()
    first,B,r=read_data(root,label)
    p=first[0]
    raw=(location/f"{label}-descriptor.txt").read_bytes()
    priced=json.loads((location/f"{label}-price.json").read_bytes())
    assert priced["descriptor_sha256"]==h(raw)
    S,unused,d,e,bounds,rows=read_descriptor(raw)
    assert unused==2_000_000_000
    G=B*B.transpose()
    col=B*Z(N,1,[1]*N)
    V=ORDER*G-col*col.transpose()
    assert all(x%p==0 for x in (B*Z(N,1,[pow(r,j,p) for j in range(N)])).entries())
    identity=Z([[int(i==j) for j in range(N)] for i in range(N)])
    M=Z([list(physical_turn(v)) for v in identity.tolist()])
    assert M**ORDER==identity
    rational=B*M*B.inv()
    transform=Z(N,N,[int(c) for c in rational.entries()])
    assert rational==transform and transform*B==B*M and transform**ORDER==identity
    assert transform*V*transform.transpose()==V
    F0,F1=mkform(rows,d),mkform(rows,e)
    average=Z(N,N)
    power=identity
    for _ in range(ORDER):
        average+=power*F1*power.transpose()
        power=power*transform
    assert power==identity
    initial_residual=pivots(S*S*V-ORDER*F0)
    average_residual=pivots(ORDER*S*S*G-average)
    inv=V.inv()
    assert bounds==[isqrt(int(CAP*ORDER*inv[i,i])) for i in range(N)]
    budget=S*S*CAP
    offset=max(sum(abs(t)*v for t,v in zip(row[i+1:],bounds[i+1:])) for i,row in enumerate(rows))
    max_radius=max(isqrt(budget//max(a,b)) for a,b in zip(d,e,strict=True))
    assert budget<2**63 and offset<=2**29 and max_radius<=2**28
    raw_parent=(root/"producer.json").read_bytes()
    assert h(raw_parent)==PRODUCER
    witness=tuple(json.loads(raw_parent)["halls"]["svp"]["qualifier"]["word"])
    assert arithmetic(first,witness)==(CAP,981)
    coefficient=Z([list(witness)])*B.inv()
    exact=Z([[int(v) for v in coefficient.entries()]])
    assert coefficient==exact
    admitting=[]
    for phase in range(ORDER):
        c=list(map(int,exact.entries()))
        if next(v for v in c[::-1] if v)<0:
            c=[-v for v in c]
        residual=[sum(t*x for t,x in zip(row[i:],c[i:])) for i,row in enumerate(rows)]
        costs=[sum(a*v*v for a,v in zip(weights,residual)) for weights in (d,e)]
        if max(costs)<=budget:
            assert all(abs(x)<=b for x,b in zip(c,bounds))
            admitting.append(dict(phase=phase,costs=costs,coefficients=c))
        exact=exact*transform
    assert admitting
    worker=(root/"orbit-original.cpp").read_bytes()
    assert h(worker)==KERNEL
    changed=worker.replace(b"constexpr int n=58;",b"constexpr int n=70;")
    assert changed!=worker
    marker=b'if (++nodes>limit) { cerr<<"node limit "<<nodes<<"\\n"; exit(2); }'
    assert changed.count(marker)==1
    changed=changed.replace(marker,marker+b'\n        if ((nodes & ((i64(1)<<26)-1))==0) cerr<<"progress "<<nodes<<" "<<leaves<<"\\n";')
    stage.mkdir()
    input_wire=("\n".join(" ".join(map(str,v)) for v in [[S,CAP,LIMIT],d,e,bounds,*rows])+"\n").encode()
    (stage/"worker-input.txt").write_bytes(input_wire)
    (stage/"orbit70-progress.cpp").write_bytes(changed)
    (stage/"basis.basis").write_bytes((root/f"{label}.basis").read_bytes())
    (stage/"original.hnf.gz").write_bytes((root/"70-71-66.hnf.gz").read_bytes())
    report=dict(status="exact forms and native arithmetic verified",label=label,fixture=[N,ORDER,66],hnf_sha256=HNF,
        basis_sha256=KNOWN_BASES[label],p=str(p),input_provenance_sha256=PRODUCER,
        candidate_q=CAP,qualified_rotation_addresses=admitting,
        scale=S,node_limit=LIMIT,wall_limit_seconds=900,residual_budget=budget,
        max_triangular_offset=offset,max_scalar_radius=max_radius,largest_coefficient_bound=max(bounds),
        base_positive_leading_minors_sha256=h(str([s[1][0] for s in initial_residual]).encode()),
        average_positive_leading_minors_sha256=h(str([s[1][0] for s in average_residual]).encode()),
        original_kernel_source_sha256=KERNEL,search_source_sha256=h(changed),descriptor_sha256=h(input_wire),
        independent_price_receipt_sha256=h((location/f"{label}-price.json").read_bytes()),
        arithmetic_cpu=time.process_time()-before,arithmetic_wall=time.monotonic()-wall)
    (stage/"preflight.json").write_text(json.dumps(report,indent=2)+"\n")
    checksums(stage,["worker-input.txt","orbit70-progress.cpp","basis.basis","original.hnf.gz","preflight.json"])
    print(json.dumps({k:report[k] for k in report if k not in ("qualified_rotation_addresses","p")}),flush=True)


def finish(root,stage):
    before,wall=time.process_time(),time.monotonic()
    rec=json.loads((stage/"preflight.json").read_bytes())
    first,B,_=read_data(root,rec["label"])
    descriptor=(stage/"worker-input.txt").read_bytes()
    assert h(descriptor)==rec["descriptor_sha256"]
    S,limit,d,e,bounds,rows=read_descriptor(descriptor)
    assert limit==LIMIT
    budget=S*S*CAP
    stdout=(stage/"kernel.stdout").read_bytes()
    stderr=(stage/"kernel.stderr").read_text()
    code=int((stage/"kernel.exit").read_text())
    complete=code==0
    if complete:
        nodes,leaves=map(int,stderr.splitlines()[-1].split())
    else:
        nodes=leaves=None
    seen=set()
    shell={}
    damage=0
    for line in stdout.splitlines(keepends=True):
        if not line.endswith(b"\n"):
            assert not complete
            damage=len(line)
            break
        c=tuple(map(int,line.split()))
        assert len(c)==N and next((v for v in c[::-1] if v),0)>=0 and c not in seen
        seen.add(c)
        assert all(abs(x)<=b for x,b in zip(c,bounds))
        residue=[sum(t*x for t,x in zip(row[i:],c[i:])) for i,row in enumerate(rows)]
        for values in (d,e):
            assert sum(w*x*x for w,x in zip(values,residue))<=budget
        if not any(c):
            continue
        w=tuple(map(int,(Z([list(c)])*B).entries()))
        start=w
        for _ in range(ORDER):
            grade,coefficient=arithmetic(first,w)
            if grade<=CAP:
                shell[w]=(grade,coefficient)
                opposite=tuple(-x for x in w)
                shell[opposite]=(grade,-coefficient)
            w=physical_turn(w)
        assert w==start
    if complete:
        assert len(seen)==leaves and nodes<=LIMIT
    best=min((v[0] for v in shell.values()),default=None)
    if complete:
        assert best is not None and best<=CAP
    readback=dict(fixture=rec["fixture"],hnf_sha256=HNF,certified_input_sha256=rec["descriptor_sha256"],
        completed_full_tree=complete,worker_exit=code,final_native_nodes=nodes,
        checked_half_leaves=len(seen),discarded_partial_final_bytes=damage,
        last_progress=next((s for s in reversed(stderr.splitlines()) if s.startswith("progress ")),None),
        final_diagnostic=stderr.splitlines()[-1] if stderr else None,
        signed_original_count=len(shell),lowest_observed_q=best,
        certified_original_minimum_q=best if complete else None,
        signed=[dict(q=v[0],t0=v[1],word=w) for w,v in sorted(shell.items())],
        kernel_stdout_sha256=h(stdout),kernel_stderr_sha256=h(stderr.encode()),
        readback_cpu=time.process_time()-before,readback_wall=time.monotonic()-wall)
    (stage/"verified-readback.json").write_text(json.dumps(readback,indent=2)+"\n")
    print(json.dumps({k:v for k,v in readback.items() if k!="signed"}),flush=True)


if __name__=="__main__":
    sys.set_int_max_str_digits(0)
    mode,*args=sys.argv[1:]
    if mode=="prepare":
        prepare(Path(args[0]),Path(args[1]),Path(args[2]),args[3])
    elif mode=="finish":
        finish(*map(Path,args))
    else:
        raise ValueError("Expected prepare or finish")
