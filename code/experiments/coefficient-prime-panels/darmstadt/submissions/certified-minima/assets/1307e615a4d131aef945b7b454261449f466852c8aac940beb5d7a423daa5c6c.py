"""Independently verify the prime-67 descriptor and read all original signed leaves."""
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import re
import sys
from time import monotonic,process_time

from flint import fmpz_mat
from public_forms import pivots
from verification import Basis,cyclotomic

HERE=Path(__file__).resolve().parent
CASE=HERE/'inclusive'
N,ORDER,SEED,CAP,LIMIT=66,67,75,4_220_393,10_000_000_000
INPUT='6a76d9efd9c3c69cfe674f5ba93a8d4988da57e4f4a8b48e2d9e2059b88d94f2'
BASIS='576acd0b3332597350efbd7928b29a4809cfa79d874c8a30aad75b7273aa7a38'
RECEIPT='161c958a1b3dc892d4ef78be7da56f25f0253b8ebaacfd59d8df89ec6cddf1a5'
KERNEL='3ebf5510b3e2b6639ad985b74508ffde446ebfafc597517fe9c48cc109f2a0a4'
LABEL='B42-terminal'


def digest(data):
    return sha256(data).hexdigest()


def rows(data):
    return [list(map(int,line.split())) for line in data.splitlines()]


def encode(vectors):
    return ("".join(" ".join(map(str,vector))+"\n" for vector in vectors)).encode()


def phase(word):
    return tuple(int(v)-int(word[-1]) for v in (0,*word[:-1]))


def checked_data():
    raw=(HERE/'original.hnf').read_bytes()
    hnf=Basis.read(raw)
    assert hnf.sha==INPUT and (hnf.rank,hnf.index,hnf.seed)==(N,ORDER,SEED)
    assert cyclotomic(ORDER)==(1,)*ORDER
    root=(-hnf.column[1])%hnf.column[0]
    assert root!=1 and pow(root,ORDER,hnf.column[0])==1
    wire=(HERE/(LABEL+'.basis')).read_bytes()
    assert digest(wire)==BASIS
    integer=rows(wire)
    assert len(integer)==N and all(len(row)==N and hnf.verify(row) for row in integer)
    basis=fmpz_mat(integer)
    assert abs(basis.det())==hnf.column[0]
    evidence=(HERE/'cold-result.json').read_bytes()
    assert digest(evidence)==RECEIPT
    a=json.loads(evidence)
    assert a['input_sha256']==INPUT and a['basis_source']=='cold HNF'
    assert a['halls']['svp']['stages'][1]['terminal_basis_sha256']==BASIS
    incumbent=a['halls']['svp']['qualifier']['word']
    assert hnf.verify(incumbent,CAP)==(CAP,850)
    return hnf,basis,incumbent


def triangular_gram(triangle,weights):
    T=fmpz_mat(triangle)
    return T.transpose()*fmpz_mat([[a*w for a in row] for row,w in zip(triangle,weights)])


def exact_descriptor(original,basis,witness,payload):
    header,base,weighted,bounds,*triangle=rows(payload)
    scale,cap,limit=header
    assert scale==32768 and cap==CAP and limit in (2_000_000_000,LIMIT)
    assert len(base)==len(weighted)==len(bounds)==len(triangle)==N
    assert min(base+weighted)>0 and min(bounds)>=0
    assert all(len(t)==N and t[i]==scale and not any(t[:i]) for i,t in enumerate(triangle))
    G=basis*basis.transpose()
    first=basis*fmpz_mat(N,1,[1]*N)
    V=ORDER*G-first*first.transpose()
    I=fmpz_mat([[int(i==j) for j in range(N)] for i in range(N)])
    rotation=fmpz_mat([phase(raw) for raw in I.tolist()])
    assert rotation**ORDER==I
    change=basis*rotation*basis.inv()
    U=fmpz_mat(N,N,list(map(int,change.entries())))
    assert U==change and U*basis==basis*rotation and U**ORDER==I and U*V*U.transpose()==V
    F0=triangular_gram(triangle,base)
    F1=triangular_gram(triangle,weighted)
    positive=[]
    matrices=[scale**2*V-ORDER*F0]
    for form in (F0,F1):
        total=fmpz_mat(N,N)
        p=I
        for _ in range(ORDER):
            total+=p*form*p.transpose()
            p=p*U
        assert p==I
        matrices.append(ORDER*scale**2*G-total)
    for matrix in matrices:
        assert matrix==matrix.transpose()
        factors=pivots(matrix)
        assert all(row[0]>0 for _,row in factors)
        positive.append(digest(repr([row[0] for _,row in factors]).encode()))
    V_inverse=V.inv()
    assert bounds==[isqrt(int(CAP*ORDER*V_inverse[i,i])) for i in range(N)]
    budget=scale**2*CAP
    offsets=[sum(abs(x)*b for x,b in zip(t[i+1:],bounds[i+1:])) for i,t in enumerate(triangle)]
    radii=[isqrt(budget//max(d,e)) for d,e in zip(base,weighted)]
    assert max(offsets)<=2**29 and max(radii)<=2**28 and budget<2**63
    assert max(a+b+3*scale for a,b in zip(offsets,radii))<2**31
    assert max(abs(x) for t in triangle for x in t)<2**31
    c0=fmpz_mat([witness])*basis.inv()
    c=fmpz_mat(1,N,list(map(int,c0.entries())))
    assert c==c0
    admitted=[]
    w=tuple(witness)
    for turn in range(ORDER):
        assert tuple(map(int,(c*basis).entries()))==w
        k=tuple(map(int,c.entries()))
        norms=residuals(k,triangle,base,weighted)
        if max(norms)<=budget:
            assert all(abs(a)<=b for a,b in zip(k,bounds))
            admitted.append(turn)
        original.verify(list(w))
        c=c*U
        w=phase(w)
    assert w==tuple(witness) and admitted
    details=dict(exact_base_positive_minors_sha256=positive[0],exact_orbit_matrices_sha256=positive[1:],
                 max_coefficient=max(bounds),max_triangular_offset=max(offsets),max_scalar_radius=max(radii),
                 residual_budget=budget,exact_admitted_witness_phases=admitted)
    return header,base,weighted,bounds,triangle,details


def residuals(coordinates,triangle,base,weighted):
    r=[sum(a*z for a,z in zip(t[i:],coordinates[i:])) for i,t in enumerate(triangle)]
    return tuple(sum(w*x*x for w,x in zip(weights,r)) for weights in (base,weighted))


def prepare():
    started,wall=process_time(),monotonic()
    original,basis,witness=checked_data()
    choice=HERE/'priced'/(LABEL+'-price.json')
    price=json.loads(choice.read_bytes())
    assert price['frame_sha256']==BASIS and price['pricing']['continuum_two']<10_000_000_000
    original_descriptor=(HERE/'priced'/(LABEL+'-descriptor.txt')).read_bytes()
    assert digest(original_descriptor)==price['descriptor_sha256']
    header,base,weighted,bounds,triangle,proof=exact_descriptor(original,basis,witness,original_descriptor)
    assert header[2]==2_000_000_000
    wire=encode([[header[0],CAP,LIMIT],base,weighted,bounds,*triangle])
    source=(HERE/'orbit-original.cpp').read_bytes()
    assert digest(source)==KERNEL and source.count(b'constexpr int n=58;')==1
    native=source.replace(b'constexpr int n=58;',b'constexpr int n=66;')
    key=b'if (++nodes>limit) { cerr<<"node limit "<<nodes<<"\\n"; exit(2); }'
    assert native.count(key)==1
    native=native.replace(key,key+b'\n        if ((nodes & ((i64(1)<<26)-1))==0) cerr<<"progress "<<nodes<<" "<<leaves<<"\\n";')
    assert not CASE.exists()
    CASE.mkdir()
    (CASE/'worker-input.txt').write_bytes(wire)
    (CASE/'orbit66-progress.cpp').write_bytes(native)
    record=dict(fixture=[N,ORDER,SEED],hnf_sha=INPUT,basis_sha=BASIS,producer_sha=RECEIPT,
                selected_form_receipt_sha=digest(choice.read_bytes()),candidate_cap=CAP,node_limit=LIMIT,
                wall_limit=900,source_sha=digest(native),released_kernel_sha=KERNEL,descriptor_sha=digest(wire),
                proof=proof,form_readback_cpu=process_time()-started,form_readback_wall=monotonic()-wall)
    (CASE/'preflight.json').write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
    files=('worker-input.txt','orbit66-progress.cpp','preflight.json')
    (CASE/'INPUT-SHA256SUMS').write_text(''.join(f'{digest((CASE/name).read_bytes())}  {name}\n' for name in files))
    print(json.dumps(record),flush=True)


def finish():
    started,wall=process_time(),monotonic()
    original,basis,witness=checked_data()
    pre=json.loads((CASE/'preflight.json').read_bytes())
    payload=(CASE/'worker-input.txt').read_bytes()
    assert digest(payload)==pre['descriptor_sha']
    header,base,weighted,bounds,triangle,proof=exact_descriptor(original,basis,witness,payload)
    assert proof==pre['proof'] and header[2]==LIMIT
    budget=proof['residual_budget']
    raw=(CASE/'kernel.stdout').read_bytes()
    log=(CASE/'kernel.stderr').read_text().strip().splitlines()
    code=int((CASE/'kernel.exit').read_text())
    count=None
    leaves=None
    if code==0:
        count,leaves=map(int,log[-1].split())
        assert 0<count<=LIMIT
    elif code==2:
        count=int(re.fullmatch(r'node limit (\d+)',log[-1]).group(1))
        assert count==LIMIT+1
    else:
        assert code in (124,137),(code,log[-1:])
    seen=set()
    recovered={}
    discarded=0
    for line in raw.splitlines(keepends=True):
        if not line.endswith(b'\n'):
            assert code!=0
            discarded=len(line)
            break
        co=tuple(map(int,line.split()))
        assert len(co)==N and co not in seen
        seen.add(co)
        assert next((v for v in reversed(co) if v),0)>=0
        assert all(abs(v)<=b for v,b in zip(co,bounds))
        assert max(residuals(co,triangle,base,weighted))<=budget
        if not any(co):
            continue
        row=tuple(map(int,(fmpz_mat([list(co)])*basis).entries()))
        signed=row
        for _ in range(ORDER):
            grade,t0=original.verify(list(signed))
            if grade<=CAP:
                recovered[signed]=(grade,t0)
                recovered[tuple(-v for v in signed)]=(grade,-t0)
            signed=phase(signed)
        assert signed==row
    if code==0:
        assert len(seen)==leaves and (0,)*N in seen
        assert recovered[tuple(witness)]==(CAP,850)
    best=min((q for q,_ in recovered.values()),default=None)
    words=[dict(q=q,t0=t0,word=word) for word,(q,t0) in sorted(recovered.items())]
    firsts=[a['word'] for a in words if a['q']==best] if code==0 else []
    receipt=dict(fixture=[N,ORDER,SEED],hnf_sha=INPUT,basis_sha=BASIS,cap=CAP,limit=LIMIT,
                 descriptor_sha=pre['descriptor_sha'],complete=code==0,native_exit=code,
                 nodes=count,observed_best=best,minimum_q=best if code==0 else None,checked_half_leaves=len(seen),
                 signed_through_cap=len(words),signed_firsts=firsts,signed=words,discarded_partial_final_bytes=discarded,
                 latest_progress=next((s for s in reversed(log) if s.startswith('progress ')),None),
                 native_diagnostic=log[-1] if log else None,stdout_sha=digest(raw),
                 stderr_sha=digest((CASE/'kernel.stderr').read_bytes()),
                 clock=(CASE/'kernel.time').read_text().strip(),compile_clock=(CASE/'compile.time').read_text().strip(),
                 readback_cpu=process_time()-started,readback_wall=monotonic()-wall)
    (CASE/'verified-readback.json').write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in receipt.items() if k not in ('signed','signed_firsts')}),
          f'signed_firsts {len(firsts)}',flush=True)


if __name__=='__main__':
    {'prepare':prepare,'finish':finish}[sys.argv[1]]()
