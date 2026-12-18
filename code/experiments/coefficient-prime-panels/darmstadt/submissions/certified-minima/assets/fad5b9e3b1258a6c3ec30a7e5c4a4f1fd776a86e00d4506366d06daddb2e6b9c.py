"""Search prime-power cyclotomic ideals in the centered cyclic coefficient metric."""
import hashlib
import json
import math
import re
import resource
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

import numpy as np
from flint import fmpz_mat
from scipy.optimize import minimize
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits

from independent import ARCHIVE, HERE, PUBLIC, integers
from public_forms import lower_form, pivots


def setup(n, conductor):
    order = conductor // 2 if conductor % 2 == 0 else conductor
    stride = order - n
    p = order // stride
    assert p in (3, 59) and p * stride == order
    folder = HERE / f"{n}-{conductor}"
    with zipfile.ZipFile(ARCHIVE / f"rank{n}.zip") as archive:
        raw = archive.read(f"ideallatticedim{n}index{conductor}seed0.txt")
    lines = raw.splitlines()
    assert len(lines) == n+3 and integers(lines[-2]) == [n, conductor, 0]
    modulus = integers(lines[0])[0]
    root = -integers(lines[1])[0] % modulus
    basis = fmpz_mat(n, n, integers((folder/"reduced.txt").read_bytes()))
    powers = fmpz_mat(n, 1, [pow(root, i, modulus) for i in range(n)])
    H = fmpz_mat([integers(line) for line in lines[:n]])
    assert H.det() == modulus and abs(basis.det()) == modulus
    assert all(x % modulus == 0 for x in (H*powers).entries()+(basis*powers).entries())
    sign = -1 if conductor == 2*order else 1
    assert sum((sign**(j*stride))*pow(root,j*stride,modulus) for j in range(p)) % modulus == 0
    reference=ARCHIVE/f"published-{n}-{conductor}.html"
    best=None
    if conductor!=59 and reference.exists():
        best=integers(reference.read_bytes())
        assert len(best)==n and (fmpz_mat([best])*powers)[0,0] % modulus==0
    return folder, raw, basis, modulus, root, p, stride, sign, best


def centered_data(basis,p,stride,sign):
    n=basis.nrows()
    rows=np.array(basis.tolist(),dtype=np.int64)
    augmented=np.pad(rows*(sign**np.arange(n)),((0,0),(0,stride)))
    blocks=augmented.reshape(n,p,stride)
    sums=blocks.sum(axis=1)
    centered=(p*blocks-sums[:,None,:]).reshape(n,p*stride)
    V=p*(basis*basis.transpose())-fmpz_mat(sums.tolist())*fmpz_mat(sums.T.tolist())
    assert fmpz_mat(centered.tolist())*fmpz_mat(centered.T.tolist())==p*V
    shifted=np.roll(augmented,1,axis=1).reshape(n,p,stride)
    rotated=((shifted[:,:-1,:]-shifted[:,-1:,:]).reshape(n,n)*(sign**np.arange(n)))
    Uq=fmpz_mat(rotated.tolist())*basis.inv()
    U=fmpz_mat(n,n,[int(x) for x in Uq.entries()])
    assert Uq==U and U**(p*stride)==fmpz_mat(np.eye(n,dtype=int).tolist())
    assert U*V*U.transpose()==V
    return centered,V,U


def fit(centered,p,cap):
    n,h=centered.shape
    q,r=np.linalg.qr(centered.T.astype(float)/p)
    spectrum=abs(np.fft.fft(q,axis=0,norm="ortho"))**2
    spectrum=spectrum[[j for j in range(1,(h+1)//2) if j%p]]
    assert np.max(abs(spectrum.sum(axis=1)-1)) < 1e-10
    suffix=np.tri(n)[:,::-1]
    base=np.array([k*.5*math.log(math.pi*cap)-math.lgamma(1+k/2)
                   -sum(np.log(abs(r.diagonal()[-k:]))) for k in range(1,n+1)])
    weights=np.ones(n)
    for iteration in range(5):
        mixes=np.linspace(0,1,65)
        curves=base[None,:]-.5*np.log1p(mixes[:,None]*(weights-1))@suffix.T
        mix=(np.ones(n) if iteration==0 else mixes[np.argmin(curves,axis=0)])
        def price(weights):
            factors=1+mix[:,None]*(weights-1)
            curve=base-.5*(np.log(factors)*suffix).sum(1)
            total=logsumexp(curve)
            gradient=(-.5*mix[:,None]*suffix/factors*np.exp(curve-total)[:,None]).sum(0)
            return total,gradient
        opt=minimize(price,weights,jac=True,method="SLSQP",bounds=[(.002,12.)]*n,
                     constraints=[dict(type="ineq",fun=lambda x:1-spectrum@x,jac=lambda x:-spectrum)],
                     options=dict(maxiter=120,ftol=1e-8))
        assert np.isfinite(opt.x).all()
        weights=opt.x/max(1.,max(spectrum@opt.x))
    return weights


def run(n,cond,mode):
    folder,raw,B,P,r,p,stride,sign,known=setup(n,cond)
    start=time.process_time()
    cap=sum(i*i for i in known) if known is not None else int(mode) if mode.isdigit() else 4400000
    centered,V,U=centered_data(B,p,stride,sign)
    h=p*stride;scale,integer,tri=lower_form(V)
    base=[int(x)//p for x in integer]
    T=fmpz_mat(tri)
    def gram(weights):
        return T.transpose()*fmpz_mat([[w*t for t in row] for w,row in zip(weights,tri)])
    pivots(scale**2*V-p*gram(base))
    opt=fit(centered,p,cap)
    physical=B*B.transpose()
    for shrink in (0.999,0.995,0.98,0.95,0.90):
        weighted=[max(1,int(x*y*shrink)) for x,y in zip(base,opt)]
        unit=gram(weighted);total=unit
        for _ in range(1,h):
            unit=U*unit*U.transpose()
            total=total+unit
        try:
            pivots(h*scale**2*physical-total)
            break
        except ValueError:
            continue
    else:
        raise ValueError("Failed to certify the cyclic averaged form")
    # The base form covers all cyclic images of any through-cap word.
    inv=V.inv()
    bounds=[math.isqrt(int(cap*p*inv[j,j])) for j in range(n)]
    guard=25_000_000_000
    payload=[[scale,cap,guard],base,weighted,bounds,*tri]
    wire=("\n".join(" ".join(map(str,v)) for v in payload)+"\n").encode()
    table=dict(n=n,conductor=cond,official=hashlib.sha256(raw).hexdigest(),order=h,prime=p,
               cap=cap,shrink=shrink,base=base,weighted=weighted,triangle=tri,bounds=bounds,
               source_basis=hashlib.sha256((folder/"reduced.txt").read_bytes()).hexdigest(),
               wire=hashlib.sha256(wire).hexdigest(),certificate_cpu=time.process_time()-start)
    (folder/"cycle-forms.json").write_text(json.dumps(table,separators=(",",":"))+"\n")
    if mode=="form":return
    source=(PUBLIC/"orbit.cpp").read_text().replace("constexpr int n=64;",f"constexpr int n={n};")
    assert f"constexpr int n={n};" in source
    with tempfile.TemporaryDirectory() as tmp:
        cpp,exe=Path(tmp)/"orbit.cpp",Path(tmp)/"orbit"
        cpp.write_text(source)
        subprocess.run(["c++","-std=c++17","-O3",str(cpp),"-o",str(exe)],check=True)
        tic=sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2])
        job=subprocess.run([exe],input=wire,capture_output=True,check=True)
        cpu=sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2])-tic
    visited,leaves=integers(job.stderr);shell={}
    assert len(job.stdout.splitlines())==leaves
    for line in job.stdout.splitlines():
        c=fmpz_mat([integers(line)])
        if not any(c.entries()):continue
        for _ in range(h):
            z=tuple(map(int,(c*B).entries()));grade=sum(x*x for x in z)
            if grade<=cap:
                assert sum(x*pow(r,j,P) for j,x in enumerate(z))%P==0
                shell[z]=shell[tuple(-x for x in z)]=grade
            c=c*U
    if known is not None:assert tuple(known) in shell
    mu=min(shell.values(),default=None)
    result=dict(official=table["official"],n=n,conductor=cond,cap=cap,
                used_forms=hashlib.sha256((folder/"cycle-forms.json").read_bytes()).hexdigest(),
                visited=visited,half_leaves=leaves,through_cap=len(shell),minimum=mu,
                firsts=sorted(v for v,k in shell.items() if k==mu),solver_cpu=cpu,
                solver_source=hashlib.sha256(source.encode()).hexdigest())
    destination=folder/("cycle-closed.json" if shell else f"cycle-empty-{cap}.json")
    destination.write_text(json.dumps(result,indent=1)+"\n")
    print(n,cond,mu,len(result['firsts']),visited,cpu,flush=True)


if __name__=="__main__":
    with threadpool_limits(1):
        run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3] if len(sys.argv)>3 else "search")
