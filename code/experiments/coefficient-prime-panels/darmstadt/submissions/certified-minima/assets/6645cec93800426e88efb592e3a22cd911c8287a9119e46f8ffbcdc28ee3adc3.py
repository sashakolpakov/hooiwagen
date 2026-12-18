"""Exact prime-cycle form preparation and cost pricing, with no tree walk."""

import gzip
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt,lgamma,log,pi
from pathlib import Path
import sys
import time

from flint import arb,ctx,fmpz_mat as Z
import numpy as np

from public_forms import lower_form,pivots

N=70
ORDER=71
CAP=4141429
HNF="2737372692a482ef3b10ea7174df7a07504fa78d22ba062a7b50139bef899eab"
BASES={
    "B64-terminal":"f697d7f1e514882806276632b646b5f2083b13aa3409cde462b43e8efa15e21d",
    "B70-phase-save":"dfda8ae06af3164759a7e295d26fd3a5768a05d9651e9785fa3efdfdd54f3f55",
}


def digest(raw):
    return sha256(raw).hexdigest()


def words(path):
    return [list(map(int,line.split())) for line in path.read_bytes().splitlines()]


def official(path):
    raw=gzip.decompress(path.read_bytes())
    assert digest(raw)==HNF
    lines=raw.strip().splitlines()
    assert len(lines)==N+3 and lines[-3].strip()==b"]"
    assert tuple(map(int,lines[-2].split()))==(N,ORDER,66)
    assert list(map(int,lines[-1].strip(b" []").split()))==[1]*(N+1)
    rows=[list(map(int,line.strip(b" []").split())) for line in lines[:N]]
    assert all(len(row)==N and all(row[k]==int(j==k) for k in range(1,N)) for j,row in enumerate(rows))
    p=rows[0][0]
    r=-rows[1][0]%p
    assert r!=1 and pow(r,ORDER,p)==1 and sum(pow(r,j,p) for j in range(ORDER))%p==0
    assert all((row[0]+pow(r,j,p))%p==0 for j,row in enumerate(rows[1:],1))
    return p,r


def turn(v):
    return [-(v[-1])] + [a-v[-1] for a in v[:-1]]


def authenticated_basis(path,p,r):
    raw=path.read_bytes()
    key=path.stem
    assert digest(raw)==BASES[key]
    B=Z(words(path))
    assert B.nrows()==B.ncols()==N and abs(B.det())==p
    powers=Z(N,1,[pow(r,j,p) for j in range(N)])
    assert all(x%p==0 for x in (B*powers).entries())
    g=B*B.transpose()
    sums=Z(N,1,[sum(row) for row in B.tolist()])
    v=ORDER*g-sums*sums.transpose()
    shifted=Z([turn(row) for row in B.tolist()])
    fractions=shifted*B.inv()
    U=Z(N,N,[int(x) for x in fractions.entries()])
    assert fractions==U and U*B==shifted
    assert U**ORDER==Z([[int(i==j) for j in range(N)] for i in range(N)])
    assert U*v*U.transpose()==v
    rows=np.pad(np.array(B.tolist(),dtype=np.int64),((0,0),(0,1)))
    centered=ORDER*rows-rows.sum(1)[:,None]
    exact=Z(centered.tolist())
    assert exact*exact.transpose()==ORDER*v
    return B,g,v,U,centered


def fit_spectrum(centered,base):
    q,_=np.linalg.qr(centered.T.astype(float)/ORDER)
    spectrum=abs(np.fft.fft(q,axis=0,norm="ortho"))[1:(ORDER+1)//2]**2
    assert np.max(np.abs(spectrum.sum(1)-1))<1.e-10
    mask=np.tri(N)[:,::-1]
    depth=np.arange(1,N+1)
    cost=np.array([d*.5*log(pi*CAP)-lgamma(1+d/2) for d in depth])
    cost-=.5*np.cumsum(np.log(base[::-1]))
    w=np.full(N,.7)
    for round_num in range(5):
        mixes=np.linspace(0,1,65)
        under=cost[None,:]-.5*np.log1p(mixes[:,None]*(w-1))@mask.T
        mix=np.ones(N) if round_num==0 else mixes[np.argmin(under,axis=0)]

        def evaluate(vector,mu,derivative=False):
            slack=1-spectrum@vector
            low=vector-.002
            high=12.-vector
            if min(slack)<=0 or min(low)<=0 or min(high)<=0:
                return np.inf
            fact=1+mix[:,None]*(vector-1)
            values=cost-.5*(np.log(fact)*mask).sum(1)
            peak=max(values)
            soft=np.exp(values-peak)
            probability=soft/soft.sum()
            objective=peak+log(soft.sum())-mu*(np.log(slack).sum()+np.log(low).sum()+np.log(high).sum())
            if not derivative:
                return objective
            rows=-.5*mix[:,None]*mask/fact
            average=probability@rows
            gradient=average+mu*(spectrum.T@(1/slack)-1/low+1/high)
            hessian=rows.T@(probability[:,None]*rows)-np.outer(average,average)
            hessian+=np.diag(2*(probability[:,None]*rows*rows).sum(0)+mu*(1/low**2+1/high**2))
            hessian+=mu*(spectrum.T@((1/slack**2)[:,None]*spectrum))
            return objective,gradient,hessian

        for mu in (.12,.03,.008,.002,.0005):
            for _ in range(18):
                objective,gradient,hessian=evaluate(w,mu,True)
                delta=np.linalg.solve(hessian,-gradient)
                gain=gradient@delta
                if -gain<1e-9:
                    break
                step=1.
                for _ in range(50):
                    trial=w+step*delta
                    if evaluate(trial,mu)<=objective+.01*step*gain:
                        w=trial
                        break
                    step*=.5
                else:
                    break
    assert max(spectrum@w)<1
    return w


def definite(A):
    assert A==A.transpose()
    poly=(-A).charpoly()
    assert len(poly)==N+1 and all(t>0 for t in poly)
    return digest(repr(list(map(int,poly))).encode())


def form(base,T):
    return T.transpose()*Z([[w*v for v in row] for w,row in zip(base,T.tolist())])


def all_prices(base,weighted,cap):
    """Continuum proxy, then independent Arb enclosure of the theta bound."""
    n=len(base)
    gs=np.linspace(0,1,33)
    da=np.array(base,dtype=float)
    db=np.array(weighted,dtype=float)
    mixed=da[None,:]+gs[:,None]*(db-da)[None,:]
    base_est=[]
    two_est=[]
    rigorous=arb(1)
    selected=[]

    def theta_float(t):
        transforms=t<pi
        x=np.where(transforms,pi*pi/t,t)
        j=np.arange(1,6,dtype=float)
        out=np.log1p(2*np.exp(-x[...,None]*j*j).sum(-1))
        return out+np.where(transforms,.5*np.log(pi/t),0.)

    def theta_ball(t):
        dual=t<arb.pi()
        x=arb.pi()**2/t if dual else t
        tail=(-(7*7)*x).exp()/(1-(-15*x).exp())
        bound=1+2*(sum((-(j*j)*x).exp() for j in range(1,7))+tail)
        return bound*(arb.pi()/t).sqrt() if dual else bound

    for k in range(1,n+1):
        radius=k*.5*log(pi*cap)-lgamma(1+k/2)
        base_est.append(radius-.5*sum(np.log(da[-k:])))
        two_est.append(radius-.5*max(np.log(mixed[:,-k:]).sum(1)))
        candidates=np.exp(np.linspace(-2.,3.25,58))*k/(2*cap)
        t=candidates[None,:,None]*mixed[:,None,-k:]
        objective=candidates[None,:]*cap+theta_float(t).sum(2)
        degree,j=np.unravel_index(int(np.argmin(objective)),objective.shape)
        beta=Fraction(float(candidates[j]))
        gamma=Fraction(int(degree),32)
        beta_arb=arb(beta.numerator)/beta.denominator
        count=(beta_arb*cap).exp()
        for a,b in zip(base[-k:],weighted[-k:]):
            weight=(1-gamma)*int(a)+gamma*int(b)
            count*=theta_ball(beta_arb*weight.numerator/weight.denominator)
        rigorous+=(count+1)/2
        selected.append(dict(k=k,beta=str(beta),gamma=str(gamma),
                             signed_log2_upper=str(((count+1)/2).log()/arb(2).log())))
    total=(rigorous.log()/arb(2).log()).upper()
    return dict(continuum_single=float((1+sum(np.exp(base_est)))/2),
                continuum_two=float((1+sum(np.exp(two_est)))/2),
                rigorous_node_upper_log2=str(total),
                rigorously_le_2B=rigorous.upper()<=arb(2000000000),per_depth=selected)


def run_case(path,p,r,output):
    start,wall=time.process_time(),time.monotonic()
    B,g,v,U,centered=authenticated_basis(path,p,r)
    S,w,T=lower_form(v)
    base=[int(x)//ORDER for x in w]
    assert min(base)>0
    T=Z(T)
    control=definite(S*S*v-ORDER*form(base,T))
    estimates=fit_spectrum(centered,np.array(base,dtype=float))
    for shrink in (.999,.995,.98,.95,.90):
        weighted=[max(1,int(b*t*shrink)) for b,t in zip(base,estimates)]
        cur=form(weighted,T)
        average=cur
        for _ in range(1,ORDER):
            cur=U*cur*U.transpose()
            average=average+cur
        try:
            other=definite(ORDER*S*S*g-average)
            break
        except AssertionError:
            continue
    else:
        raise ValueError("Orbit averaged positivity did not verify")
    iv=v.inv()
    bounds=[isqrt(int(CAP*ORDER*iv[i,i])) for i in range(N)]
    triangle=[list(map(int,row)) for row in T.tolist()]
    offset=max(sum(abs(a)*t for a,t in zip(row[i+1:],bounds[i+1:])) for i,row in enumerate(triangle))
    budget=S*S*CAP
    radii=max(isqrt(budget//max(d,e)) for d,e in zip(base,weighted))
    assert S==32768 and offset<=2**29 and radii<=2**28 and budget<2**63
    descriptor=("\n".join(" ".join(map(str,v)) for v in
        [[S,CAP,2000000000],base,weighted,bounds,*triangle])+"\n").encode()
    (output/f"{path.stem}-descriptor.txt").write_bytes(descriptor)
    form_cpu=time.process_time()-start
    pricing=all_prices(base,weighted,CAP)
    orthogonal=np.abs(np.linalg.qr(np.array(B.tolist(),dtype=float).T,mode="r").diagonal())**2
    ordinary=sum(np.exp(k*.5*log(pi*CAP)-lgamma(1+k/2)-.5*np.log(orthogonal[-k:]).sum()) for k in range(1,N+1))/2
    return dict(name=path.stem,frame_sha256=digest(path.read_bytes()),verified_rows=N,
                reduced_det=str(int(B.det())),first_physical_row_q=int(g[0,0]),
                candidate_squared_cap=CAP,lower_minorant_charpoly_sha256=control,
                averaged_minorant_charpoly_sha256=other,scale=S,orbit_order=ORDER,weight_shrink=shrink,
                max_stored_weight=max(max(base),max(weighted)),maximum_bound=max(bounds),
                maximum_offset=offset,max_scalar_radius=radii,residual_budget=budget,
                descriptor_sha256=digest(descriptor),candidate_node_guard=2000000000,
                continuum_plain_physical=ordinary,pricing=pricing,form_cpu=form_cpu,
                arithmetic_cpu=time.process_time()-start,arithmetic_wall=time.monotonic()-wall,
                native_searches_started=0)


def main():
    ctx.prec=96
    root=Path(sys.argv[1])
    output=root/(sys.argv[2] if len(sys.argv)>2 else "output")
    output.mkdir(exist_ok=False)
    p,r=official(root/"70-71-66.hnf.gz")
    prior=json.loads((root/"producer.json").read_bytes())
    observed=prior["halls"]["svp"]["qualifier"]
    assert observed["q"]==CAP and sum(x*x for x in observed["word"])==CAP
    assert sum(x*pow(r,i,p) for i,x in enumerate(observed["word"]))%p==0
    assert prior["halls"]["svp"]["stages"][3]["terminal_basis_sha256"]==BASES["B64-terminal"]
    for case in BASES:
        report=run_case(root/f"{case}.basis",p,r,output)
        (output/f"{case}-price.json").write_text(json.dumps(report,indent=2)+"\n")
        print(case,report["continuum_plain_physical"],report["pricing"]["continuum_two"],
              report["pricing"]["rigorous_node_upper_log2"],report["arithmetic_cpu"],flush=True)
    previous=list(map(int,(root/"rank58-calibration-input.txt").read_text().splitlines()[0].split()))
    S,cap,_=previous
    assert S==32768
    raw=(root/"rank58-calibration-input.txt").read_text().splitlines()
    base,weight=[list(map(int,row.split())) for row in raw[1:3]]
    report=all_prices(base,weight,cap)
    report.update(historical_observed_nodes=272472052,cap=cap)
    (output/"rank58-calibration-price.json").write_text(json.dumps(report,indent=2)+"\n")
    print("rank58-calibration",report["continuum_two"],report["rigorous_node_upper_log2"],flush=True)


if __name__=="__main__":
    sys.set_int_max_str_digits(0)
    main()
