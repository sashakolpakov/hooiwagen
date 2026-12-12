"""Small scalar-power and high-modulus periodic resolvent checks."""
from itertools import product
from math import isqrt, prod
import json
from flint import nmod_poly

def primes_for(p,lower,bound):
    # Small-instance replay. The proof supplies the bit-costed construction.
    out=[]
    r=max(3,lower+1)
    while prod(out)<=bound:
        if (r!=p and all(r%j for j in range(2,isqrt(r)+1))
                and pow(r,(p-1)//2,p)==p-1):
            out.append(r)
        r+=1
    return out

def clock_index(n,p,w,r):
    stride=(p-1)//(2*n)
    return next(stride*j for j in range(1,2*n,2) if pow(r,stride*j,p)==w)

def interpolate(values,r):
    poly=nmod_poly([],r)
    x=nmod_poly([0,1],r)
    basis=nmod_poly([1],r)
    diff=values
    for j in range(len(values)):
        poly+=basis*diff[0]
        diff=[(b-a)%r for a,b in zip(diff,diff[1:])]
        if diff:
            basis=basis*(x-j)*pow(j+1,-1,r)
    return poly

def exact_replay(n,p,w,d):
    b=n*d*d
    bound=(2*d+1)**n
    primes=primes_for(p,b,bound)
    target=[[0]*p for _ in range(b+1)]
    roots=[pow(w,i,p) for i in range(n)]
    for f in product(range(-d,d+1),repeat=n):
        target[sum(a*a for a in f)][sum(a*g for a,g in zip(f,roots))%p]+=1
    aggregate=[[0]*p for _ in target]
    modulus=1
    for r in primes:
        x=nmod_poly([0,1],r)
        h=x**p-1
        step=clock_index(n,p,w,r)
        # Only small replays materialize the binary expansion of this exponent.
        m=sum(r**(i*step) for i in range(n))
        rows=[]
        for z in range(b+1):
            digit=nmod_poly([],r)
            for a in range(-d,d+1):
                digit+=pow(z,a*a,r)*x**(a%p)
            val=digit.pow_mod(m,h)
            rows.append([int(val[s]) for s in range(p)])
        for s in range(p):
            co=interpolate([v[s] for v in rows],r)
            for e in range(b+1):
                old=aggregate[e][s]
                aggregate[e][s]=old+modulus*((int(co[e])-old)*pow(modulus,-1,r)%r)
        modulus*=r
    assert target==aggregate
    return dict(n=n,p=p,w=w,d=d,auxiliary=primes,checks=(b+1)*p,
                nonempty_zero_shells=[(j,a[0]) for j,a in enumerate(target) if j and a[0]])

def green_setup(p,r,coeff,t):
    d=(len(coeff)-1)//2
    x=nmod_poly([0,1],r)
    g=x**d-t*nmod_poly(coeff,r)
    if d==0 or not int(g[0]) or g.degree()!=2*d:
        raise ValueError("Requires nonzero extreme coefficients and time.")
    h=x.pow_mod(p,g)-1
    common,a,_=h.xgcd(g)
    if common.degree()!=0:
        raise ValueError("Resolvent pole.")
    a=(a*x**d)%g
    numerator=x**d+a
    deg=g.degree()
    initial=[]
    for i in range(deg):
        rhs=int(numerator[i])-sum(int(g[j])*initial[i-j] for j in range(1,i+1))
        initial.append(rhs*pow(int(g[0]),-1,r)%r)
    rev=g.reverse(deg)
    def query(s):
        power=x.pow_mod(s%p,rev)
        return sum(int(power[i])*initial[i] for i in range(deg))%r
    return query

def green_replay(n,p,w,d,z,r,samples):
    coeff=[pow(z,a*a,r) for a in range(-d,d+1)]
    for t in range(1,r):
        try:
            q=green_setup(p,r,coeff,t)
            break
        except ValueError:
            continue
    else:
        raise ValueError("No non-pole evaluation found.")
    for s in samples:
        lhs=q(s)-t*sum(c*q(s-a) for a,c in zip(range(-d,d+1),coeff))
        assert lhs%r==int(s%p==0)
    if p<100:
        x=nmod_poly([0,1],r)
        h=x**p-1
        divisor=1-t*sum(c*x**(a%p) for a,c in zip(range(-d,d+1),coeff))
        common,inv,_=divisor.xgcd(h)
        assert common==1 and [int(inv[s]) for s in range(p)]==[q(s) for s in range(p)]
    return dict(n=n,p=p,w=w,r=r,d=d,z=z,t=t,values=[(s,q(s)) for s in samples])

if __name__=="__main__":
    tests=[exact_replay(4,17,2,2),exact_replay(8,17,3,1),exact_replay(4,41,3,2)]
    checks=[green_replay(4,17,2,2,2,23,list(range(17))),
            green_replay(128,4294968833,3579871529,2,2,1033,
                         [0,1,2,5,32769,65535,123456789,2147484416,4294968832])]
    print(json.dumps(dict(repunit=tests,green=checks),indent=2))
