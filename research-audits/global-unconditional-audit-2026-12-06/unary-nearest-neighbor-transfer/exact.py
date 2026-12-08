"""Standalone exact matrix helpers; adapted from credited arithmetic notes.

No historical experiment is imported. Native HNF cost is timed, not invented
as Python operation counts. Fractional image lattices are never saturated.
"""
from fractions import Fraction as F
from math import gcd, lcm, isqrt
from flint import fmpq, fmpq_mat, fmpz_mat
import hashlib, json, time

def frac(x):
    if isinstance(x,(F,int,str)):return F(x)
    return F(int(x.numerator),int(x.denominator))
def mat(a):return fmpq_mat([[fmpq(frac(x).numerator,frac(x).denominator) for x in row] for row in a])
def rows(a):return [[frac(x) for x in row] for row in a.tolist()]
def eye(n):return mat([[int(i==j) for j in range(n)] for i in range(n)])
def col(a,j):return tuple(frac(a[i,j]) for i in range(a.nrows()))
def integral(a):return all(frac(x).denominator==1 for row in a.tolist() for x in row)
def ints(a):
    assert integral(a)
    return fmpz_mat([[int(x) for x in row] for row in a.tolist()])
def hstack(a,b):return mat([x+y for x,y in zip(rows(a),rows(b))])
def vstack(a,b):return mat(rows(a)+rows(b))
def columns(cs):return mat(list(map(list,zip(*cs))))
def mpow(a,k):
    b=eye(a.nrows())
    while k:
        if k&1:b=b*a
        a=a*a;k//=2
    return b
def gs(g):
    a=rows(g) if hasattr(g,'nrows') else [[F(x) for x in r] for r in g]
    n=len(a);mu=[[F(0)]*n for _ in range(n)];p=[]
    for i in range(n):
        for j in range(i):mu[i][j]=(a[i][j]-sum(mu[i][k]*mu[j][k]*p[k] for k in range(j)))/p[j]
        x=a[i][i]-sum(mu[i][k]**2*p[k] for k in range(i));assert x>0;p.append(x)
    return mu,p
def energy(g,v):return sum(frac(g[i,j])*v[i]*v[j] for i in range(len(v)) for j in range(len(v)))
def grid(g):
    assert integral(g)
    return gcd(*(int(g[i,j])*(1 if i==j else 2) for i in range(g.nrows()) for j in range(i,g.ncols())))
def ceil_root(a,n):
    assert a>=0 and n>0
    lo=0;hi=1<<((a.bit_length()+n-1)//n)
    while lo<hi:
        mid=(lo+hi)//2
        if mid**n>=a:hi=mid
        else:lo=mid+1
    return lo
def lower(g):
    det=frac(g.det());assert det.denominator==1 and det>0
    c=grid(g);r=ceil_root(det.numerator,g.nrows())
    return dict(determinant=int(det),energy_grid=c,lower=((r+c-1)//c)*c)
def qsqrt(x):
    x=F(x)
    if x<0:return None
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    return F(a,b) if a*a==x.numerator and b*b==x.denominator else None
def encode(x):
    if isinstance(x,F):return str(x)
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [encode(v) for v in x]
    return x
def bits(x):
    if isinstance(x,(F,int)):return max(abs(F(x).numerator).bit_length(),F(x).denominator.bit_length())
    if isinstance(x,str):
        try:return bits(F(x))
        except (ValueError,ZeroDivisionError):return 0
    if isinstance(x,dict):return max([0]+[bits(v) for v in x.values()])
    if isinstance(x,(list,tuple)):return max([0]+[bits(v) for v in x])
    return 0
def digest(x):return hashlib.sha256(json.dumps(encode(x),separators=(',',':')).encode()).hexdigest()

def lattice(cs,batch=128):
    """Full ordinary image; permit intermediate rank deficiency."""
    started=time.monotonic();cs=list(cs);assert cs
    dimension=len(cs[0]);den=lcm(*(F(x).denominator for c in cs for x in c))
    basis=[];records=[];peak=0
    for offset in range(0,len(cs),batch):
        block=[[int(F(x)*den) for x in c] for c in cs[offset:offset+batch]]
        peak=max(peak,len(basis)+len(block))
        h=fmpz_mat(basis+block).hnf()
        basis=[[int(x) for x in r] for r in h.tolist() if any(r)]
        records.append(dict(offset=offset,count=len(block),rank=len(basis),basis_sha256=digest(basis)))
    assert len(basis)==dimension
    w=columns(basis);out=w/fmpq(den)
    return dict(denominator=den,integer_basis=rows(w),basis=rows(out),
                generator_count=len(cs),generator_sha256=digest(cs),batches=records,
                seconds=time.monotonic()-started,max_retained_columns=peak)

def saturation(m):
    """All rational parameters y with M y integral, without adding I."""
    data=lattice(rows(m));w=mat(data['integer_basis']);p=data['denominator']*w.transpose().inv()
    b=m*p;assert integral(b)
    return dict(row_lattice=data,parameter_basis=rows(p),basis=rows(b))
