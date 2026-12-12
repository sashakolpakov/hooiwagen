"""Exact dyadic fields, Gaussian arithmetic, and rational matrix helpers."""
from fractions import Fraction as F
from math import gcd,lcm
import time
from flint import fmpq,fmpq_mat,fmpz,fmpz_mat

class Budget(Exception):pass
class Work:
    def __init__(self,limit=10**12,gaussian_limit=100000):
        self.limit=limit;self.gaussian_limit=gaussian_limit;self.total=0;self.counts={};self.max_bits=0
    def charge(self,name,count=1):
        self.counts[name]=self.counts.get(name,0)+count;self.total+=count
        if self.total>self.limit or self.counts.get('gaussian_euclidean_divisions',0)>self.gaussian_limit:raise Budget(name)
    def see(self,values):
        if isinstance(values,(list,tuple)):
            for x in values:self.see(x)
        else:
            x=F(values);self.max_bits=max(self.max_bits,abs(x.numerator).bit_length(),x.denominator.bit_length())
    def data(self):return dict(total_charged=self.total,counts=self.counts,max_observed_rational_bits=self.max_bits)

def frac(x):
    if isinstance(x,(F,int,str)):return F(x)
    if isinstance(x,fmpz):return F(int(x))
    return F(int(x.numerator),int(x.denominator))
def matrix(rows):return fmpq_mat([[fmpq(frac(x).numerator,frac(x).denominator) for x in row] for row in rows])
def eye(n):return matrix([[int(i==j) for j in range(n)] for i in range(n)])
def mrows(a):return [[str(x) for x in row] for row in a.tolist()]
def frows(a):return [[frac(x) for x in row] for row in a.tolist()]
def integer(a):
    assert all(x.denominator==1 for row in a.tolist() for x in row)
    return fmpz_mat([[int(x) for x in row] for row in a.tolist()])
def blockdiag(a,b):
    return matrix([list(row)+[0]*b.ncols() for row in a.tolist()]+[[0]*a.ncols()+list(row) for row in b.tolist()])
def hstack(a,b):return matrix([list(x)+list(y) for x,y in zip(a.tolist(),b.tolist())])
def vstack(a,b):return matrix(a.tolist()+b.tolist())
def column(a,j):return [frac(a[i,j]) for i in range(a.nrows())]
def power(a,k):
    out=eye(a.nrows())
    while k:
        if k&1:out=out*a
        a=a*a;k//=2
    return out
def column_hnf(a):
    h=a.transpose().hnf();rows=[row for row in h.tolist() if any(row)]
    assert len(rows)==a.nrows()
    return fmpz_mat(rows).transpose()
def energy(g,v):return sum(frac(g[i,j])*v[i]*v[j] for i in range(len(v)) for j in range(len(v)))
def content(g):return gcd(*(int(g[i,j])*(1 if i==j else 2) for i in range(g.nrows()) for j in range(i,g.ncols())))
def gs(g):
    a=frows(g);n=len(a);mu=[[F(0)]*n for _ in range(n)];p=[]
    for i in range(n):
        for j in range(i):mu[i][j]=(a[i][j]-sum(mu[i][k]*mu[j][k]*p[k] for k in range(j) if mu[i][k] and mu[j][k]))/p[j]
        d=a[i][i]-sum(mu[i][k]**2*p[k] for k in range(i) if mu[i][k])
        if d<=0:raise ValueError('Gram is not positive definite')
        p.append(d)
    return mu,p
def cdata(a):return [str(x) for x in a]
CZ=(F(0),F(0));CO=(F(1),F(0));CI=(F(0),F(1))
def ca(a,b):return a[0]+b[0],a[1]+b[1]
def cn(a):return -a[0],-a[1]
def cc(a):return a[0],-a[1]
def cm(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def cscale(a,t):return a[0]*t,a[1]*t
def cabs2(a):return a[0]*a[0]+a[1]*a[1]
def cd(a,b):return cscale(cm(a,cc(b)),F(1)/cabs2(b))
def cpow(a,k):
    out=CO
    while k:
        if k&1:out=cm(out,a)
        a=cm(a,a);k//=2
    return out
def cdet(a,work):
    a=[[tuple(x) for x in row] for row in a];n=len(a);det=CO
    work.charge('gaussian_determinants')
    for j in range(n):
        pivot=next((i for i in range(j,n) if a[i][j]!=CZ),None)
        if pivot is None:return CZ
        if pivot!=j:a[j],a[pivot]=a[pivot],a[j];det=cn(det)
        q=a[j][j];det=cm(det,q)
        for i in range(j+1,n):
            if a[i][j]==CZ:continue
            factor=cd(a[i][j],q)
            for k in range(j+1,n):a[i][k]=ca(a[i][k],cn(cm(factor,a[j][k])));work.charge('gaussian_schur_updates')
        work.see(det)
    return det

class Field:
    def __init__(self,n,work):
        self.n=n;self.m=n//2;self.work=work;self.zero=(F(0),)*n;self.one=(F(1),)+(F(0),)*(n-1)
        self.zeta=tuple(F(i==1) for i in range(n));self.i=tuple(F(i==self.m) for i in range(n))
    def add(self,a,b):return tuple(x+y for x,y in zip(a,b))
    def neg(self,a):return tuple(-x for x in a)
    def scale(self,a,s):return tuple(x*s for x in a)
    def mul(self,a,b):
        self.work.charge('field_multiplications');out=[F(0)]*self.n
        aa=[(i,x) for i,x in enumerate(a) if x];bb=[(j,y) for j,y in enumerate(b) if y]
        self.work.charge('field_coefficient_products',len(aa)*len(bb))
        for i,x in aa:
            for j,y in bb:out[(i+j)%self.n]+=x*y*(1 if i+j<self.n else -1)
        self.work.see(out);return tuple(out)
    def conj(self,a):return (a[0],)+tuple(-a[self.n-j] for j in range(1,self.n))
    def matrix(self,a):
        return matrix([[a[(i-j)%self.n]*(1 if i>=j else -1) for j in range(self.n)] for i in range(self.n)])
    def inv(self,a):
        self.work.charge('field_inversions');return tuple(column(self.matrix(a).inv(),0))
    def div(self,a,b):return self.mul(a,self.inv(b))
    def norm_rel(self,a):
        self.work.charge('relative_field_norms')
        if all(not a[j] for j in range(self.n) if j not in (0,self.m)):return cpow((a[0],a[self.m]),self.m)
        columns=[self.mul(a,tuple(F(i==j) for i in range(self.n))) for j in range(self.m)]
        return cdet([[(columns[j][i],columns[j][i+self.m]) for j in range(self.m)] for i in range(self.m)],self.work)
    def norm_real(self,a):
        assert self.conj(a)==a
        value=self.norm_rel(a);assert value[1]==0 and value[0]>0
        return value[0]
