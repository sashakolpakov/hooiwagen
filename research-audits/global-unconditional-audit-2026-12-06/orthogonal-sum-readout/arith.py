"""Exact rational matrix and primitive-completion operations only."""
from fractions import Fraction as F
from math import gcd,lcm
from flint import fmpq,fmpq_mat,fmpz_mat

def mat(a):return fmpq_mat([[fmpq(F(str(x)).numerator,F(str(x)).denominator) for x in row] for row in a])
def rows(a):return [[str(x) for x in row] for row in a.tolist()]
def ints(a):
    assert all(x.denominator==1 for row in a.tolist() for x in row)
    return fmpz_mat([[int(x) for x in row] for row in a.tolist()])
def eye(n):return mat([[int(i==j) for j in range(n)] for i in range(n)])
def col(a,j):return mat([[a[i,j]] for i in range(a.nrows())])
def vector(a):return [int(x) for row in ints(a).tolist() for x in row]
def hstack(a,b):return mat([ra+rb for ra,rb in zip(a.tolist(),b.tolist())])
def power(a,k):
    out=eye(a.nrows())
    while k:
        if k&1:out=out*a
        a=a*a;k//=2
    return out
def positive(g):
    a=[[F(str(x)) for x in row] for row in g.tolist()]
    for k in range(len(a)):
        assert a[k][k]>0
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):a[j][i]=a[i][j]=a[i][j]-a[i][k]*a[k][j]/a[k][k]
def orbit(j,w,n):
    columns=[]
    for _ in range(n):columns.append(vector(w));w=j*w
    return mat(list(map(list,zip(*columns))))
def image_basis(p):
    rr=[row for row in ints(p).transpose().hnf().tolist() if any(row)]
    return mat(list(map(list,zip(*rr))))
def bezout(a,b):
    old_r,r=a,b;old_s,s=1,0;old_t,t=0,1;steps=0
    while r:
        q=old_r//r;old_r,r=r,old_r-q*r;old_s,s=s,old_s-q*s;old_t,t=t,old_t-q*t;steps+=1
    if old_r<0:old_r,old_s,old_t=-old_r,-old_s,-old_t
    assert old_s*a+old_t*b==old_r
    return old_r,old_s,old_t,steps
def primitive_completion(z):
    n=len(z);assert gcd(*z)==1;q=[[int(i==j) for j in range(n)] for i in range(n)];r=z[:];steps=0
    for i in range(1,n):
        if not r[i]:continue
        x,y=r[0],r[i];g,s,t,count=bezout(x,y);steps+=count;u,v=q[0][:],q[i][:]
        q[0]=[s*a+t*b for a,b in zip(u,v)];q[i]=[-(y//g)*a+(x//g)*b for a,b in zip(u,v)];r[0],r[i]=g,0
    if r[0]==-1:q[0]=[-x for x in q[0]];r[0]=1
    assert r==[1]+[0]*(n-1);q=mat(q);s=q.inv();ints(s)
    assert abs(q.det())==1 and vector(col(s,0))==z
    return q,s,steps
def grid(g):return gcd(*(int(g[i,i]) for i in range(g.nrows())),*(2*int(g[i,j]) for i in range(g.nrows()) for j in range(i)))
def lower_bound(g):
    n=g.nrows();det=g.det();assert det.denominator==1 and det>0;c=grid(g);hi=1
    while (c*hi)**n<int(det):hi*=2
    lo=0
    while hi-lo>1:
        mid=(hi+lo)//2
        if (c*mid)**n>=int(det):hi=mid
        else:lo=mid
    return dict(determinant=str(det),energy_content=c,lower_bound=c*hi)
def validated(data):
    original=data['input'];n=int(original['n']);g=mat(original['G']);j=mat(original['J']);u=mat(data['U']);d=2*n
    assert n>=2 and n&(n-1)==0 and g.nrows()==g.ncols()==j.nrows()==j.ncols()==u.nrows()==u.ncols()==d
    assert g==g.transpose();positive(g);ints(j);ints(u);assert abs(u.det())==1
    assert power(j,n)==-eye(d) and j.transpose()*g*j==g
    den=lcm(*(int(x.denominator) for row in g.tolist() for x in row));g=den*g;ints(g)
    return n,g,j,u,den
