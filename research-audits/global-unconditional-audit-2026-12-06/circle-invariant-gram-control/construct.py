"""Exact fixed algebra control: bivariate kernel expansion, no vector search."""
from fractions import Fraction as F
from math import comb, gcd
from functools import reduce
from pathlib import Path
import json
import sys
import sympy as S

if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
G0=S.diag(1,1,4,4)
T0=S.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
D0=S.diag(0,0,1,1)
V=S.Matrix([[1,1,1,1],[1,2,3,3],[1,2,2,2],[1,2,3,4]])

def plus(*polys):
    out={}
    for p in polys:
        for e,c in p.items():out[e]=out.get(e,0)+c
    return {e:c for e,c in out.items() if c}
def times(p,q):
    out={}
    for a,c in p.items():
        for b,d in q.items():
            e=tuple(x+y for x,y in zip(a,b));out[e]=out.get(e,0)+c*d
    return {e:c for e,c in out.items() if c}
def power(p,k,variables):
    out={(0,)*variables:1}
    for _ in range(k):out=times(out,p)
    return out
def bilinear(m):
    out={}
    for i in range(4):
        for j in range(4):
            e=[0]*8;e[i]=1;e[4+j]=1
            if m[i,j]:out[tuple(e)]=int(m[i,j])
    return out
def quadratic(m):
    out={}
    for i in range(4):
        for j in range(4):
            e=[0]*4;e[i]+=1;e[j]+=1;out[tuple(e)]=out.get(tuple(e),0)+m[i,j]
    return {e:int(c) for e,c in out.items() if c}
def monomials(k,n=4):
    if n==1:return [(k,)]
    return [(i,)+e for i in range(k+1) for e in monomials(k-i,n-1)]
def kernel_matrix(p,mons):return S.Matrix([[p.get(a+b,0) for b in mons] for a in mons])
def derivative_action(p,t):
    out={}
    for e,c in p.items():
        for i in range(4):
            if not e[i]:continue
            for j in range(4):
                if not t[i,j]:continue
                f=list(e);f[i]-=1;f[j]+=1;f=tuple(f);out[f]=out.get(f,0)+c*e[i]*int(t[i,j])
    return {e:c for e,c in out.items() if c}
def rational(x):return F(int(S.numer(x)),int(S.denom(x)))
def encode_matrix(m):return [[str(m[i,j]) for j in range(m.cols)] for i in range(m.rows)]
def psd_pivots(m):
    a=[[rational(m[i,j]) for j in range(m.cols)] for i in range(m.rows)];piv=[]
    for k in range(len(a)):
        d=a[k][k];assert d>=0;piv.append(d)
        if not d:
            assert all(a[k][j]==0 for j in range(k,len(a)));continue
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):a[i][j]-=a[i][k]*a[k][j]/d
    return piv
def solve(m,w):
    u,params=m.gauss_jordan_solve(w)
    u=u.subs({symbol:0 for symbol in params})
    assert m*u==w and all(x.is_Rational for x in u)
    norm=(w.T*u)[0];piv=psd_pivots(m)
    return dict(matrix=encode_matrix(m),dual_solution=[str(x) for x in u],dual_norm=str(norm),rank=sum(bool(x) for x in piv),psd_pivots=[str(x) for x in piv])
def diagonal(m,mons):
    out={}
    for i,a in enumerate(mons):
        for j,b in enumerate(mons):
            e=tuple(x+y for x,y in zip(a,b));out[e]=out.get(e,0)+m[i,j]
    return {e:int(c) for e,c in out.items() if c}

def construct():
    assert V.det()==-1
    cases=[]
    for name,v in (("standard",S.eye(4)),("unimodular_transport",V)):
        g=v.T*G0*v;t=v.inv()*T0*v;d=v.inv()*D0*v
        assert t*t==-S.eye(4) and t.T*g*t==g
        assert d*d==d and d*t==t*d and d.T*g==g*d
        assert all(x.is_Integer for m in (g,t,d,v.inv()) for x in m)
        q=quadratic(g);qd=quadratic(g*d);content=reduce(gcd,(abs(c) for c in qd.values()))
        assert content==4;p={e:c//4 for e,c in qd.items()};assert not derivative_action(p,t)
        witness=v.inv()*S.Matrix([0,0,1,0]);assert (witness.T*g*d*witness)[0]==4
        forms=[]
        u=bilinear(g);vv=bilinear(g*t)
        for k in (2,4):
            mons=monomials(k);wpoly=power(p,k//2,4);w=S.Matrix([wpoly.get(e,0) for e in mons])
            assert not derivative_action(wpoly,t)
            canonical=kernel_matrix(power(u,k,8),mons)
            corrected=kernel_matrix(power(plus(times(u,u),times(vv,vv)),k//2,8),mons)
            assert canonical==canonical.T and corrected==corrected.T
            assert diagonal(canonical,mons)==power(q,k,4)==diagonal(corrected,mons)
            c=solve(canonical,w);r=solve(corrected,w)
            ck=S.Rational(comb(k,k//2),2**k)
            assert S.Rational(r['dual_norm'])==ck*S.Rational(c['dual_norm'])
            for record in (c,r):
                cap=S.Rational(record['dual_norm'])*3**k;record.update(cap_product=str(cap),excludes_nonzero_integer_column=bool(cap<1))
            forms.append(dict(degree=k,monomials=mons,column=[str(x) for x in w],canonical=c,corrected=r,correction_factor=str(ck)))
        cases.append(dict(id=name,V=encode_matrix(v),G=encode_matrix(g),T=encode_matrix(t),D=encode_matrix(d),divisor=content,divisor_attainment_witness=[int(x) for x in witness],normalized_quadratic=[dict(exponent=e,coefficient=c) for e,c in sorted(p.items())],forms=forms))
    return dict(protocol="circle-invariant-gram-control-v1",cap=3,cases=cases,naive_degree_four_norm="1/64",naive_degree_four_cap_product="81/64",naive_degree_four_exclusion=False)

if __name__=="__main__":
    with (HERE/"results.json").open("x") as f:json.dump(construct(),f,indent=2);f.write("\n")
