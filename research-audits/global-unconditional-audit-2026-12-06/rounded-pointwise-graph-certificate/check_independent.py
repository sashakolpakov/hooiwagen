"""UNEXECUTED draft helper, superseded before execution.

The completed independent record is ../energy_rounded_graph_verification.json,
produced by ../verify_energy_rounded_graph.py. This draft has no main entrypoint
and was only AST-parsed. It imports no producer or archived solver.
"""
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import copy
import hashlib
import json
import sys
import time

if hasattr(sys,'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
ZERO=(F(0),)*4
ONE=(F(1),F(0),F(0),F(0))


def matrix(a):
    return [[F(x) for x in row] for row in a]


def transpose(a):
    return list(map(list,zip(*a)))


def mm(a,b):
    assert len(a[0])==len(b)
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def mv(a,x):
    return [sum(v*w for v,w in zip(row,x)) for row in a]


def identity(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]


def determinant(a):
    a=[row[:] for row in a];answer=F(1)
    for j in range(len(a)):
        k=next((k for k in range(j,len(a)) if a[k][j]),None)
        if k is None:return F(0)
        if k!=j:a[k],a[j]=a[j],a[k];answer=-answer
        pivot=a[j][j];answer*=pivot
        for k in range(j+1,len(a)):
            multiplier=a[k][j]/pivot
            a[k]=[x-multiplier*y for x,y in zip(a[k],a[j])]
    return answer


def inverse(a):
    n=len(a);b=[row[:]+unit for row,unit in zip(a,identity(n))]
    for j in range(n):
        k=next(k for k in range(j,n) if b[k][j])
        b[j],b[k]=b[k],b[j]
        pivot=b[j][j];b[j]=[x/pivot for x in b[j]]
        for k in range(n):
            if k!=j:
                multiplier=b[k][j]
                b[k]=[x-multiplier*y for x,y in zip(b[k],b[j])]
    assert [row[:n] for row in b]==identity(n)
    return [row[n:] for row in b]


def integral(a):
    return all(x.denominator==1 for row in a for x in row)


def positive(a):
    a=[row[:] for row in a]
    assert a==transpose(a)
    for j in range(len(a)):
        assert a[j][j]>0
        for i in range(j+1,len(a)):
            for k in range(j+1,len(a)):
                a[i][k]-=a[i][j]*a[j][k]/a[j][j]


def ea(a,b):return tuple(x+y for x,y in zip(a,b))
def es(a,c):return tuple(c*x for x in a)


def em(a,b):
    result=[F(0)]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            result[(i+j)%4]+=x*y*(1 if i+j<4 else -1)
    return tuple(result)


def ec(a):return a[0],-a[3],-a[2],-a[1]
def sigma(a):return tuple((-1)**i*x for i,x in enumerate(a))


def zeta(k):
    k%=8;result=[F(0)]*4;result[k%4]=F(1 if k<4 else -1);return tuple(result)


def relative(a):
    value=em(a,sigma(a));assert value[1]==value[3]==0
    return value[0],value[2]


def multiplication(a):return transpose([list(em(a,zeta(k))) for k in range(4)])


def content(g):
    assert integral(g)
    return gcd(*[int(g[i][j]*(1 if i==j else 2)) for i in range(len(g)) for j in range(i,len(g))])


def energy(g,x):return sum(a*b for a,b in zip(x,mv(g,x)))


def derived_certificate(data):
    g=matrix(data['original_input']['gram']);j=matrix(data['original_input']['action'])
    u=matrix(data['transport']);c=matrix(data['chart']);co=mm(u,c)
    assert len(g)==len(g[0])==8 and integral(g) and integral(u) and integral(c)
    assert abs(determinant(u))==abs(determinant(c))==1
    assert integral(inverse(co)) and positive(g) is None
    gchart=mm(mm(transpose(co),g),co)
    h=[[tuple(gchart[4*a][4*b+k] for k in range(4)) for b in range(2)] for a in range(2)]
    for a in range(8):
        for b in range(8):
            assert em(em(zeta(a%4),h[a//4][b//4]),zeta(-b%4))[0]==gchart[a][b]
    shift=multiplication(zeta(1));j0=[[F(0)]*8 for _ in range(8)]
    for block in range(2):
        for a in range(4):
            for b in range(4):j0[4*block+a][4*block+b]=shift[a][b]
    assert mm(j,co)==mm(co,j0)
    r=ea(zeta(1),es(zeta(3),-1));w=ea(ea(ONE,zeta(1)),ea(zeta(2),zeta(3)))
    alpha=ea(es(ONE,4),es(r,-2));beta=es(ONE,2)
    assert em(w,ea(ONE,es(zeta(1),-1)))==es(ONE,2)
    assert relative(w)==(F(2),F(2)) and relative(alpha)==(F(8),F(0))
    assert alpha[2]==0 and alpha[3]==-alpha[1] and alpha[0]>0 and alpha[0]**2>2*alpha[1]**2
    ww=em(w,ec(w));assert ww==ea(es(ONE,4),es(r,2))
    expected=[[ea(alpha,beta),es(em(beta,ec(w)),-1)],
              [es(em(beta,w),-1),em(beta,ww)]]
    assert h==expected,'metric does not have the claimed orthogonal decomposition'
    # Formal coefficients of (alpha A+beta B)^2-4alpha beta AB
    # equal those of (alpha A-beta B)^2.
    assert ea(es(em(alpha,beta),2),es(em(alpha,beta),-4))==es(em(alpha,beta),-2)
    denominator=relative(es(em(alpha,beta),4));assert denominator==(F(512),F(0))
    kappa=1/denominator[0]
    grid=content(g);assert grid==2
    cap=data['original_input']['cap'];assert cap==5
    rounded=grid*(cap//grid);assert rounded==4 and kappa*rounded**4==F(1,2)
    # Both complements [B,C_other] are integral unimodular. Their lower
    # coordinate identity blocks directly prove complete intersections.
    empty=[[F(0)]*4 for _ in range(4)]
    chart_bases=[empty+identity(4),multiplication(w)+identity(4)]
    children=[]
    for index,b0 in enumerate(chart_bases):
        basis=mm(co,b0);other=mm(co,identity(4)+empty)
        complement=[a+b for a,b in zip(basis,other)]
        assert integral(basis) and abs(determinant(complement))==1
        child=mm(mm(transpose(basis),g),basis)
        expected_child=multiplication(ea(es(ONE,8),es(r,4))) if index==0 else [[8*x for x in row] for row in identity(4)]
        assert child==expected_child and content(child)==8 and positive(child) is None
        assert mm(j,basis)==mm(basis,shift)
        child_witness=[row[0] for row in basis]
        assert energy(g,child_witness)==8
        children.append(dict(basis=basis,gram=child,action=shift,complement=complement,
                             determinant=determinant(child),content=8,minimum=8,witness=child_witness))
    assert [x['determinant'] for x in children]==[1024,4096]
    norms=[energy(g,[row[k] for row in u]) for k in range(8)]
    choice=min(range(8),key=lambda k:norms[k]);witness=[row[choice] for row in u]
    assert choice==0 and norms[choice]==6 and witness==list(map(F,[-1,1,1,0,1,0,0,0]))
    return dict(gram=g,action=j,original_chart=co,hermitian=h,w=w,alpha=alpha,beta=beta,
                kappa=kappa,energy_content=grid,rounded_cap=rounded,children=children,
                minimum=6,witness=witness,witness_index=choice,basis_energies=norms)

