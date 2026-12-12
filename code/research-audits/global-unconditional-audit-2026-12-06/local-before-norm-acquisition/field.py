"""Exact quartic cyclotomic arithmetic; no fixture-specific constants."""
from fractions import Fraction as F
from itertools import permutations
from math import gcd, lcm, isqrt
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

Z=(F(0),)*4
O=(F(1),F(0),F(0),F(0))
E=tuple(tuple(F(i==j) for i in range(4)) for j in range(4))
def elem(x):
    if isinstance(x,(tuple,list)):return tuple(F(v) for v in x)
    return (F(x),F(0),F(0),F(0))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def sub(a,b):return add(a,neg(b))
def scale(a,c):return tuple(x*c for x in a)
def mul(a,b):
    c=[F(0)]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            k=i+j;c[k%4]+=x*y*(1 if k<4 else -1)
    return tuple(c)
def conj(a):return (a[0],-a[3],-a[2],-a[1])
def sigma(a):return tuple(v*(-1 if j%2 else 1) for j,v in enumerate(a))
def matrix(a):return sp.Matrix.hstack(*(sp.Matrix(mul(a,b)) for b in E))
def inv(a):return tuple(F(x) for x in matrix(a).inv()[:,0])
def div(a,b):return mul(a,inv(b))
def norm_relative(a):
    x=mul(a,sigma(a));assert x[1]==x[3]==0
    return (x[0],x[2])
def norm_real(a):
    assert conj(a)==a
    x=mul(a,sigma(a));assert x[1:]==Z[1:]
    return x[0]
def power(a,k):
    x=O
    while k:
        if k&1:x=mul(x,a)
        a=mul(a,a);k//=2
    return x
def sumfield(xs):
    x=Z
    for a in xs:x=add(x,a)
    return x
def sm(a):return sp.Matrix([[sp.Rational(F(x).numerator,F(x).denominator) for x in row] for row in a])
def fr(a):return [[F(a[i,j]) for j in range(a.cols)] for i in range(a.rows)]
def integral(a):return all(F(x).denominator==1 for x in a)
def positive(a):
    a=fr(a) if isinstance(a,sp.MatrixBase) else [[F(x) for x in row] for row in a]
    n=len(a);l=[[F(i==j) for j in range(n)] for i in range(n)];d=[]
    for i in range(n):
        for j in range(i):l[i][j]=(a[i][j]-sum(l[i][k]*l[j][k]*d[k] for k in range(j)))/d[j]
        p=a[i][i]-sum(l[i][k]**2*d[k] for k in range(i));assert p>0;d.append(p)
    return d
def lattice(generators):
    """Exact Z-image, not saturation, of rational column generators."""
    a=sp.Matrix.hstack(*(sp.Matrix(v) for v in generators))
    d=lcm(*(F(x).denominator for x in a))
    ai=a*d;assert integral(ai)
    ai=ai.applyfunc(int);h=hermite_normal_form(ai)
    return dict(generators=fr(a),denominator=d,integer_basis=fr(h),basis=fr(h/d))
def ideal(generators):
    assert any(a!=Z for a in generators)
    out=lattice([mul(a,b) for a in generators for b in E])
    h=sm(out['integer_basis']);assert h.shape==(4,4)
    out['field_generators']=generators
    out['norm']=F(int(abs(h.det())),out['denominator']**4)
    return out

def inverse2(h):
    d=sub(mul(h[0][0],h[1][1]),mul(h[0][1],h[1][0]));di=inv(d)
    return [[mul(di,h[1][1]),neg(mul(di,h[0][1]))],
            [neg(mul(di,h[1][0])),mul(di,h[0][0])]]
def gram_from_h(h):
    return sp.Matrix(8,8,lambda i,j:mul(mul(E[i%4],h[i//4][j//4]),conj(E[j%4]))[0])
def action():return sp.diag(matrix(E[1]),matrix(E[1]))
def recover_h(g,j):
    assert g.shape==j.shape==(8,8) and g==g.T and integral(g) and integral(j)
    positive(g);assert j**4==-sp.eye(8) and j.T*g*j==g
    if j!=action():return None
    h=[]
    for a in range(2):
        row=[]
        for b in range(2):row.append(tuple([F(g[4*a,4*b])]+[-F(g[4*a+4-k,4*b]) for k in range(1,4)]))
        h.append(row)
    assert all(h[b][a]==conj(h[a][b]) for a in range(2) for b in range(2))
    assert gram_from_h(h)==g
    return h
def cubic_kernel(h):
    hi=inverse2(h);eta=[[hi[j][i] for j in range(2)] for i in range(2)]
    lists=((0,0,1),(0,1,1));out=[]
    for aa in lists:
        row=[]
        for bb in lists:
            terms=[]
            for p in permutations(range(3)):
                v=O
                for k in range(3):v=mul(v,eta[aa[k]][bb[p[k]]])
                terms.append(v)
            row.append(scale(sumfield(terms),F(1,6)))
        out.append(row)
    return out
def pairing(c,d,k):return sumfield(mul(mul(c[i],k[i][j]),conj(d[j])) for i in range(2) for j in range(2))
def coefficient(c):return (tuple(F(x) for x in c[:4]),tuple(F(x) for x in c[4:]))
def bits(value):
    if isinstance(value,F):return max(abs(value.numerator).bit_length(),value.denominator.bit_length())
    if isinstance(value,sp.Rational):return bits(F(value))
    if isinstance(value,int):return abs(value).bit_length()
    if isinstance(value,str):
        try:return bits(F(value))
        except (ValueError,ZeroDivisionError):return 0
    if isinstance(value,dict):return max([0]+[bits(x) for x in value.values()])
    if isinstance(value,(tuple,list)):return max([0]+[bits(x) for x in value])
    return 0
def encode(value):
    if isinstance(value,(F,sp.Rational)):return str(value)
    if isinstance(value,dict):return {k:encode(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)):return [encode(v) for v in value]
    return value
def lower_grid(g):
    assert integral(g)
    content=gcd(*(int(g[i,i]) for i in range(4)),*(2*int(g[i,j]) for i in range(4) for j in range(i)))
    determinant=int(g.det());assert determinant>0 and content>0
    v=isqrt(isqrt(determinant));v+=v**4<determinant
    bound=((v+content-1)//content)*content
    assert bound**4>=determinant and (bound-content<=0 or (bound-content)**4<determinant)
    return dict(determinant=determinant,energy_grid=content,lower=bound)
