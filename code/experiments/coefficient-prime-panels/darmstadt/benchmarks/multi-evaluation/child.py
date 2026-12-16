"""Exact rational rank-16 ball enumeration and evaluation-kernel construction."""
from fractions import Fraction
import math
from flint import fmpz_mat


def norm(word):
    return sum(value * value for value in word)


def evaluate(w, a, p):
    value = 0
    for c in reversed(w):
        value = (a*value+c) % p
    return value


def root_lattice(n, roots, p):
    factor = [1]
    for root in roots:
        factor = [((factor[j-1] if j else 0)-root*(factor[j] if j<len(factor) else 0))%p
                  for j in range(len(factor)+1)]
    k = len(roots)
    rows = [[p*int(j==i) for j in range(n)] for i in range(k)]
    rows += [[0]*i+factor+[0]*(n-i-k-1) for i in range(n-k)]
    assert len(rows)==n and all(evaluate(w,a,p)==0 for w in rows for a in roots)
    B=fmpz_mat(rows)
    assert abs(B.det())==p**k and len(set(roots))==k
    return B


def closed_ball(rows, bound):
    n=len(rows)
    ortho=[]
    mu=[[Fraction(0)]*n for _ in rows]
    gs=[]
    for i, x in enumerate(rows):
        v=[Fraction(a) for a in x]
        for j,u in enumerate(ortho):
            c=sum(a*b for a,b in zip(x,u))/gs[j]
            mu[i][j]=c
            v=[a-c*b for a,b in zip(v,u)]
        ortho.append(v)
        gs.append(norm(v))
        assert gs[-1]>0
    assert math.prod(gs) == int(fmpz_mat(rows).det())**2
    den=[math.lcm(*(mu[k][i].denominator for k in range(i+1,n))) for i in range(n)]
    numer=[[int(mu[k][i]*den[i]) for k in range(i+1,n)] for i in range(n)]
    z=[0]*n
    found=[]
    nodes=0
    def visit(i, rem):
        nonlocal nodes
        nodes+=1
        if i<0:
            w=tuple(sum(c*row[j] for c,row in zip(z,rows)) for j in range(n))
            assert norm(w)==bound-rem
            found.append(w)
            return
        d=den[i]
        s=sum(c*k for c,k in zip(numer[i],z[i+1:]))
        rad=rem*d*d/gs[i]
        r=math.isqrt(rad.numerator//rad.denominator)
        for t in range(-((s+r)//d),(r-s)//d+1):
            z[i]=t
            visit(i-1,rem-gs[i]*Fraction((s+t*d)**2,d*d))
    visit(n-1,Fraction(bound))
    assert len(found)==len(set(found))
    return found,nodes
