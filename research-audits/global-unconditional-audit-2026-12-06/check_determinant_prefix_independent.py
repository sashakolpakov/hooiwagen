"""Independent coefficient/resultant/HNF audit. Requires SymPy; writes nothing."""
from itertools import product
import json
import sympy as s
from sympy.matrices.normalforms import hermite_normal_form
n,Q,cap=8,16,28
H=(15,12,0,12,4,12,12,10)
x=(0,-2,-1,-2,0,2,1,0)
y=(0,0,1,2,0,0,3,0)

def mul(a,b):
    out=[0]*n
    for i,u in enumerate(a):
        for j,v in enumerate(b):out[(i+j)%n]+=u*v*(1 if i+j<n else -1)
    return tuple(out)

def conjugate(a):
    return (a[0],)+tuple(-a[n-i] for i in range(1,n))

def matrix(a):
    return s.Matrix.hstack(*[s.Matrix(mul(a,tuple(int(i==j) for i in range(n)))) for j in range(n)])

def main():
    residual=tuple(v-u for u,v in zip(mul(H,x),y))
    assert all(v%Q==0 for v in residual)
    z=tuple(v//Q for v in residual)
    h=tuple(a+b for a,b in zip(mul(x,conjugate(x)),mul(y,conjugate(y))))
    assert h[0]==sum(a*a for a in x+y)==cap
    X=s.symbols('X')
    norm_h=int(s.resultant(X**n+1,sum(a*X**i for i,a in enumerate(h)),X))
    assert norm_h==132705746944
    J=hermite_normal_form(s.Matrix.hstack(matrix(x),2*matrix(z)))
    Jinv=J.inv()
    rejected=zero=0
    histogram={}
    for a in product((0,1),repeat=n):
        za=mul(z,a)
        zero+=all(v.q==1 for v in Jinv*s.Matrix(za))
        D=hermite_normal_form(s.Matrix.hstack(J,matrix(za)))
        norm=abs(int(D.det()))
        histogram[norm]=histogram.get(norm,0)+1
        rejected+=Q**(2*n)*norm**2>cap**n*norm_h
    assert (zero,rejected)==(16,0)
    assert histogram=={16:16,1:128,2:64,4:32,8:16}
    print(json.dumps({'profile':h,'profile_norm':norm_h,'carry':z,
        'ideal_norm_histogram':histogram,'zero_determinant_prefixes':zero,
        'rejected_prefixes':rejected,'prefixes':2**n},indent=2))

if __name__=='__main__':main()
