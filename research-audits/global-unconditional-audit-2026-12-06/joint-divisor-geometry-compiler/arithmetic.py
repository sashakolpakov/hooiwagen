"""Exact rational/Gaussian arithmetic; no import-time experiment."""
from fractions import Fraction as Q
from math import comb
ZERO=(Q(0),Q(0)); ONE=(Q(1),Q(0)); I=(Q(0),Q(1))
def g(a=0,b=0): return (Q(a),Q(b))
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[0],-a[1])
def sub(a,b): return add(a,neg(b))
def conj(a): return (a[0],-a[1])
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,b): return (a[0]*b,a[1]*b)
def norm(a): return a[0]*a[0]+a[1]*a[1]
def div(a,b): return scale(mul(a,conj(b)),1/norm(b))
def power(a,k):
    z=ONE
    for _ in range(k): z=mul(z,a)
    return z
def total(xs):
    z=ZERO
    for x in xs: z=add(z,x)
    return z
def data(a): return [str(a[0]),str(a[1])]
def integral(a): return all(x.denominator==1 for x in a)
def nearest(x): return (x+Q(1,2)).numerator//(x+Q(1,2)).denominator
def coefficient_gcd(coefficients):
    a=ZERO; transcript=[]
    for j,b in enumerate(coefficients):
        while b!=ZERO:
            z=div(a,b); q=g(nearest(z[0]),nearest(z[1])); r=sub(a,mul(q,b))
            assert 2*norm(r)<=norm(b)
            transcript.append({'coefficient':j,'a':data(a),'b':data(b),'q':data(q),'r':data(r)})
            a,b=b,r
        if norm(a)==1: break
    assert all(integral(div(c,a)) for c in coefficients)
    return a,transcript
def polynomial_mul(a,b):
    c=[ZERO]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        for k,y in enumerate(b): c[j+k]=add(c[j+k],mul(x,y))
    return c
def polynomial_power(a,k):
    c=[ONE]
    for _ in range(k): c=polynomial_mul(c,a)
    return c
def factor_polynomial(factors):
    c=[ONE]
    for a,b in factors: c=polynomial_mul(c,[b,a])
    return c
def field_mul(a,b):
    m=len(a); c=[ZERO]*m
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            t=mul(x,y)
            if j+k>=m: t=mul(t,I)
            c[(j+k)%m]=add(c[(j+k)%m],t)
    return c
def field_linear(a,x,b,y): return [add(mul(a,u),mul(b,v)) for u,v in zip(x,y)]
def multiplication_matrix(a):
    m=len(a); out=[[ZERO for _ in range(m)] for _ in range(m)]
    for j in range(m):
        for k,v in enumerate(a): out[(j+k)%m][j]=mul(v,I) if j+k>=m else v
    return out
def determinant(a):
    a=[row[:] for row in a]; z=ONE; transcript=[]; updates=0
    for j in range(len(a)):
        p=next((k for k in range(j,len(a)) if a[k][j]!=ZERO),None)
        if p is None: return ZERO,transcript,updates
        if p!=j: a[j],a[p]=a[p],a[j]; z=neg(z)
        pivot=a[j][j]; z=mul(z,pivot)
        transcript.append({'column':j,'pivot_row':p,'pivot':data(pivot)})
        for k in range(j+1,len(a)):
            t=div(a[k][j],pivot)
            for l in range(j+1,len(a)):
                a[k][l]=sub(a[k][l],mul(t,a[j][l])); updates+=1
            a[k][j]=ZERO
    return z,transcript,updates
def valuation(z):
    assert z!=ZERO and integral(z)
    k=0; rho=g(1,-1)
    while integral(div(z,rho)): z=div(z,rho); k+=1
    return k
def monomial_kernel(d,c):
    out=[]; terms=0
    for j in range(d+1):
        row=[]
        for k in range(d+1):
            entry=ZERO
            for h in range(max(0,k-(d-j)),min(j,k)+1):
                v=ONE
                for a,e in [(c[0][0],h),(c[0][1],j-h),(c[1][0],k-h),(c[1][1],d-j-k+h)]: v=mul(v,power(a,e))
                entry=add(entry,scale(v,Q(comb(j,h)*comb(d-j,k-h),comb(d,k)))); terms+=1
            row.append(entry)
        out.append(row)
    return out,terms
def residue_mul(a,b):
    return ((a&1)*(b&1))|((((a&1)*((b>>1)&1)+((a>>1)&1)*(b&1))&1)<<1)
def scalar_residue(a):
    assert integral(a)
    return (int(a[0])+int(a[1]))&1
def bit_height(value):
    if isinstance(value,dict): return max([0]+[bit_height(x) for x in value.values()])
    if isinstance(value,(list,tuple)): return max([0]+[bit_height(x) for x in value])
    try:
        x=Q(value)
        return max(abs(x.numerator).bit_length(),x.denominator.bit_length())
    except (TypeError,ValueError,ZeroDivisionError): return 0
