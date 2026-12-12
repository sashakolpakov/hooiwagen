"""Exact Gaussian rational linear algebra and degree-two polynomial readout."""
from fractions import Fraction as F
from math import isqrt

ZERO=(F(0),F(0));ONE=(F(1),F(0));I=(F(0),F(1))
def z(x=0,y=0):return F(x),F(y)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def conj(a):return a[0],-a[1]
def div(a,b):
    norm=b[0]*b[0]+b[1]*b[1];assert norm
    x=mul(a,conj(b));return x[0]/norm,x[1]/norm
def scale(a,c):return a[0]*c,a[1]*c
def data(a):return [str(a[0]),str(a[1])]
def summation(values):
    out=ZERO
    for value in values:out=add(out,value)
    return out


def rref(matrix,width=None):
    a=[[z(*v) for v in row] for row in matrix]
    width=len(a[0]) if a else (width or 0)
    pivots=[]
    for j in range(width):
        hit=next((i for i in range(len(pivots),len(a)) if a[i][j]!=ZERO),None)
        if hit is None:continue
        i=len(pivots);a[i],a[hit]=a[hit],a[i];pivot=a[i][j]
        a[i]=[div(v,pivot) for v in a[i]]
        for k in range(len(a)):
            if k==i or a[k][j]==ZERO:continue
            c=a[k][j];a[k]=[add(v,neg(mul(c,w))) for v,w in zip(a[k],a[i])]
        pivots.append(j)
        if len(pivots)==len(a):break
    return a,pivots


def nullspace(matrix,width):
    rr,pivots=rref(matrix,width)
    free=[j for j in range(width) if j not in pivots];out=[]
    for j in free:
        vector=[ZERO]*width;vector[j]=ONE
        for i,pivot in enumerate(pivots):vector[pivot]=neg(rr[i][j])
        out.append(vector)
    return out


def span_contains(rows,vector):
    _,p=rref(rows,len(vector));_,q=rref(rows+[vector],len(vector));return len(p)==len(q)


def trim(p):
    p=list(p)
    while p and p[-1]==ZERO:p.pop()
    return p


def poly_divrem(a,b,counter=None):
    a,b=trim(a),trim(b);assert b
    q=[ZERO]*max(0,len(a)-len(b)+1)
    while len(a)>=len(b):
        k=len(a)-len(b);c=div(a[-1],b[-1]);q[k]=c
        for j,v in enumerate(b):a[k+j]=add(a[k+j],neg(mul(c,v)))
        a=trim(a)
        if counter is not None:counter['gaussian_polynomial_division_steps']+=1
    return trim(q),a


def poly_gcd(a,b,counter=None):
    a,b=trim(a),trim(b)
    while b:a,b=b,poly_divrem(a,b,counter)[1]
    return [div(v,a[-1]) for v in a] if a else []


def rational_sqrt(x):
    if x<0:return None
    a=isqrt(x.numerator);b=isqrt(x.denominator)
    return F(a,b) if a*a==x.numerator and b*b==x.denominator else None


def gaussian_sqrt(value):
    if value==ZERO:return ZERO
    d,e=value;radius=rational_sqrt(d*d+e*e)
    if radius is None:return None
    a=rational_sqrt((radius+d)/2);b=rational_sqrt((radius-d)/2)
    if a is None or b is None:return None
    if e<0:b=-b
    result=(a,b)
    assert mul(result,result)==value
    return result


def field_quadratic_roots(polynomial):
    """Return all roots in Q(zeta8), with exact square-test evidence."""
    p=trim(polynomial)
    if len(p)==2:
        root=div(neg(p[0]),p[1])
        return [(root[0],F(0),root[1],F(0))],dict(degree=1)
    assert len(p)==3
    discriminant=add(mul(p[1],p[1]),neg(scale(mul(p[0],p[2]),F(4))))
    square=gaussian_sqrt(discriminant);kind='gaussian'
    if square is not None:sqrt=(square[0],F(0),square[1],F(0))
    else:
        square=gaussian_sqrt(div(discriminant,I));kind='zeta_times_gaussian'
        if square is None:
            return [],dict(degree=2,discriminant=data(discriminant),square_kind='outside_field')
        sqrt=(F(0),square[0],F(0),square[1])
    denominator=scale(p[2],F(2));constant=div(neg(p[1]),denominator)
    inverse=div(ONE,denominator);roots=[]
    # Multiplication by a Gaussian scalar in the power basis.
    def times(v,g):
        return (g[0]*v[0]-g[1]*v[2],g[0]*v[1]-g[1]*v[3],
                g[0]*v[2]+g[1]*v[0],g[0]*v[3]+g[1]*v[1])
    part=times(sqrt,inverse)
    center=(constant[0],F(0),constant[1],F(0))
    for sign in (1,-1):
        root=tuple(a+sign*b for a,b in zip(center,part))
        if root not in roots:roots.append(root)
    return roots,dict(degree=2,discriminant=data(discriminant),square_kind=kind,
                      gaussian_square_root=data(square),field_square_root=list(map(str,sqrt)))
