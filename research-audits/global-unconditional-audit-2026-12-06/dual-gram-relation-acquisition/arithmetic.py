"""Exact degree-four field, polynomial, and Gram-LLL arithmetic."""
from fractions import Fraction as F
from math import gcd,lcm
import sympy as sp

ZERO=(F(0),)*4
ONE=(F(1),F(0),F(0),F(0))


def add(x,y): return tuple(a+b for a,b in zip(x,y))
def neg(x): return tuple(-a for a in x)
def mul(x,y):
    z=[F(0)]*4
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            k=i+j;z[k%4]+=a*b*(1 if k<4 else -1)
    return tuple(z)
def conjugate(x): return (x[0],-x[3],-x[2],-x[1])
def norm(x):
    s=sum(a*a for a in x)
    c=x[0]*x[1]+x[1]*x[2]+x[2]*x[3]-x[0]*x[3]
    return s*s-2*c*c
def inverse(x):
    cols=[mul(x,tuple(F(i==j) for i in range(4))) for j in range(4)]
    ans=sp.Matrix(cols).T.inv()[:,0]
    return tuple(F(v) for v in ans)


def compositions(total,width):
    if width==1:
        yield (total,);return
    for head in range(total,-1,-1):
        for tail in compositions(total-head,width-1): yield (head,)+tail


def quadratic(matrix):
    result={};n=matrix.rows
    for i in range(n):
        for j in range(i,n):
            value=F(matrix[i,j])*(1 if i==j else 2)
            if value:
                e=[0]*n;e[i]+=1;e[j]+=1;result[tuple(e)]=value
    return result


def square(poly):
    result={}
    for a,x in poly.items():
        for b,y in poly.items():
            e=tuple(u+v for u,v in zip(a,b));result[e]=result.get(e,F(0))+x*y
    return {e:v for e,v in result.items() if v}


def norm_polynomial(linear):
    s=linear.T*linear
    cross=sp.zeros(4)
    for i,j,sign in ((0,1,1),(1,2,1),(2,3,1),(0,3,-1)):
        cross[i,j]=cross[j,i]=sp.Rational(sign,2)
    c=linear.T*cross*linear
    ss=square(quadratic(s));cc=square(quadratic(c))
    for e,value in cc.items(): ss[e]=ss.get(e,F(0))-2*value
    return {e:v for e,v in ss.items() if v}


def primitive_column(poly,monomials):
    denominator=lcm(*(v.denominator for v in poly.values()))
    integers=[int(poly.get(e,F(0))*denominator) for e in monomials]
    content=gcd(*integers)
    assert content>0
    return [x//content for x in integers],F(denominator,content)


def rows(m): return [[str(v) for v in row] for row in m.tolist()]
def frows(m): return [[F(v) for v in row] for row in m.tolist()]
def smatrix(m): return sp.Matrix([[sp.Rational(v.numerator,v.denominator) if isinstance(v,F) else v for v in row] for row in m])


def gs(gram):
    n=len(gram);mu=[[F(0)]*n for _ in range(n)];d=[]
    for i in range(n):
        for j in range(i):
            mu[i][j]=(gram[i][j]-sum(mu[i][k]*mu[j][k]*d[k] for k in range(j)))/d[j]
        d.append(gram[i][i]-sum(mu[i][k]**2*d[k] for k in range(i)))
        assert d[-1]>0
    return mu,d


def exact_lll(gram,step_limit=20000):
    """Exact delta=3/4, eta=1/2 row LLL, with rational Gram checkpoints."""
    n=len(gram);g=[[F(v) for v in row] for row in gram]
    t=[[int(i==j) for j in range(n)] for i in range(n)]
    count=dict(iterations=0,swaps=0,size_reductions=0,gs_recomputations=0,
               max_gram_rational_bits=0,max_transform_bits=1)
    def update():
        count['gs_recomputations']+=1
        count['max_gram_rational_bits']=max(count['max_gram_rational_bits'],*(max(abs(v.numerator).bit_length(),v.denominator.bit_length()) for row in g for v in row))
        count['max_transform_bits']=max(count['max_transform_bits'],*(abs(v).bit_length() for row in t for v in row))
        return gs(g)
    mu,d=update();k=1
    while k<n:
        if count['iterations']>=step_limit:
            return dict(status='incomplete_step_budget',transform=t,gram=g,mu=mu,pivots=d,counts=count)
        count['iterations']+=1
        for j in range(k-1,-1,-1):
            value=mu[k][j]+F(1,2);q=value.numerator//value.denominator
            if q:
                oldrow=g[k][:];diagonal=g[k][k]-2*q*g[k][j]+q*q*g[j][j]
                for i in range(n):
                    if i!=k:g[k][i]=g[i][k]=oldrow[i]-q*g[j][i]
                g[k][k]=diagonal;t[k]=[a-q*b for a,b in zip(t[k],t[j])]
                count['size_reductions']+=1;mu,d=update()
        if d[k]>=(F(3,4)-mu[k][k-1]**2)*d[k-1]:
            k+=1
        else:
            g[k],g[k-1]=g[k-1],g[k]
            for row in g:row[k],row[k-1]=row[k-1],row[k]
            t[k],t[k-1]=t[k-1],t[k]
            count['swaps']+=1;mu,d=update();k=max(1,k-1)
    assert all(abs(mu[i][j])<=F(1,2) for i in range(n) for j in range(i))
    return dict(status='complete',transform=t,gram=g,mu=mu,pivots=d,counts=count)
