"""Exact small determinant-fiber controls. Requires Python 3 and SymPy 1.14."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from hashlib import sha256
from itertools import product
from math import isqrt

from sympy import Matrix, ZZ, eye, zeros
from sympy.matrices.normalforms import smith_normal_decomp

CASES=[
    ("mixed quartic",4,(1,2,0,0),(1,1,0,0),(1,-1,0,0),((1,0,0,0),(1,2,0,0))),
    ("common factor",8,(3,2),(3,3),(3,-3),((1,1),(1,-3))),
    ("graph generator",4,(0,1,0,0),(1,0,1,0),(0,1,0,1),((1,0,0,0),(0,1,0,0))),
]


def norm(v):
    return sum(a*a for a in v)


def mul(u,v):
    """Negacyclic schoolbook multiplication, for the direct ordinary-ball check."""
    n=len(u)
    w=[0]*n
    for j,a in enumerate(u):
        for k,b in enumerate(v):
            w[(j+k)%n] += a*b*(1 if j+k<n else -1)
    return tuple(w)


def sub(u,v):
    return tuple(x-y for x,y in zip(u,v))


def ball(n,bound):
    if n==0:
        yield ()
        return
    r=isqrt(bound)
    for x in range(-r,r+1):
        for tail in ball(n-1,bound-x*x):
            yield (x,)+tail


def pairs(v):
    return list(zip(v[:len(v)//2],v[len(v)//2:]))


def gm(a,b):
    r,s=a
    u,v=b
    return r*u-s*v,r*v+s*u


def gdiv(a,b):
    r,s=gm(a,(b[0],-b[1]))
    return Fraction(r,norm(b)),Fraction(s,norm(b))


def nearest(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def canonical(a):
    if a==(0,0):
        return a
    return next(z for u in ((1,0),(0,1),(-1,0),(0,-1))
                if (z:=gm(u,a))[0]>0 and z[1]>=0)


def ggcd(a,b):
    while b!=(0,0):
        q=tuple(nearest(x) for x in gdiv(a,b))
        a,b=b,sub(a,gm(b,q))
    return canonical(a)


def content(vectors):
    return reduce(ggcd,(z for v in vectors for z in pairs(v)),(0,0))


def gring(z,n):
    v=[0]*n
    v[0],v[n//2]=z
    return tuple(v)


def integral(v):
    return all(Fraction(x).denominator==1 for x in v)


def flat(v):
    assert all(integral(z) for z in v)
    return tuple(int(x[0]) for x in v)+tuple(int(x[1]) for x in v)


def mat(v):
    """Construct the multiplication matrix by signed cyclic shifts."""
    n=len(v)
    return Matrix(n,n,lambda i,j:v[i-j] if i>=j else -v[n+i-j])


def mv(rows,v):
    return tuple(sum(x*y for x,y in zip(row,v)) for row in rows)


def rows(A):
    return [[int(x) for x in row] for row in A.tolist()]


def rounded_coset(base,c,bound):
    """Enumerate base+cR after Gaussian coefficient rounding by c."""
    residual=[sub(t,gm(c,tuple(nearest(z) for z in gdiv(t,c)))) for t in pairs(base)]
    width=isqrt(bound//norm(c))+2
    choices=[]
    for a in residual:
        sites=[]
        for z in product(range(-width,width+1),repeat=2):
            step=gm(c,z)
            w=tuple(i+j for i,j in zip(a,step))
            if norm(w)<=bound:
                sites.append(w)
        choices.append(sites)
    for site in product(*choices):
        word=flat(site)
        if norm(word)<=bound:
            yield word


def check_multipliers(Q,H,a,b,image_gcd):
    n=len(H)
    # beta(a,b) belongs to the graph iff beta Qa and beta(b-Ha) are in QR.
    beta_frac=gdiv((Q,0),image_gcd)
    beta_int=canonical(gdiv((Q,0),ggcd((Q,0),image_gcd)))
    assert integral(beta_int)
    # For fractional beta, beta*content(a,b) is integral whenever beta(a,b) is.
    # Exhaust the two ordinary coordinates of this integral Gaussian modulo Q.
    for scale,step in [((1,0),beta_int),(content([a,b]),None)]:
        aa=flat([gdiv(z,scale) for z in pairs(a)])
        bb=flat([gdiv(z,scale) for z in pairs(b)])
        if step is None:
            step=gm(scale,beta_frac)
        assert integral(step)
        for t in product(range(Q),repeat=2):
            gr=gring(t,n)
            ax,bx=mul(gr,aa),mul(gr,bb)
            member=all(v%Q==0 for v in sub(bx,mul(H,ax)))
            assert member==integral(gdiv(t,step))
    return tuple(map(int,beta_int)),tuple(map(str,beta_frac))


def test(case):
    name,Q,H,a,b,witness=case
    n=len(H)
    cap=min(Q**2,norm(witness[0])+norm(witness[1]))
    assert all(t%Q==0 for t in sub(witness[1],mul(H,witness[0])))
    direct=defaultdict(set)
    for word in ball(2*n,cap):
        x,y=word[:n],word[n:]
        if all(t%Q==0 for t in sub(y,mul(H,x))):
            direct[sub(mul(a,y),mul(b,x))].add(word)

    I=eye(n)
    graph=I.row_join(zeros(n)).col_join(mat(H).row_join(Q*I))
    exterior=(-mat(b)).row_join(mat(a))
    D=exterior*graph
    diag,left,right=smith_normal_decomp(D,domain=ZZ)
    assert diag==left*D*right
    assert abs(left.det())==abs(right.det())==1 and all(diag[i,i] for i in range(n))
    # Since right is unimodular, its last columns give the full integral kernel.
    kernel=graph*right[:,n:]
    assert exterior*kernel==zeros(n)
    image_gcd=content(rows(D.T))
    assert image_gcd==content([sub(mul(a,H),b),tuple(Q*x for x in a)])
    kx=content(rows(kernel[:n,:].T))
    ky=content(rows(kernel[n:,:].T))
    kernel_gcd=ggcd(kx,ky)
    beta_int,beta_frac=check_multipliers(Q,H,a,b,image_gcd)

    # Cauchy-Schwarz at each embedding, then Parseval, bounds ||ay-bx||².
    bound=cap*(sum(map(abs,a))**2+sum(map(abs,b))**2)
    gi=gring(image_gcd,n)
    dl,dr,gr=rows(left),rows(right[:,:n]),rows(graph)
    A=mat(a)
    adj,den=rows(A.adjugate()),int(A.det())
    assert den
    found=defaultdict(set)
    ndots=nimage=nx=0
    for v in ball(n,bound//norm(image_gcd)):
        dot=mul(gi,v)
        ndots+=1
        rhs=mv(dl,dot)
        if any(rhs[i]%diag[i,i] for i in range(n)):
            continue
        nimage+=1
        cof=tuple(rhs[i]//int(diag[i,i]) for i in range(n))
        x0=mv(gr,mv(dr,cof))[:n]
        for x in rounded_coset(x0,kx,cap):
            nx+=1
            numer=mv(adj,tuple(v+t for v,t in zip(dot,mul(b,x))))
            if any(y%den for y in numer):
                continue
            y=tuple(t//den for t in numer)
            if norm(x)+norm(y)>cap or any(t%Q for t in sub(y,mul(H,x))):
                continue
            assert sub(mul(a,y),mul(b,x))==dot
            found[dot].add(x+y)
    assert found==direct
    words=sorted((dot,word) for dot,group in found.items() for word in group)
    grade=Counter(norm(word) for _,word in words)
    mu=min(k for k in grade if k)
    minima={word for _,word in words if norm(word)==mu}
    assert minima=={word for group in direct.values() for word in group if norm(word)==mu}
    digest=sha256(repr(words).encode()).hexdigest()
    print(f'{name}: n={n} Q={Q} cap={cap} image_gcd={image_gcd} kernel_gcd(x,y,all)={(kx,ky,kernel_gcd)}')
    print(f'  multiplier_Zi={beta_int} multiplier_Qi={beta_frac}; Gaussian residues checked twice={Q**2}')
    print(f'  determinant candidates/image/affordable={ndots}/{nimage}/{len(found)}; priced x={nx}')
    print(f'  grades={dict(sorted(grade.items()))}; minimum={mu}; signed minima={len(minima)}; signed-pair SHA256={digest}')
    print(f'  affordable determinants (coordinates, number of lifts): {[(k,len(found[k])) for k in sorted(found)]}')


if __name__=='__main__':
    for case in CASES:
        test(case)
    print('PASS: complete signed sets in every affordable fiber agree with direct enumeration.')
