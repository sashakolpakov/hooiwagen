"""Deterministic factor-free ordinary basis with every pair generating a marked ideal.
Input J acts as a primitive 2n-th root on a rank-one projective ideal, w is
ordinary primitive. An optional unimodular starting basis has w as first column.
Dependencies: python-flint, SymPy. Run as a script for exact finite controls.
"""
from itertools import combinations
from math import gcd, prod

from flint import fmpz_mat, nmod_mat
from sympy import Poly, Symbol, ZZ, invert, primerange
from sympy.polys.galoistools import gf_berlekamp


def eye(n):
    return fmpz_mat([[int(i==j) for j in range(n)] for i in range(n)])


def unimod_inverse(A):
    out=fmpz_mat([[int(x) for x in row] for row in A.inv().table()])
    assert out*A==eye(A.ncols())
    return out


def col(A,j):
    return [int(A[i,j]) for i in range(A.nrows())]


def columns(cols):
    return fmpz_mat(list(map(list,zip(*cols))))


def orbit(J,v):
    z, out = columns([v]), []
    for _ in v:
        out.append(col(z,0))
        z = J*z
    return out


def index(rows):
    return abs(int(fmpz_mat(fmpz_mat(rows).hnf().table()[:len(rows[0])]).det()))


def indices(J,B,only_w=False):
    rows=[orbit(J,col(B,i)) for i in range(B.ncols())]
    pairs=[(rows[0],r) for r in rows[1:]] if only_w else combinations(rows,2)
    return [index(a+b) for a,b in pairs]


def local_change(J,B,p):
    n=J.nrows()
    def mod(A):
        return nmod_mat(A.nrows(),A.ncols(),[int(a)%p for a in A.entries()],p)
    I=mod(eye(n))
    M=mod(unimod_inverse(B)*J*B)
    axes=[mod(columns([col(eye(n),i)])) for i in range(n)]
    def krylov(v):
        out=[]
        for _ in range(n):
            out.append(col(v,0))
            v=M*v
        return mod(columns(out))
    cyclic=next((v for a in axes if (v:=krylov(a)).det()),None)
    if cyclic is None:
        X=Symbol('X')
        F=Poly(X**n+1,X,modulus=p)
        def evaluate(poly):
            result=0*I
            for c in poly.all_coeffs():
                result=M*result+int(c)*I
            return result
        y=0*axes[0]
        # Small p is bounded by n^3. Berlekamp's scalar scan is deterministic.
        factors=[]
        for block,e in F.sqf_list()[1]:
            coeffs=[ZZ(int(v)%p) for v in block.all_coeffs()]
            factors.extend((Poly.from_list(row,X,modulus=p),e)
                           for row in gf_berlekamp(coeffs,p,ZZ))
        for f,e in factors:
            local=f**e
            other=F.exquo(local)
            projector=evaluate((other*invert(other,local)).rem(F))
            rows=evaluate(f).transpose().table()
            rank=nmod_mat(rows,p).rank()
            a=next(a for a in axes if nmod_mat(rows+a.transpose().table(),p).rank()>rank)
            y+=projector*a
        cyclic=krylov(y)
    assert cyclic.det()
    coeff=cyclic.inv()*axes[0]
    pivot=next(i for i in range(n) if coeff[i,0])
    cols=[col(I,0)]+[col(cyclic,i) for i in range(n) if i!=pivot]
    scale=pow(int(mod(columns(cols)).det()),-1,p)
    cols[-1]=[scale*a%p for a in cols[-1]]
    return [[int(a) for a in r] for r in columns(cols).table()]


def local_lift(B,C,p,other):
    """Record elementary elimination of the parabolic and lift its inverse."""
    n=len(C)
    moves=[]
    def add(i,j,c):
        c%=p
        if c:
            assert j!=0 and i!=j
            C[i]=[(u+c*v)%p for u,v in zip(C[i],C[j])]
            moves.append((i,j,c))
    for i in range(1,n):
        if not C[i][i]:
            add(i,next(j for j in range(i+1,n) if C[j][i]),1)
        for j in range(n):
            if i!=j:
                add(j,i,-C[j][i]*pow(C[i][i],-1,p))
    for i in range(1,n-1):
        j=i+1
        u=pow(C[i][i],-1,p)
        for a,b,c in [(j,i,-u),(i,j,pow(u,-1,p)-1),(j,i,1),(i,j,u-1)]:
            add(a,b,c)
    assert C==eye(n).table()
    B=fmpz_mat(B)
    for i,j,c in moves:
        lift=other*((-c*pow(other,-1,p))%p)
        for h in range(n):
            B[h,j]+=lift*B[h,i]
    return B


def select(modulus,cutoff,badness):
    """Partition prime powers by which candidate first succeeds, using only gcd."""
    answer,used,remaining=0,1,modulus
    blocks=[]
    attempts=0
    for t in range(cutoff+1):
        if remaining==1:
            break
        attempts+=1
        bad=badness(t,remaining)
        left=gcd(remaining,pow(bad,remaining.bit_length(),remaining))
        good=remaining//left
        if good>1:
            answer+=used*(((t-answer)*pow(used,-1,good))%good)
            used*=good
            blocks.append((t,good.bit_length()))
        remaining=left
    assert remaining==1
    return answer,attempts,blocks


def construct(J,w,initial=None,min_other_index=1):
    n=len(w)
    if n<2 or n & (n-1):
        raise ValueError('degree must be a power of two >=2')
    if initial is None:
        H,V=columns([w]).hnf(transform=True)
        if col(H,0)!=col(eye(n),0):
            raise ValueError('word must be ordinary primitive')
        B=unimod_inverse(V)
    else:
        B=fmpz_mat(initial)
    assert abs(B.det())==1 and col(B,0)==list(w)
    original=indices(J,B)
    if all(z==1 for z in original) and all(
            abs(int(fmpz_mat(orbit(J,col(B,j))).det()))>=min_other_index for j in range(1,n)):
        return B,dict(already_certified=True)
    small=list(map(int,primerange(2,n**3+1)))
    A=prod(small)
    repairs=[p for p in small if any(d%p==0 for d in original)]
    for p in repairs:
        B=local_lift(B,local_change(J,B,p),p,A//p)
    cols=[col(B,j) for j in range(n)]
    # This same shift on all non-w columns is unimodular because its
    # coefficients in those columns sum to zero. At P containing w, either
    # all other residues are the same nonzero value or the shift is nonconstant.
    def first(t):
        shift=[A*sum(t**(j)*(cols[j][i]-cols[-1][i]) for j in range(1,n-1))
               for i in range(n)]
        return columns([w]+[[x+y for x,y in zip(b,shift)] for b in cols[1:]])
    def bad(C,m,pinned):
        return prod(gcd(s,m) for s in indices(J,C,only_w=pinned))
    def orbit_index(v):
        return abs(int(fmpz_mat(orbit(J,v)).det()))
    Nw=orbit_index(w)
    t,c1,parts1=select(Nw,n**3,lambda t,m:bad(first(t),m,True))
    B=first(t)
    cols=[col(B,j) for j in range(n)]
    diffs=prod(orbit_index([x-y for x,y in zip(v,u)])
              for v,u in combinations(cols[1:],2))
    # A simultaneously bad shifted pair forces a prime in the fixed difference.
    # The pinned pairs already generate L and adding multiples of w preserves it.
    def last(t):
        return columns([w]+[[x+A*t*y for x,y in zip(v,w)] for v in cols[1:]])
    t,c2,parts2=select(diffs,n**3,lambda t,m:bad(last(t),m,False))
    step=0
    while True:
        B=last(t+step*diffs)
        if all(orbit_index(col(B,j))>=min_other_index for j in range(1,n)):
            break
        step=max(1,step*2)
    assert abs(B.det())==1 and col(B,0)==list(w)
    assert indices(J,B)==[1]*(n*(n-1)//2)
    return B,dict(small_repairs=repairs,first_trials=c1,first_blocks=parts1,
                  last_trials=c2,last_blocks=parts2,inflation_multiplier=step)


def demo():
    # Purely local exercise of the Berlekamp/CRT branch; none of these four
    # coordinate axes generates the product algebra over F17.
    roots=[x for x in range(17) if (x**4+1)%17==0]
    split=fmpz_mat([[r*int(i==j) for j in range(4)] for i,r in enumerate(roots)])
    change=local_change(split,eye(4),17)
    assert all(change[i][j]%17 for i in range(4) for j in range(1,4))
    J=columns([[0,1,0,0],[0,0,1,0],[0,0,0,1],[-1,0,0,0]])
    r,q=[next(a for a in range(p) if pow(a,4,p)==p-1) for p in [97,113]]
    w=[-r,1,0,0]
    c=-pow(r*r,-1,97)%97
    d=-q*q*pow(q-r,-1,113)%113
    e=-q**3*pow(q-r,-1,113)%113
    start=columns([w,[1,0,c,0],[0,0,1,0],[0,0,0,1]])
    for i in range(4):
        start[i,2]+=d*w[i]
        start[i,3]+=e*w[i]
    P=columns([[17,0,0,0],[-2,1,0,0],[-4,0,1,0],[-8,0,0,1]])
    PJ=fmpz_mat([[int(a) for a in row] for row in P.solve(J*P).table()]); assert P*PJ==J*P
    for label,mark,word,B,lower in [('R',J,w,start,1),('P17',PJ,[0,1,0,0],None,2**800)]:
        if B is not None:
            print(label,'initial indices',indices(mark,B))
        basis,stats=construct(mark,word,B,min_other_index=lower)
        print(label,stats,'det',basis.det(),'pair indices',indices(mark,basis),
              'max entry bits',max(abs(int(a)).bit_length() for a in basis.entries()))


def nonprincipal_control():
    """Checked directly in the standard HNF of P, without factoring any index."""
    n,p,r=32,193,94
    J=columns([[int(i==j+1)-int(i==0 and j==n-1) for i in range(n)] for j in range(n)])
    H=eye(n)
    H[0,0]=p
    for j in range(1,n):
        H[0,j]=-pow(r,j,p)
    mark=fmpz_mat([[int(z) for z in row] for row in H.solve(J*H).table()])
    assert H*mark==J*H
    raw=eye(n)
    raw[0,0]=p
    for j in range(n-1):
        a=[0]*n
        a[0]=2*p
        a[j]-=r
        a[j+1]+=1
        for i in range(n):
            raw[i,j+1]=a[i]
    B=fmpz_mat([[int(z) for z in row] for row in H.solve(raw).table()])
    assert H*B==raw and abs(B.det())==1
    B,report=construct(mark,col(B,0),B,min_other_index=12**(n//2)//p+1)
    assert report==dict(already_certified=True)
    ids=indices(mark,B)
    assert len(ids)==496 and all(v==1 for v in ids)
    named=[int(i in (0,13))-int(i==3) for i in range(n)]
    word=H.solve(columns([named]))
    x=[int(z) for z in word.entries()]
    assert H*columns([x])==columns([named])
    # q(x)=3 and primitive order-64 evaluation excludes every signed monomial
    # and every sum of two distinct signed monomials from P.
    assert pow(r,32,p)==p-1 and sum(a*a for a in named)==3
    rx=orbit(mark,x)
    coverage=[index(rx+orbit(mark,col(B,j)))==1 for j in range(1,n)]
    norms=[p*abs(int(fmpz_mat(orbit(mark,col(B,j))).det())) for j in range(1,n)]
    assert all(v*v>12**n for v in norms) and sum(coverage)>=16
    print('nonprincipal P193, n32: det',B.det(),'pair indices 1:',len(ids),
          'nd>2sqrt(3):',len(norms),'min norm bits:',min(norms).bit_length(),
          'coprime to named true minimum:',sum(coverage),'of',len(coverage))


if __name__=='__main__':
    demo()
    nonprincipal_control()
