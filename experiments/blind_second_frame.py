"""Blind sparse-denominator selection of a second primitive frame, followed by a signed cycle.

Only the first frame, one physical anchor, and the prescribed relative operator
bounds enter selection. Both sparse coefficients and the second anchor reading
are unknown. The optional degree-eight input uses exactly the same search.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import gcd, isqrt, lcm

from flint import fmpq_mat, fmpz_mat

from folded_anchor_windows import energy, evaluate, native_basis
from native_failed_response import ball
from primitive_frame_pair import full_hnf_hull, identity, integral, multiplication, rotate


def positive_semidefinite(M):
    # Symmetric M has real eigenvalues. Nonnegative coefficients of
    # det(XI+M) exclude positive roots and hence negative eigenvalues.
    return all(x>=0 for x in (-M).charpoly().coeffs())


def canonical_denominator(j, u, v, n):
    """One shape modulo multiplication by a signed power of X.

    Normalizing either tap to the positive constant gives exactly two shapes.
    Negacyclic wrap changes the sign at the nonconstant tap on swapping.
    """
    if u<=0 or v==0 or not 0<j<n:
        raise ValueError("expected a nonzero, oriented two-tap denominator")
    swap=(n-j,abs(v),-u if v>0 else u)
    return min((j,u,v),swap)


def nonminimum_anchor(V):
    # Chosen without testing either frame. In the main run this sum is
    # strictly above the native incumbent and has four nonzero coordinates.
    rows=V.transpose().lll(delta=.99).tolist()
    return tuple(int(x+y) for x,y in zip(rows[0],rows[1])), int(min(energy(row) for row in rows))


def check_anchor_minors(z, j, y, expected):
    # z != 0 and X^j is irrational. Thus z,X^j z are rationally
    # independent in the field, and any nonzero row minor gives their
    # unique primitive three-column relation after including -y.
    moved=z
    for _ in range(j):
        moved=rotate(moved)
    cols=tuple(zip(z,moved,(-q for q in y)))
    for left,right in combinations(cols,2):
        a,b,c=left
        x,v,w=right
        cross=(b*w-c*v,c*x-a*w,a*v-b*x)
        if not any(cross):
            continue
        assert max(map(abs,cross))<=energy(y)
        divisor=gcd(*cross)*(1 if cross[0]>0 else -1)
        assert tuple(q//divisor for q in cross)==expected
        return
    raise AssertionError("the recovered anchor columns must have rank two")


def select(A, anchor, root, modulus, stats):
    n=A.nrows()
    T=int(energy(anchor))
    Ainv=fmpq_mat(A).inv()
    exponent=lcm(*(int(v.denominator) for v in Ainv.entries()))
    G=A.transpose()*A
    # On the native coefficient frame alpha in Y=A(L) means alpha(root)=0.
    stream=set()
    for j in range(1,n):
        rootj=pow(root,j,modulus)
        inv=pow(rootj,-1,modulus)
        for u in range(1,T+1):
            first=-T+((-u*inv+T)%modulus)
            stats["tap residue intervals"]+=1
            for v in range(first,T+1,modulus):
                if v:
                    stats["bounded denominators in the native image"]+=1
                    stream.add(canonical_denominator(j,u,v,n))
    stats["distinct denominator shapes"]=len(stream)
    choices=[]
    for j,u,v in sorted(stream):
        alpha=[u]+[v if i==j else 0 for i in range(1,n)]
        mul=multiplication(alpha)
        assert evaluate(alpha,root,modulus)==0
        # alpha=A*t for an integral t is necessary for joint primitivity.
        integral(Ainv*fmpq_mat([alpha]).transpose())
        fractional=fmpq_mat(mul).inv()*fmpq_mat(A)
        c0=lcm(*(int(x.denominator) for x in fractional.entries()))
        if c0>T:
            stats["minimum scale above coefficient bound"]+=1
            continue
        base=integral(c0*fractional)
        base_hull=full_hnf_hull(A,base)
        stats["base HNF tests"]+=1
        for c in range(c0,T+1,c0):
            if gcd(gcd(u,abs(v)),c)>1:
                continue
            stats["primitive integral numerator scales"]+=1
            # Audited against an independent direct HNF for every multiple.
            predicted=(base_hull==identity(n) and gcd(c//c0,exponent)==1)
            B=(c//c0)*base
            assert predicted==(full_hnf_hull(A,B)==identity(n))
            stats["scale HNF cross-checks"]+=1
            if not predicted:
                continue
            stats["jointly primitive scales"]+=1
            # 1/2 <= ||Bx||/||Ax|| <= 1; this also bounds the unknown
            # second anchor reading, so all candidate coefficients were tested.
            GS=B.transpose()*B
            if not (positive_semidefinite(G-GS) and positive_semidefinite(4*GS-G)):
                continue
            assert mul*B==c*A
            z=tuple(map(int,integral(fmpq_mat(B)*Ainv*fmpq_mat([anchor]).transpose()).entries()))
            assert 4*energy(z)>=T>=energy(z)
            check_anchor_minors(z,j,anchor,(u,v,c))
            stats["passing scale and shape classes"]+=1
            choices.append((j,u,v,c,abs(int(B.det())),z))
    return T,choices


def price_adjacent_cycle(n,p,omega,cap,choice):
    # Use the first input-acquired adjacent shape. Work in the two integer
    # arrays only. The original prime is reserved for the independent audit.
    j,u,v,c,_,_=choice
    assert j==1
    alphabet=range(-isqrt(cap),isqrt(cap)+1)
    stats=Counter()
    @cache
    def count(i, last, previous, spare):
        stats["cycle states"]+=1
        if i==n:
            return int(previous==last)
        total=0
        for digit in ([last] if i==n-1 else alphabet):
            stats["cycle edge trials"]+=1
            num=u*digit+v*(-previous if i==0 else previous)
            if num%c:
                continue
            y=num//c
            if y*y<=spare:
                total+=count(i+1,last,digit,spare-y*y)
        return total

    paths=sum(count(0,last,last,cap) for last in alphabet)
    def emit(i,last,previous,spare,word):
        if i==n:
            if any(word):
                yield tuple(word)
            return
        for digit in ([last] if i==n-1 else alphabet):
            stats["rank traversal trials"]+=1
            num=u*digit+v*(-previous if i==0 else previous)
            if num%c:
                continue
            y=num//c
            if y*y<=spare and count(i+1,last,digit,spare-y*y):
                yield from emit(i+1,last,digit,spare-y*y,word+[y])
    words=sorted(word for last in alphabet for word in emit(0,last,last,cap,[]))
    assert paths==len(words)+1
    inverse={word:i for i,word in enumerate(words)}
    assert len(inverse)==len(words) and all(inverse[word]==i for i,word in enumerate(words))
    print("cycle cap",cap,"cost",dict(stats),"physical energy histogram",dict(Counter(map(energy,words))))
    metric=[[int(i==j) for j in range(n)] for i in range(n)]
    reference,nodes=ball(metric,(0,)*n,Fraction(cap))
    truth={z for z in reference if any(z) and evaluate(z,omega,p)==0}
    assert set(words)==truth
    print("independent ambient audit nodes",nodes,"matching nonzero outputs",len(truth))


def run(n):
    p,omega={4:(41,3),8:(3217,279)}[n]
    V=fmpz_mat(native_basis(n,p,omega)).transpose()
    anchor,incumbent=nonminimum_anchor(V)
    assert any(anchor) and evaluate(anchor,omega,p)==0
    stats=Counter()
    T,choices=select(V,anchor,omega,p,stats)
    print("native",n,p,omega,"incumbent",incumbent,"input LLL-row sum anchor",anchor,
          "full coefficient bound",T,"individual coefficient triples before quotient",
          (n-1)*T*(2*T)*T)
    print("search costs",dict(stats),"accepted classes",choices)
    # Monomial numerator phase was quotiented because it merely signs and
    # rotates the output. Other normalizations of the denominator produce
    # the same second frame up to that output symmetry.
    adjacent=[x for x in choices if x[0]==1]
    if not adjacent:
        print("No qualifying adjacent pair in the full bounded two-tap/one-tap family.")
        return
    winner=adjacent[0]
    print("chosen adjacent denominator and scalar",winner[:4],"first, second frame indices",
          abs(int(V.det())),winner[4],"joint index",1)
    price_adjacent_cycle(n,p,omega,incumbent,winner)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--degree",type=int,choices=(4,8),default=4)
    run(parser.parse_args().degree)
