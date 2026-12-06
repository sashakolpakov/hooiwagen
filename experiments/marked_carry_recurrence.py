#!/usr/bin/env python3
"""Mark one independent binary gate using the unmarked residue recurrence.

At a regular unit x in a prime field, amplitudes are the coefficients of U^r
in F(x U) mod U^p-1. The input sequence is initial A^r readout (row action).
All large cases are evaluated without constructing the p residue bins.
"""

from collections import Counter
from itertools import product
from math import isqrt
from random import Random


def ident(n):
    return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))


class Arithmetic:
    def __init__(self, field):
        self.field=field
        self.cost=Counter()

    def matmul(self, a, b):
        self.cost['matrix_products']+=1
        cols=tuple(zip(*b))
        return tuple(tuple(sum(x*y for x,y in zip(row,col))%self.field for col in cols)
                     for row in a)

    def matpow(self, a, n):
        assert n>=0
        result=ident(len(a))
        while n:
            if n&1:
                result=self.matmul(result,a)
            n>>=1
            if n:
                a=self.matmul(a,a)
        return result

    def christoffel(self, m, a, horizontal, vertical):
        # Horizontals run first, with floor((r+1)a/m)-floor(ra/m)
        # verticals AFTER the horizontal at r. Matrices use row action.
        assert m>=0 and a>=0
        while m and a:
            self.cost['euclidean_quotients']+=1
            if m>a:
                q,m=divmod(m,a)
                vertical=self.matmul(self.matpow(horizontal,q),vertical)
            else:
                q,a=divmod(a,m)
                horizontal=self.matmul(horizontal,self.matpow(vertical,q))
        return self.matpow(horizontal,m) if m else self.matpow(vertical,a)

    def marked(self, p, x, h, start, transition, readout):
        l=self.field
        if p<3 or not p%2 or not x%l:
            raise ValueError('an odd prime group order and a unit evaluation point are required')
        d=len(start)
        if len(transition)!=d or any(len(row)!=d for row in transition) or len(readout)!=d:
            raise ValueError('incompatible recurrence dimensions')
        z=pow(x,h,l)
        v=(-z)%l
        a0=sum(u*c for u,c in zip(start,readout))%l
        if h%p==0:
            if not (1+z)%l:
                raise ValueError('singular scalar gate factor')
            return a0*z*pow(1+z,-1,l)%l
        denom=(1-pow(v,p,l))%l
        if not denom:
            raise ValueError('singular gate factor on the cyclic evaluation algebra')
        nu=(-pow(h,-1,p))%p
        scale=pow(v,nu,l)
        down=pow(v,-p,l)
        hor=tuple(tuple(scale*transition[i][j]%l for j in range(d))+(readout[i]%l,)
                  for i in range(d))+((0,)*d+(1,),)
        vert=tuple(tuple(down if i==j else 0 for j in range(d))+(0,)
                   for i in range(d))+((0,)*d+(1,),)
        composite=self.christoffel(p,nu,hor,vert)
        total=sum(start[i]*composite[i][-1] for i in range(d))%l
        return (a0-total*pow(denom,-1,l))%l


def materialize(start, transition, readout, p, l):
    state=start
    seq=[]
    for _ in range(p):
        seq.append(sum(u*c for u,c in zip(state,readout))%l)
        state=tuple(sum(state[i]*transition[i][j] for i in range(len(state)))%l
                    for j in range(len(state)))
    return seq


def direct_cyclic_solve(seq, x, h, l):
    # Solve B + x^h U^h B = x^h U^h F by ordinary elimination, with no
    # inverse geometric series or matrix-word recurrence in this check.
    p=len(seq)
    z=pow(x,h,l)
    rows=[]
    for i in range(p):
        rhs=z*seq[(i-h)%p]%l
        row=[int(i==j) for j in range(p)]
        row[(i-h)%p]=(row[(i-h)%p]+z)%l
        rows.append(row+[rhs])
    for j in range(p):
        pivot=next(i for i in range(j,p) if rows[i][j])
        rows[j],rows[pivot]=rows[pivot],rows[j]
        inv=pow(rows[j][j],-1,l)
        rows[j]=[a*inv%l for a in rows[j]]
        for i in range(p):
            if i!=j and rows[i][j]:
                r=rows[i][j]
                rows[i]=[(a-r*b)%l for a,b in zip(rows[i],rows[j])]
    return rows[0][-1]


def path_properties():
    l=101
    a=Arithmetic(l)
    hor=((1,3),(0,1))
    vert=((1,0),(2,1))
    total=0
    for m in range(1,21):
        for k in range(31):
            ref=ident(2)
            for r in range(m):
                ref=a.matmul(ref,hor)
                for _ in range((r+1)*k//m-r*k//m):
                    ref=a.matmul(ref,vert)
            assert ref==a.christoffel(m,k,hor,vert)
            total+=1
    return total


def cyclic_properties():
    rng=Random(1073007)
    comparisons=singular=0
    for p in (3,5,7,11,13,17):
        for l in (p,101):
            ar=Arithmetic(l)
            for trial in range(27):
                d=1+trial%3
                start=tuple(rng.randrange(l) for _ in range(d))
                transition=tuple(tuple(rng.randrange(l) for _ in range(d)) for _ in range(d))
                readout=tuple(rng.randrange(l) for _ in range(d))
                h=rng.choice((0,p,-p,1,-1,rng.randrange(-3*p,3*p)))
                x=rng.randrange(1,l)
                if (1+pow(x,h if h%p==0 else h*p,l))%l==0:
                    try:
                        ar.marked(p,x,h,start,transition,readout)
                    except ValueError:
                        singular+=1
                        continue
                    raise AssertionError('singular point was accepted')
                seq=materialize(start,transition,readout,p,l)
                assert ar.marked(p,x,h,start,transition,readout)==direct_cyclic_solve(seq,x,h,l)
                comparisons+=1
    # In a different characteristic a scalar gate may be regular even when
    # its generic geometric-series denominator is zero.
    assert (1+pow(2,3*3,19))%19==0
    assert Arithmetic(19).marked(3,2,3,(1,),((2,),),(1,))==8*pow(9,-1,19)%19
    return comparisons+1,singular


def gates_properties():
    rng=Random(1073008)
    checks=0
    for p in (3,5,7,11):
        l=101
        a=Arithmetic(l)
        for trial in range(8):
            x=1+trial
            gates=tuple(rng.randrange(-2*p,2*p+1) for _ in range(6))
            seq=[0]*p
            answer=[0]*len(gates)
            for bits in product((0,1), repeat=len(gates)):
                degree=sum(h*b for h,b in zip(gates,bits))
                s=pow(x,degree,l)
                seq[degree%p]=(seq[degree%p]+s)%l
                if degree%p==0:
                    answer=[(prev+bit*s)%l for prev,bit in zip(answer,bits)]
            trans=tuple(tuple(int(j+1==i) for j in range(p)) for i in range(p))
            readout=(1,)+(0,)*(p-1)
            for j,h in enumerate(gates):
                if (1+pow(x,h if h%p==0 else h*p,l))%l:
                    assert a.marked(p,x,h,tuple(seq),trans,readout)==answer[j]
                    checks+=1
    return checks


def independent_gates_large():
    m=61
    p=2**m-1
    x=7
    # Binary exponents occupy the integers [0,p] precisely once. The only
    # marked exponent divisible by p is p, independent of the chosen bit.
    start=(1,pow(x,p,p))
    trans=((x,0),(0,0))
    read=(1,1)
    out=[]
    charges=Counter()
    for i in range(m):
        ar=Arithmetic(p)
        value=ar.marked(p,x,1<<i,start,trans,read)
        assert value==pow(x,p,p)
        out.append(value)
        charges.update(ar.cost)
    return dict(prime=p,actual_binary_gates=m,all_marked_outputs=out[0],
                dimension=2,checks=len(out),charges=dict(charges))


def quadratic_large():
    p=2**61-1
    x=7
    # A slope close to the inverse golden ratio keeps the Euclidean loop
    # genuinely active. The closed-form audit uses no Euclidean path.
    nu=(isqrt(5*p*p)-p)//2
    h=(-pow(nu,-1,p))%p
    ar=Arithmetic(p)
    value=ar.marked(p,x,h,(1,0,0),((1,1,1),(0,1,2),(0,0,1)),(1,3,5))
    v=(-pow(x,h,p))%p
    denom=(1-pow(v,p,p))%p
    u=pow(1-v,-1,p)
    # D=V d/dV. In characteristic p, D(1−V^p)=0. For the permutation
    # j=nu*r mod p, r and nu^-1*j are the same field element.
    s0=denom*u%p
    s1=denom*v*u**2%p
    s2=denom*(v*u**2+2*v*v*u**3)%p
    inv=pow(nu,-1,p)
    total=(s0+3*inv*s1+5*inv**2*s2)%p
    assert value==(1-total*pow(denom,-1,p))%p
    return dict(prime=p,slope=nu,h=h,dimension=3,marked_output=value,charges=dict(ar.cost))


if __name__=='__main__':
    print('Noncommutative path comparisons',path_properties())
    print('Cyclic equation comparisons, rejected singular cases',cyclic_properties())
    print('Brute independent gate marks',gates_properties())
    print('61-bit carry modulus, independent binary gates',independent_gates_large())
    print('61-bit polynomial-recurrence control',quadratic_large())
