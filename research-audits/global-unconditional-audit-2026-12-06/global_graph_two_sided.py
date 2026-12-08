"""Budgeted exact graph SVP with verified inverse and half-energy enumeration.

H is a rectangular matrix of negacyclic polynomials, each length n. The graph
is y=H*x modulo Q with ordinary coefficient norm. No prefix or sparse-H promise
is used. Completion certifies the entire shell; budget exhaustion certifies only
an incumbent. There is no quasipolynomial running-time claim.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt
from time import perf_counter


def rotate(word, shift, n):
    out=[0]*len(word)
    for p,a in enumerate(word):
        track,j=divmod(p,n)
        winding,jj=divmod(j+shift,n)
        out[track*n+jj]=a*(-1 if winding & 1 else 1)
    return tuple(out)


def anchored_rotation(word,pivot,n):
    sign=1 if dict(word)[pivot]>0 else -1
    offset=pivot % n
    return tuple(sorted((track*n+(j-offset)%n,sign*a*(-1 if j<offset else 1))
                        for p,a in word for track,j in [divmod(p,n)]))


def exact_magnitudes(k, energy, cap, charge):
    charge('magnitude recursion nodes')
    if k==0:
        if energy==0:
            yield ()
        return
    if energy<k or energy>k*cap*cap:
        return
    for a in range(1,min(cap,isqrt(energy-k+1))+1):
        for rest in exact_magnitudes(k-1,energy-a*a,cap,charge):
            yield (a,)+rest


def inverse_graph(H,Q,charge):
    if len(H)!=len(H[0]):
        return None
    r,n=len(H),len(H[0][0]); d=r*n
    A=[[H[i//n][j//n][(i%n-j%n)%n]*(1 if i%n>=j%n else -1)%Q for j in range(d)] for i in range(d)]
    rows=[row+[int(i==j) for j in range(d)] for i,row in enumerate(A)]
    for k in range(d):
        pivot=next((i for i in range(k,d) if gcd(rows[i][k],Q)==1),None)
        if pivot is None:
            return None
        rows[k],rows[pivot]=rows[pivot],rows[k]
        inverse=pow(rows[k][k],-1,Q)
        rows[k]=[(a*inverse)%Q for a in rows[k]]
        charge('modular inverse arithmetic',2*d)
        for i in range(d):
            if i==k:
                continue
            c=rows[i][k]
            rows[i]=[(a-c*b)%Q for a,b in zip(rows[i],rows[k])]
            charge('modular inverse arithmetic',2*d)
    inverse=[row[d:] for row in rows]
    assert all(sum(A[i][k]*inverse[k][j] for k in range(d))%Q==int(i==j) for i in range(d) for j in range(d))
    charge('modular inverse verification',d**3)
    G=tuple(tuple(tuple(inverse[i*n+j][k*n] for j in range(n)) for k in range(r)) for i in range(r))
    assert all(inverse[i][j]==G[i//n][j//n][(i%n-j%n)%n]*(1 if i%n>=j%n else -1)%Q for i in range(d) for j in range(d))
    return G


def solve(H,Q,work_limit=200000,time_limit=10):
    start=perf_counter()
    if Q<2 or not H or not H[0]:
        raise ValueError('Require Q>=2 and a nonempty polynomial matrix')
    outputs,inputs,n=len(H),len(H[0]),len(H[0][0])
    if n<2 or n & (n-1) or any(len(row)!=inputs or any(len(a)!=n for a in row) for row in H):
        raise ValueError('Require rectangular H with common dyadic degree >=2')
    H=tuple(tuple(tuple(int(a)%Q for a in h) for h in row) for row in H)
    nx,ny=inputs*n,outputs*n
    best=Q*Q
    winners=set()
    stats=Counter()
    # These are all zero-residue words of the possible minimum Q^2.
    for j in range(nx+ny):
        for s in (-1,1):
            w=tuple(s*Q*int(i==j) for i in range(nx+ny))
            winners.add((w[:nx],w[nx:]))
    partial=set()
    inverse=None
    certified_through=0

    class Budget(Exception):
        pass

    def charge(key,amount=1):
        stats[key]+=amount
        stats['total charged work']+=amount
        if stats['total charged work']>work_limit:
            raise Budget('work limit')
        if perf_counter()-start>time_limit:
            raise Budget('time limit')

    def price(word,energy,polynomials=H,reverse=False):
        nonlocal best,partial,winners
        charge('representatives priced')
        residue=[]
        for row in polynomials:
            for j in range(n):
                total=0
                for p,a in word:
                    track,k=divmod(p,n)
                    total+=a*row[track][(j-k)%n]*(1 if j>=k else -1)
                residue.append(total%Q)
        charge('convolution multiply-adds',ny*len(word))
        choices=[(r,-r) if 2*r==Q else ((r,) if 2*r<Q else (r-Q,)) for r in residue]
        value=energy+sum(c[0]*c[0] for c in choices)
        if value>best:
            charge('point prices rejected')
            return
        x=[0]*nx
        for p,a in word:
            x[p]=a
        x=tuple(x)
        if value<best:
            best=value
            first_y=tuple(c[0] for c in choices)
            partial={(first_y,x) if reverse else (x,first_y)}
            winners=set()
            charge('incumbent improvements')
        for y in product(*choices):
            charge('stored representative lifts')
            partial.add((y,x) if reverse else (x,y))

    # A public nonzero incumbent needs no LLL or exact-SVP call.
    try:
        inverse=inverse_graph(H,Q,charge)
        for track in range(inputs):
            price(((track*n,1),),1)
            if inverse is not None:
                price(((track*n,1),),1,inverse,True)
        grade=1
        while grade<=(best//2 if inverse is not None else best):
            charge('input grades visited')
            for support in range(1,min(nx,grade)+1):
                for first_track in range(inputs):
                    anchor=first_track*n
                    if nx-anchor<support:
                        continue
                    for tail in combinations(range(anchor+1,nx),support-1):
                        charge('support configurations')
                        positions=(anchor,)+tail
                        for magnitudes in exact_magnitudes(support,grade,Q//2,charge):
                            for signs in product((-1,1),repeat=support-1):
                                charge('anchored candidates')
                                word=tuple(zip(positions,(magnitudes[0],)+tuple(a*s for a,s in zip(magnitudes[1:],signs))))
                                pivots=[p for p in tail if p//n==first_track]
                                if any(anchored_rotation(word,p,n)<word for p in pivots):
                                    charge('canonical rejects')
                                    continue
                                price(word,grade)
                                if inverse is not None:
                                    price(word,grade,inverse,True)
            certified_through=grade
            grade+=1
        for x,y in partial:
            for j in range(2*n):
                charge('expanded output vectors')
                winners.add((rotate(x,j,n),rotate(y,j,n)))
        status='complete'
        reason=None
    except Budget as e:
        status='incomplete'
        reason=str(e)
        # Keep a checked incumbent without pretending to have the full shell.
        if partial:
            winners={next(iter(partial))}
    return {'mode':'two-sided' if inverse is not None else 'one-sided fallback','status':status,'reason':reason,'minimum':best if status=='complete' else None,
            'incumbent':best,'shell':winners,'certified_input_energy_through':certified_through,
            'counts':dict(stats),'seconds':perf_counter()-start}
