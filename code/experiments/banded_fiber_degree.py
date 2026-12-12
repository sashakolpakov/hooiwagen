#!/usr/bin/env python3
"""Exact signed degree of two integral cyclotomic synthesis filters.

Find two proper native subideals from the input, then sum signed weights on
bounded integral representations, counting physical words over their union
of syzygy cosets. No choice of a cofactor coset appears in the algorithm.
The replay has four physical dimensions and uses exact vectorized integers.
"""

from collections import Counter
from itertools import permutations, product
from math import gcd, isqrt
import argparse

import numpy as np
import sympy as sp


def synth(poly):
    m = sp.zeros(4)
    for i in range(4):
        for j, a in enumerate(poly):
            m[(i+j) % 4, i] += a * (-1 if i+j >= 4 else 1)
    return m


def choose(p, w, bound=6):
    pool = []
    for a, b, c in product(range(-bound,bound+1),range(-bound,bound+1),range(1,bound+1)):
        if a == 0 or (a+b*w+c*w*w) % p:
            continue
        index = ((a*a-c*c)**2+(2*a*c-b*b)**2) // p
        if index > 1:
            pool.append((a*a+b*b+c*c, index, (a,b,c)))
    pool.sort()
    for i, g in enumerate(pool):
        for h in pool[i+1:]:
            if gcd(g[1], h[1]) == 1:
                return g, h
    raise ValueError('no generating pair in the scanned input bands')


def asint(x):
    return np.array(x.tolist(), dtype=np.int64)


def signed_counts(p, w):
    first, second = choose(p, w)
    cap, g, h = first[0], synth(first[2]), synth(second[2])
    m = g.row_join(h)
    k = h.col_join(-g)
    s = k.T*k
    assert m*k == sp.zeros(4) and m*m.T == s
    # gcd(N(g)/p,N(h)/p)=1 and both filters vanish at w, so (g,h)=P.
    assert abs(g.det()) == p*first[1] and abs(h.det()) == p*second[1]
    row_bounds = sp.Matrix([sum(abs(x) for x in s.row(j)) for j in range(4)])
    radius = isqrt(cap-1)+1
    # r = M^t S^-1 f + K S^-1 b, where b=K^t r is within row_bounds
    # whenever a signed local term is nonzero.
    b_low = sp.Matrix([-sum(max(x,0) for x in s.row(j)) for j in range(4)])
    b_hi = b_low+row_bounds-sp.ones(4,1)
    b_center = (b_low+b_hi)/2
    b_radius = (b_hi-b_low)/2
    ks = k*s.inv()
    center_r = ks*b_center
    rad_r = abs(m.T*s.inv())*sp.ones(4,1)*radius + abs(ks)*b_radius
    r_lo = [int(sp.ceiling(c-d)) for c,d in zip(center_r,rad_r)]
    r_hi = [int(sp.floor(c+d)) for c,d in zip(center_r,rad_r)]
    # Enumerate v. For each v, the u box follows from Gu+Hv=f, |f_i|<=sqrt(cap).
    det = abs(int(g.det()))
    adj = g.inv()*det
    assert all(x.is_Integer for x in adj)
    dev = isqrt(cap*int(sum(x*x for x in adj.row(0))))
    span = 1+2*dev//det
    # Assert the fixed fixture cannot overflow int64 in any arithmetic below.
    maxbase = max(max(r_hi),-min(r_lo))
    entry = max(abs(x) for a in (g,h,k,s,adj,adj*h) for x in a)
    assert 4096*(maxbase+span+1)**2*(entry+1)**2 < 2**62
    g,h,k,s,adj_h = [asint(a) for a in (g,h,k,s,adj*h)]
    perms = []
    for pi in permutations(range(4)):
        if not all(s[j,pi[j]] for j in range(4)):
            continue
        sg = (-1)**sum(pi[i] > pi[j] for i in range(4) for j in range(i+1,4))
        off = np.array([sum(s[j,pi[t]] for t in range(j)) for j in range(4)])
        step = np.array([s[j,pi[j]] for j in range(4)])
        perms.append((sg,off,step))
    vs = np.array(list(product(*(range(lo,hi+1) for lo,hi in zip(r_lo[4:],r_hi[4:])))), dtype=np.int64)
    charges = Counter(v_catalog=len(vs), permutations=len(perms))
    total = Counter()
    for start in range(0,len(vs),2048):
        v0 = vs[start:start+2048]
        num = -v0@adj_h.T
        lo, hi = -((dev-num)//det), (num+dev)//det
        for shifts in product(range(span), repeat=4):
            u0 = lo + shifts
            inside = np.all((u0<=hi) & (u0>=np.array(r_lo[:4])) & (u0<=np.array(r_hi[:4])), axis=1)
            charges['representation_box_probes'] += len(u0)
            if not inside.any():
                continue
            u, v = u0[inside], v0[inside]
            f = u@g.T + v@h.T
            ok = np.sum(f*f,axis=1) <= cap
            if not ok.any():
                continue
            f, u, v = f[ok], u[ok], v[ok]
            b = np.concatenate((u,v),axis=1)@k
            valid = np.all(np.abs(b) <= np.array(list(map(int, row_bounds))), axis=1)
            f,b = f[valid],b[valid]
            if not len(f):
                continue
            weights = np.zeros(len(f),dtype=np.int64)
            charges['local_degree_tests'] += len(f)*len(perms)
            for sign,off,step in perms:
                base = b+off
                slopes = ((base+step >= 0).astype(np.int64) -
                          (base >= 0).astype(np.int64))
                weights += sign * np.prod(slopes,axis=1)
            for x, weight in zip(f[weights!=0].tolist(),weights[weights!=0].tolist()):
                total[tuple(x)] += weight
                charges['nonzero_signed_representations'] += 1
    # Fold the signed result only after summing. Its division by p is exact.
    assert total and all(v == p for v in total.values())
    support = tuple(sorted(total))
    assert all(sum(u*pow(w,i,p) for i,u in enumerate(x))%p==0 for x in support)
    levels = Counter(sum(u*u for u in x) for x in support)
    mu = min(t for t in levels if t)
    ground = tuple(x for x in support if sum(u*u for u in x)==mu)
    ranks = {x:i for i,x in enumerate(ground)}
    assert all(ground[ranks[x]]==x for x in ground)
    # Independent audit on the physical lattice, consulted last.
    direct = {x for x in product(range(-isqrt(cap),isqrt(cap)+1),repeat=4)
              if sum(u*u for u in x)<=cap and sum(u*pow(w,i,p) for i,u in enumerate(x))%p==0}
    assert set(support)==direct
    return dict(input=(4,p,w),g=first,h=second,upper=cap,
                representation_bounds=list(zip(r_lo,r_hi)), degrees=dict(sorted(levels.items())),
                charges=dict(charges), minimum=mu, ground_words=len(ground))


if __name__ == '__main__':
    pa = argparse.ArgumentParser(description=__doc__)
    pa.add_argument('--prime',type=int,default=41)
    args = pa.parse_args()
    omega = next(w for w in range(2,args.prime) if pow(w,4,args.prime)==args.prime-1)
    print(signed_counts(args.prime,omega))
