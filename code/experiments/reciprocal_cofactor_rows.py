"""Acquire polynomial masks on a native score/carry by a digit transfer.

Run: python3 experiments/reciprocal_cofactor_rows.py (NumPy and python-flint).
The exact runs charge the score population A and a 2^16-element field
arithmetic table. A separate seeded identity-test replay sets its evaluation
budget independently of A. Integer syndrome bins are opened after acquisition.
"""
from collections import defaultdict
from functools import lru_cache
from math import isqrt
from random import Random

import numpy as np
from reciprocal_feature_selection import centered_roots, decode, encode, parity, pivots, words


class Field:
    """GF(2^16), generator X modulo X^16+X^12+X^3+X+1."""
    order = 65535

    def __init__(self):
        powers = np.empty(self.order, dtype=np.uint16)
        val = 1
        for i in range(self.order):
            powers[i] = val
            val <<= 1
            if val >= 65536:
                val ^= 0x1100B
        assert val == 1 and np.unique(powers).size == self.order
        self.exp = np.tile(powers, 2)
        self.log = np.zeros(65536, dtype=np.int32)
        self.log[powers] = np.arange(self.order)

    def mul(self, a, b):
        return np.where((a != 0) & (b != 0), self.exp[self.log[a]+self.log[b]], np.uint16(0))


def echelon(field, matrix):
    a, cols = matrix.copy(), []
    for c in range(a.shape[1]):
        r = len(cols)
        nz = np.flatnonzero(a[r:, c])
        if not nz.size:
            continue
        a[[r, r+nz[0]]] = a[[r+nz[0], r]]
        a[r] = field.mul(a[r], field.exp[field.order-field.log[a[r,c]]])
        scale = a[:, c].copy()
        scale[r] = 0
        a ^= field.mul(scale[:, None], a[r])
        cols.append(c)
    return a[:len(cols)], cols


def lucas_offsets(degree):
    """Nonzero exponents of (u+u^-1)^degree, including multiplicities mod two."""
    submask = degree
    while True:
        yield degree-2*submask
        if not submask:
            return
        submask = (submask-1) & degree


def transferred(n, p, omega, e, t, j, radius, exponents, field, confidence=None):
    h = centered_roots(n, p, omega)
    width = (2*radius).bit_length()
    r = 1+n*width
    tail = [sum(v*v for v in range(i+1,n+1)) for i in range(n+1)]

    def next_states(i, energy, score):
        if i < n and score*score <= energy*tail[i]:
            for d in range(-isqrt(energy), isqrt(energy)+1):
                yield d, (i+1, energy-d*d, score-(i+1)*d)

    @lru_cache(None)
    def population(i, energy, score):
        if i == n:
            return int(energy == score == 0)
        return sum(population(*state) for _, state in next_states(i,energy,score))

    A = population(0,e,t)
    H = isqrt(e*sum(a*a for a in h))+abs(p*j)
    assert 2*H < field.order and A > 0
    offsets = [tuple(lucas_offsets(l)) for l in exponents]
    if confidence is None:
        # u^v+u^-v is monic of degree v in z=u+u^-1 and has zero constant
        # in characteristic two. These A tests span z,...,z^A.
        points = range(1,A+1)
    else:
        # For fully independent uniform nonzero beta a fixed false relation
        # vanishes with probability <=2H/65535. Union over (2^16)^columns
        # choices. The repeatable seeded sample is cross-checked below.
        saved_bits = (field.order//(2*H)).bit_length()-1
        assert saved_bits > 0
        count = (16*r*len(exponents)+confidence+saved_bits-1)//saved_bits
        rng = Random(20261203)
        points = [rng.randrange(field.order) for _ in range(count)]
    shifts_used = {shift for group in offsets for shift in group}
    needed = set(shifts_used)
    needed.update(sign*v+shift for v in points for sign in (-1,1) for shift in shifts_used)
    powers = np.array(sorted({v % field.order for v in needed}))
    index = {int(v):i for i,v in enumerate(powers)}
    shifts = {(i,d):field.exp[(a*d*powers) % field.order] for i,a in enumerate(h)
              for d in range(-isqrt(e), isqrt(e)+1)}
    transitions = 0

    @lru_cache(None)
    def data(i, energy, score):
        nonlocal transitions
        a = np.zeros((r, powers.size), dtype=np.uint16)
        if i == n:
            assert energy == score == 0
            a[0] = 1
            return a
        for d, state in next_states(i,energy,score):
            if not population(*state):
                continue
            shifted = field.mul(data(*state), shifts[i,d])
            a ^= shifted
            for b in range(width):
                if ((d+radius) >> b) & 1:
                    a[1+i*width+b] ^= shifted[0]
            transitions += 1
        return a

    evaluations = field.mul(data(0,e,t), field.exp[(-p*j*powers) % field.order])
    moments, blocks = [], []
    for group in offsets:
        columns = [index[shift % field.order] for shift in group]
        moments.append(np.bitwise_xor.reduce(evaluations[:,columns], axis=1))
        folded = np.zeros((len(points),r),dtype=np.uint16)
        for shift in group:
            for sign in (-1,1):
                ix = [index[(sign*v+shift) % field.order] for v in points]
                folded ^= evaluations[:,ix].T
        blocks.append(folded)
    return A, np.asarray(moments), transitions, H, np.hstack(blocks), len(powers)


def learn(field, moments, k, matrix):
    r = moments.shape[1]
    matrix = matrix[:,:(k+1)*r]
    reduced, cols = echelon(field, matrix)
    free = [j for j in range(matrix.shape[1]) if j not in cols]
    kernel = np.zeros((len(free), matrix.shape[1]), dtype=np.uint16)
    kernel[np.arange(len(free)), free] = 1
    kernel[:,cols] = reduced[:,free].T
    # For each null vector P, the singleton satisfies P(0).phi(f)=sum_x P(z_x).phi(x).
    equations = kernel[:,:r].copy()
    if free:
        equations[:,0] ^= np.bitwise_xor.reduce(field.mul(kernel, moments[:k+1].reshape(-1)),axis=1)
    binary = [sum(int((int(a) >> b) & 1) << i for i,a in enumerate(row))
              for row in equations for b in range(16)]
    return reduced, pivots(binary)


def candidates(rows, d, max_free=2):
    if 0 in rows:
        return []
    free = [i for i in range(1,d+1) if i not in rows]
    if len(free) > max_free:
        return []
    encodings = []
    for choice in range(1 << len(free)):
        v = 1 + sum(((choice >> j) & 1) << i for j,i in enumerate(free))
        for i,row in sorted(rows.items()):
            if parity(row & v):
                v ^= 1 << i
        encodings.append(v >> 1)
    return encodings


def replay(field, n, p, omega, e, score, carry, radius, max_k):
    h = centered_roots(n,p,omega)
    width = (2*radius).bit_length()
    d = n*width
    records = []
    families = [("ordinary", list(range(max_k+1)), range(max_k+1)),
                ("Frobenius", [0]+[1 << i for i in range(16)], (0,1,2,3,4,5,16))]
    for name, exponents, orders in families:
        A, moments, transitions, H, matrix, point_count = transferred(
            n,p,omega,e,score,carry,radius,exponents,field)
        print(f"  {name}: {point_count} shifted field points, {transitions} viable digit transitions")
        for k in orders:
            reduced, rows = learn(field,moments,k,matrix)
            proposed = [decode(z,n,width,radius) for z in candidates(rows,d)]
            verified = [x for x in proposed if sum(a*a for a in x) == e
                        and sum((i+1)*a for i,a in enumerate(x)) == score
                        and sum(a*b for a,b in zip(x,h)) == p*carry]
            records.append((exponents[:k+1],reduced,rows,verified))
            print(f"    k={k}: interpolation rank={len(reduced)}/{(k+1)*(d+1)}, "
                  f"binary digit rank={len(rows)}/{d}, candidates tested={len(proposed)}, verified={verified}")

    if n == 8:
        k, confidence = 4, 40
        _, m, trans, _, matrix, count = transferred(n,p,omega,e,score,carry,radius,range(k+1),field,confidence)
        reduced, masked = learn(field,m,k,matrix)
        assert np.array_equal(records[k][1], reduced) and masked == records[k][2]
        print(f"  k={k} seeded PIT matched exact space, beta samples={len(matrix)}, "
              f"shifted field points={count}, viable transitions={trans}, "
              f"independent-randomness error bound <=2^-{confidence}")

    # Only now enumerate the designated score slice. For every y>0 it gives
    # the exact row (v_y,z_y v_y,...,z_y^k v_y); compare full RREFs over K.
    bins, hits, count = defaultdict(int), [], 0
    for x in words(n,e):
        if sum((i+1)*a for i,a in enumerate(x)) != score:
            continue
        y = abs(sum(a*b for a,b in zip(x,h))-p*carry)
        bins[y] ^= 1 | (encode(x,width,radius) << 1)
        if y == 0:
            hits.append(x)
        count += 1
    assert count == A and len(hits) == 1
    for exponents, reduced, rows, verified in records:
        direct = []
        for y,v in bins.items():
            if y == 0 or v == 0:
                continue
            z = field.exp[y % field.order] ^ field.exp[-y % field.order]
            base = np.array([(v >> i)&1 for i in range(d+1)],dtype=np.uint16)
            direct.append(np.concatenate([field.mul(base,field.exp[l*int(field.log[z]) % field.order])
                                          for l in exponents]))
        assert np.array_equal(echelon(field,np.asarray(direct))[0], reduced)
        assert all(not parity(row & (1 | (encode(hits[0],width,radius)<<1))) for row in rows.values())
    assert records[-1][-1] == hits and len(records[-1][2]) > len(records[0][2])
    print(f"  PASS both exact pointwise families at every listed k; A={A}, H<={H}")


if __name__ == "__main__":
    field = Field()
    print("n=4 p=73 omega=10 e=9 score=-3 carry=1")
    replay(field,4,73,10,9,-3,1,4,1)
    print("n=8 p=337 omega=191 e=6 score=-7 carry=1")
    replay(field,8,337,191,6,-7,1,2,5)
