"""Build low-to-high numerical score tensors over a finite field and count an exact target.

All grades up to the requested bound share the terminal axis. No local or global
histogram is expanded in constructing the tensor. An integer count can be
obtained from enough independently run small primes.
"""

from dataclasses import dataclass
from itertools import product
from functools import lru_cache
from math import isqrt, prod
import numpy as np


@lru_cache(maxsize=128)
def validate_prime(p):
    # A panel of small CRT characteristics keeps all modular products exact.
    if not 2 <= p <= 65521 or any(p % i == 0 for i in range(2, isqrt(p) + 1)):
        raise ValueError("a prime characteristic from 2 through 65521 is required")


def check_inner(p, size):
    validate_prime(p)
    if (size + 1) * (p - 1) ** 2 >= 2 ** 62:
        raise OverflowError("modular inner product exceeds signed 64-bit workspace")


@dataclass
class Train:
    cores: list
    terminal: np.ndarray

    def ranks(self):
        return [1] + [c[0].shape[1] for c in self.cores]

    def counts(self, target, modulus):
        if target < 0 or target >= 1 << len(self.cores):
            return np.zeros(self.terminal.shape[1], dtype=np.int64)
        row = np.ones((1,), dtype=np.int64)
        for j, core in enumerate(self.cores):
            row = row @ core[(target >> j) & 1] % modulus
        return row @ self.terminal % modulus


def row_factor(matrix, p):
    """Return C,R with matrix=C@R mod p and R reduced, including rank zero."""
    check_inner(p, max(matrix.shape))
    work = matrix.copy() % p
    pivots = []
    for j in range(work.shape[1]):
        k = len(pivots)
        ind = np.flatnonzero(work[k:, j])
        if not len(ind):
            continue
        z = k + int(ind[0])
        work[[k, z]] = work[[z, k]]
        work[k] = work[k] * pow(int(work[k, j]), -1, p) % p
        multiplier = work[:, j].copy()
        multiplier[k] = 0
        work = (work - multiplier[:, None] * work[k]) % p
        pivots.append(j)
        if len(pivots) == work.shape[0]:
            break
    return matrix[:, pivots].copy(), work[:len(pivots)]


def minimize(train, p):
    cores = list(train.cores)
    terminal = train.terminal
    for j, (a, b) in enumerate(cores):
        coeff, basis = row_factor(np.vstack([a, b]), p)
        cores[j] = (coeff[:len(a)], coeff[len(a):])
        if j + 1 < len(cores):
            cores[j + 1] = tuple(basis @ m % p for m in cores[j + 1])
        else:
            terminal = basis @ terminal % p
    coeff, basis = row_factor(terminal.T, p)
    terminal = coeff.T
    cores[-1] = tuple(m @ basis.T % p for m in cores[-1])
    for j in reversed(range(1, len(cores))):
        a, b = cores[j]
        coeff, basis = row_factor(np.hstack([a, b]).T, p)
        k = a.shape[1]
        cores[j] = (coeff[:k].T, coeff[k:].T)
        cores[j - 1] = tuple(m @ basis.T % p for m in cores[j - 1])
    return Train(cores, terminal)


def leaf(w, B, bits, modulus):
    if B < 0 or bits < 1:
        raise ValueError("nonnegative grade and positive numerical width required")
    radius = isqrt(B)
    if 2 * abs(w) * radius >= 1 << bits:
        raise ValueError("shifted leaf scores exceed the numerical width")
    digits = list(range(-radius, radius + 1))
    vals = [w * d + abs(w) * radius for d in digits]
    cores = []
    for j in range(bits):
        one = np.array([(x >> j) & 1 for x in vals], dtype=np.int64)
        cores.append(tuple(v[None, :] if j == 0 else np.diag(v) for v in (1 - one, one)))
    terminal = np.zeros((len(digits), B + 1), dtype=np.int64)
    for i, d in enumerate(digits):
        terminal[i, d * d] = 1
    return minimize(Train(cores, terminal), modulus)


def sum_pair(left, right, p, raw_cap):
    bits = len(left.cores)
    cores = []
    for j, (ls, rs) in enumerate(zip(left.cores, right.cores)):
        start = 1 if j == 0 else 2
        end = 1 if j + 1 == bits else 2
        d0 = ls[0].shape[0] * rs[0].shape[0]
        d1 = ls[0].shape[1] * rs[0].shape[1]
        if max(start * d0, end * d1) > raw_cap:
            raise OverflowError("raw numerical bond cap")
        combined = [np.zeros((start * d0, end * d1), dtype=np.int64) for _ in (0, 1)]
        for u, v in product((0, 1), repeat=2):
            tile = np.kron(ls[u], rs[v])
            for c in range(start):
                out, digit = divmod(u + v + c, 2)
                if out < end:
                    block = combined[digit][c * d0:(c + 1)*d0, out*d1:(out+1)*d1]
                    block[:] = (block + tile) % p
        cores.append(tuple(combined))
    B = left.terminal.shape[1] - 1
    terminal = np.zeros((left.terminal.shape[0], right.terminal.shape[0], B + 1), dtype=np.int64)
    for a in range(B + 1):
        for b in range(B + 1 - a):
            term = np.outer(left.terminal[:, a], right.terminal[:, b])
            terminal[:, :, a + b] = (terminal[:, :, a + b] + term) % p
    return minimize(Train(cores, terminal.reshape((-1, B + 1))), p)


def joint(frontier, target, p, peak_cap):
    """Simultaneous score equality. Updating one axis avoids 2**m digit tuples."""
    if not frontier:
        raise ValueError("a nonempty frontier is required")
    bits = len(frontier[0].cores)
    B = frontier[0].terminal.shape[1] - 1
    m = len(frontier)
    if any(len(v.cores) != bits or v.terminal.shape[1] != B + 1 for v in frontier):
        raise ValueError("all frontier channels must share bit width and grade cap")
    check_inner(p, max(B + 1, max(max(v.ranks()) for v in frontier)))
    if not 0 <= target < m * (1 << bits):
        return np.zeros(B + 1, dtype=np.int64)
    carry = {0: np.ones(1, dtype=np.int64)}
    for j in range(bits):
        ranks = [(v.cores[j][0].shape[0], v.cores[j][0].shape[1]) for v in frontier]
        if max(prod(a for a, b in ranks), prod(b for a, b in ranks)) > peak_cap:
            raise OverflowError("joint numerical bond cap")
        order = sorted(range(m), key=lambda i: ranks[i][1] > ranks[i][0])
        dims = [a for a, b in ranks]
        for i in order:
            nxt = {}
            left, right = prod(dims[:i]), prod(dims[i + 1:])
            for c, state in carry.items():
                for d in (0, 1):
                    matrix = frontier[i].cores[j][d]
                    temporary = state.reshape(left, dims[i], right).transpose(0, 2, 1)
                    value = (temporary @ matrix % p).transpose(0, 2, 1).reshape(-1)
                    key = c + d
                    nxt[key] = (nxt[key] + value) % p if key in nxt else value
            dims[i] = ranks[i][1]
            carry = nxt
        digit = (target >> j) & 1
        carry = {key // 2: value for key, value in carry.items() if key % 2 == digit}
    state = carry.get(target >> bits)
    if state is None:
        return np.zeros(B + 1, dtype=np.int64)
    # Terminal grade polynomials are multiplied as the numerical bonds close.
    state = state.reshape(-1, 1)
    for i in reversed(range(m)):
        old_size = state.shape[-1]
        arr = state.reshape(-1, frontier[i].terminal.shape[0], old_size)
        out = np.zeros((arr.shape[0], B + 1), dtype=np.int64)
        for a in range(old_size):
            out[:, a:] = (out[:, a:] + arr[:, :, a] @ frontier[i].terminal[:, :B + 1 - a]) % p
        state = out
    return state[0]


def conductor_nodes(weights, B, bits, modulus, raw_cap):
    if not weights or B < 0 or bits < 1 or raw_cap < 1:
        raise ValueError("positive size and resource cap required")
    if 2 * sum(map(abs, weights)) * isqrt(B) >= 1 << bits:
        raise ValueError("shifted sum may wrap the numerical score width")
    nodes = {}
    def visit(indices):
        if len(indices) == 1:
            train = leaf(weights[indices[0]], B, bits, modulus)
        else:
            left = visit(indices[::2])
            right = visit(indices[1::2])
            train = sum_pair(left, right, modulus, raw_cap)
        nodes[indices] = train
        return train
    visit(tuple(range(len(weights))))
    return nodes


def pair_prefix(left, right, target, cutoff, p):
    """Joint count mod p for all grade pairs, with left numerical score <= cutoff."""
    bits = len(left.cores)
    grades = left.terminal.shape[1]
    if cutoff < 0 or target < 0:
        return np.zeros((grades, grades), dtype=np.int64)
    cutoff = min(cutoff, (1 << bits) - 1)
    states = {(0, 0): np.ones((1, 1), dtype=np.int64)}
    for j, (a, b) in enumerate(zip(left.cores, right.cores)):
        nxt = {}
        d, threshold_bit = (target >> j) & 1, (cutoff >> j) & 1
        for (c, comparison), values in states.items():
            for u, v in product((0, 1), repeat=2):
                carry_out, this_bit = divmod(c + u + v, 2)
                if d != this_bit:
                    continue
                new_comparison = comparison if u == threshold_bit else u - threshold_bit
                key = (carry_out, new_comparison)
                tile = (a[u].T @ values % p) @ b[v] % p
                nxt[key] = (nxt[key] + tile) % p if key in nxt else tile
        states = nxt
    out = np.zeros((grades, grades), dtype=np.int64)
    for (carry, comparison), values in states.items():
        if carry == target >> bits and comparison <= 0:
            out = (out + (left.terminal.T @ values % p) @ right.terminal) % p
    return out


def recover(nodes, weights, B, target, e, modulus, bits, root=None):
    """Nonzero modular mass suffices. Choose a nonzero-mass child interval at each step."""
    indices = tuple(range(len(weights))) if root is None else root
    radius, max_score = isqrt(B), (1 << bits) - 1
    word = [0] * len(weights)

    def descend(sites, z, grade):
        if len(sites) == 1:
            i = sites[0]
            x = isqrt(grade)
            word[i] = next(d for d in (-x, x) if d * d == grade
                           and weights[i] * d + abs(weights[i]) * radius == z)
            return
        even, odd = sites[::2], sites[1::2]
        left, right = nodes[even], nodes[odd]
        totals = pair_prefix(left, right, z, max_score, modulus)
        a = next(a for a in range(grade + 1) if totals[a, grade - a] % modulus)
        b = grade - a
        lo, hi, prior = 0, max_score, 0
        while lo < hi:
            mid = (lo + hi) // 2
            value = int(pair_prefix(left, right, z, mid, modulus)[a, b])
            if (value - prior) % modulus:
                hi = mid
            else:
                lo = mid + 1
                prior = value
        descend(even, lo, a)
        descend(odd, z - lo, b)

    descend(indices, target, e)
    assert sum(x*x for x in word) == e
    assert sum(weights[i] * word[i] + abs(weights[i]) * radius for i in indices) == target
    return tuple(word)


def crt(values, moduli):
    total, step = 0, 1
    for v, m in zip(values, moduli):
        total += step * ((int(v) - total) * pow(step, -1, m) % m)
        step *= m
    return total


def audit():
    from collections import Counter
    from random import Random
    from native_coarse_interval import brute_words
    from unittest import TestCase

    checks = TestCase()
    with checks.assertRaises(ValueError):
        leaf(1, 1, 2, 15)
    with checks.assertRaises(ValueError):
        conductor_nodes([5, 2], 3, 1, 101, 100)
    with checks.assertRaises(OverflowError):
        conductor_nodes([1, 1], 2, 3, 101, 1)
    with checks.assertRaises(OverflowError):
        check_inner(65521, 2 ** 32)

    rng = Random(199)
    for _ in range(25):
        n = rng.randrange(1, 7)
        B = rng.randrange(1, 5)
        w = [rng.randrange(-7, 8) for _ in range(n)]
        off = sum(map(abs, w)) * isqrt(B)
        L = max(1, (2 * off).bit_length())
        root = tuple(range(n))
        nodes = conductor_nodes(w, B, L, 13, 1000)
        for e in range(B + 1):
            direct = Counter(off + sum(a*b for a,b in zip(w, x)) for x in brute_words(n, e, True))
            for z in range(2 * off + 1):
                assert nodes[root].counts(z,13)[e] == direct[z] % 13
            if direct:
                z = next(iter(direct))
                if direct[z] % 13:
                    recover(nodes, w, B, z, e, 13, L)
        if n > 1:
            frontier = [nodes[root[::2]], nodes[root[1::2]]]
            z = rng.randrange(2 * off + 1)
            assert np.array_equal(joint(frontier,z,13,1000), nodes[root].counts(z,13))

    # More than two axes at once, including enough unit ranks to exceed
    # NumPy's maximum array rank when represented with one dimension per axis.
    zero = leaf(0, 1, 2, 101)
    assert joint([zero] * 67, 0, 101, 1).tolist() == [1, 134 % 101]
    w3, B3 = [1, -3, 5, 2], 3
    offset3 = sum(map(abs,w3)) * isqrt(B3)
    bits3 = (2 * offset3).bit_length()
    nodes3 = conductor_nodes(w3,B3,bits3,13,200)
    frontier3 = [nodes3[(0,2)],nodes3[(1,)],nodes3[(3,)]]
    with checks.assertRaises(OverflowError):
        joint(frontier3, offset3, 13, 1)
    for z in range(2 * offset3 + 1):
        assert np.array_equal(joint(frontier3,z,13,300),
                              nodes3[tuple(range(4))].counts(z,13))

    n, p, omega, B = 16, 65537, 2, 5
    w = [(pow(omega,i,p)+p//2)%p-p//2 for i in range(n)]
    offset = isqrt(B) * sum(map(abs,w))
    bits = (2 * offset).bit_length()
    cap = 400
    root = tuple(range(n))
    moduli = (101,103,107,109)
    # Counting all words via a one-variable energy DP certifies the CRT bound.
    domain = [1] + [0] * B
    for _ in range(n):
        domain = [sum(domain[e-x*x] for x in range(-isqrt(e),isqrt(e)+1)) for e in range(B+1)]
    assert prod(moduli) > sum(domain)
    spectra, peaks, word = [], [], None
    for ell in moduli:
        nodes = conductor_nodes(w, B, bits, ell, cap)
        spectra.append(np.zeros(B + 1,dtype=np.int64))
        peaks.append(max(max(v.ranks()) for v in nodes.values()))
        for y in range(-max(map(abs,w))*B//p-1,max(map(abs,w))*B//p+1):
            target = offset + y * p
            if not 0 <= target < 1 << bits:
                continue
            values = nodes[root].counts(target,ell)
            assert np.array_equal(joint([nodes[root[::2]],nodes[root[1::2]]],target,ell,cap),
                                  values)
            spectra[-1] = (spectra[-1] + values) % ell
            if values[B] and word is None:
                word = recover(nodes,w,B,target,B,ell,bits)
    exact = [crt([spec[e] for spec in spectra],moduli) for e in range(B+1)]
    assert exact == [1,0,0,0,0,32]
    assert word is not None and sum(x*y for x,y in zip(word,w)) % p == 0
    # For an actual parent target compare the clipped count profile on the
    # even child's grade four, using the odd child's exterior interval and stride.
    from math import gcd
    outside_scores = [sum(c*d for c,d in zip(w[1::2],x)) for x in brute_words(8,1,True)]
    low, high = min(outside_scores), max(outside_scores)
    stride = gcd(*(s-low for s in outside_scores))
    local = Counter(sum(c*d for c,d in zip(w[::2],x)) for x in brute_words(8,4,True))
    sparse = {(y+low)//stride:v for y,v in local.items() if -high <= y <= -low
              and (y+low) % stride == 0}
    actual_keys = len(sparse)
    knot_sizes = []
    for _ in range(8):
        keys = set(sparse) | {i+1 for i in sparse}
        sparse = {i: sparse.get(i,0)-sparse.get(i-1,0) for i in keys
                  if sparse.get(i,0) != sparse.get(i-1,0)}
        knot_sizes.append(len(sparse))
    assert actual_keys == 576 and min(knot_sizes) == 1152 and max(peaks) == 13
    print("clipped even grade 4", actual_keys, "distinct raw keys, least knots",
          min(knot_sizes), "at orders 1..8")
    print("native",n,p,omega,"grade counts", exact, "raw bits",bits,"bond peaks",peaks,
          "domain",sum(domain),"witness",word)
    print("25 exhaustive numerical tensor comparisons, joined targets and modular witness checks passed")


if __name__ == '__main__':
    audit()
