"""Enumerate all symmetric slope perturbations and norm-two graphs at degrees 8 and 16."""

from collections import Counter
from itertools import combinations, product
from math import comb


def rotate(v):
    return [-v[-1] % 4] + v[:-1]


def cyclic_shifts(v):
    out = []
    for _ in v:
        out.append(v)
        v = rotate(v)
    return out


def convolution(a, b):
    rotations = cyclic_shifts(a)
    return [sum(c*row[i] for c, row in zip(b, rotations)) % 4 for i in range(len(a))]


def packed(v):
    # A hexadecimal digit can add four residues modulo four without carries.
    return sum((x % 4) << (4*i) for i, x in enumerate(v))


def patterns(n):
    for i in range(n):
        yield 4, (2*n + i,)
    for k in range(1, 5):
        for positions in combinations(range(n), k):
            for signs in product((0, 1), repeat=k-1):
                # Simultaneous negation preserves the nearest squared length.
                yield k, (positions[0],) + tuple(i+n*s for i, s in zip(positions[1:], signs))


def first_root(f, tests):
    n = len(f)
    lo_sites = sum(1 << (4*i) for i in range(n))
    shifts = cyclic_shifts(f)
    terms = ([packed(v) for v in shifts] +
             [packed([-x for x in v]) for v in shifts] +
             [packed([2*x for x in v]) for v in shifts])
    for cost, pattern in tests:
        y = sum(terms[i] for i in pattern)
        low = y & lo_sites
        twos = (y >> 1) & lo_sites & ~low
        min_cost = low.bit_count() + 4*twos.bit_count()
        if cost + min_cost <= 8:
            assert cost + min_cost == 8
            return True
    return False


def valuation(binary):
    word = sum(x << j for j, x in enumerate(binary))
    if word == 0:
        return len(binary)
    degree = len(binary)-1
    val = 0
    while word.bit_count() % 2 == 0:
        quotient = 0
        rem = word
        for j in range(degree-1, -1, -1):
            if rem & (1 << (j+1)):
                quotient ^= 1 << j
                rem ^= 3 << j
        assert rem == 0
        word = quotient
        degree -= 1
        val += 1
    return val


def check(n):
    m = n // 2
    g = [0]*n
    for i, c in enumerate((1, 1, -1, 2)):
        g[i*n//4] = c % 4
    tests = list(patterns(n))
    roots, distinct, tails = 0, set(), Counter()
    for bits in product((0, 1), repeat=m):
        a = list(bits) + [0] + list(reversed(bits[1:]))
        multiplier = [2*x for x in a]
        multiplier[0] += 1
        f = convolution(g, multiplier)
        distinct.add(tuple(f))
        assert sum(x*x for x in f) % 8 == 7
        fbar = [f[0]] + [-x % 4 for x in reversed(f[1:])]
        assert convolution(f, fbar) == [3] + [0]*(n-1)
        assert all(f[j] % 2 == 0 for j in range(1, n, 2))
        # h is the actual half of the odd slice of f modulo two.
        t = valuation([f[j]//2 for j in range(1, n, 2)])
        tails[t] += 1
        roots += first_root(f, tests)
    assert len(distinct) == 2**m
    expected = {2*j+1: 2**(m-j-1) for j in range(m//2)}
    expected[m] = 2**(m//2)
    assert tails == expected
    # Exchange (x,y) -> (bar y, -bar x) gives symmetry of the two stream costs.
    # Thus checking all nonzero x of squared length <=4 and its nearest y
    # detects all roots. Pure words first occur at squared length 4.
    print(f"n={n}: {len(distinct)} slopes; {roots} rootful, {len(distinct)-roots} rootless; "
          f"{len(tests):,} sign-normalized track candidates; valuations {dict(sorted(tails.items()))}")
    assert len(tests) == n + sum(2**(k-1)*comb(n, k) for k in range(1, 5))


if __name__ == "__main__":
    for n in (8, 16):
        check(n)
