"""Exact dyadic square readout, with complete small finite-ring checks.

Run: python3 experiments/dyadic_square_readout.py
Uses only Python's standard library. Given h=f^2 mod2^k, k>=4, recover
the two classes +/-f mod2^(k-2) when f is not in2R. Non-squares, and
squares having no such root, are rejected. There is only one branching
pi-adic bit; this is not an enumeration of the possible root tags.

The exhaustive loops are independent validation, not decoder inputs.
This script does not acquire the square h from a native lattice.
"""

import json
from itertools import product
from time import perf_counter


def mul(a, b):
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[(i + j) % n] += x * y * (1 if i + j < n else -1)
    return out


def minus(a, b):
    return [x - y for x, y in zip(a, b)]


def plus(a, b):
    return [x + y for x, y in zip(a, b)]


def divpi(a):
    """Integral division by pi=1-X in Z[X]/(X^n+1), if possible."""
    b0 = a[0] - sum(a[1:])
    if b0 % 2:
        return None
    out = [b0 // 2]
    for x in a[1:]:
        out.append(out[-1] + x)
    return out


def divpow(a, e):
    for _ in range(e):
        a = divpi(a)
        if a is None:
            return None
    return a


def readout(h, k):
    """Return all non-2-divisible root classes modulo2^(k-2)."""
    n = len(h)
    assert n >= 1 and not n & (n - 1) and k >= 4
    mod = 1 << k
    h = [x % mod for x in h]
    unit = list(h)
    v = 0
    while v < 2 * n:
        nxt = divpi(unit)
        if nxt is None:
            break
        unit = nxt
        v += 1
    if v == 2 * n or v % 2:
        return []
    t = v // 2
    K = n * k - 2 * t
    pi = [1] + [0] * (n - 1)
    if n == 1:
        pi[0] += 1
    else:
        pi[1] -= 1
    pp = [[1] + [0] * (n - 1)]
    for _ in range(K):
        pp.append(mul(pp[-1], pi))
    u = [0] * n
    # A new bit j<n first changes the square at pi^(2j).
    for j in range(n):
        res = minus(unit, mul(u, u))
        q = divpow(res, 2 * j)
        if q is None:
            return []
        if sum(q) % 2:
            u = plus(u, pp[j])
        if divpow(minus(unit, mul(u, u)), 2 * j + 2) is None:
            return []
    if divpow(minus(unit, mul(u, u)), 2 * n + 1) is None:
        return []
    tags = set()
    for bit in (0, 1):
        # At j=n the two leading terms cancel in residue field F2.
        z = plus(u, pp[n]) if bit else list(u)
        for j in range(n + 1, K - n):
            # Beyond n, the first change is linear, at pi^(n+j).
            q = divpow(minus(unit, mul(z, z)), n + j)
            if q is None:
                raise AssertionError("invalid branch")
            if sum(q) % 2:
                z = plus(z, pp[j])
            assert divpow(minus(unit, mul(z, z)), n + j + 1) is not None
        f = mul(pp[t], z)
        assert all(x % mod == 0 for x in minus(mul(f, f), h))
        tags.add(tuple(x % (1 << (k - 2)) for x in f))
    assert len(tags) == 2
    first = next(iter(tags))
    assert tuple(-x % (1 << (k - 2)) for x in first) in tags
    return sorted(tags)


def full(n, k):
    start = perf_counter()
    mod = 1 << k
    tagmod = 1 << (k - 2)
    expected = {}
    for f in product(range(mod), repeat=n):
        if all(x % 2 == 0 for x in f):
            continue
        h = tuple(x % mod for x in mul(f, f))
        expected.setdefault(h, set()).add(tuple(x % tagmod for x in f))
    assert all(len(x) == 2 for x in expected.values())
    tested = 0
    for h in product(range(mod), repeat=n):
        got = set(readout(h, k))
        assert got == expected.get(h, set()), (n, k, h, got, expected.get(h))
        tested += 1
    predicted = (1 << (n * (k - 3))) * ((1 << (2 * n)) - 1) // 3
    assert len(expected) == predicted
    return {
        "degree": n,
        "k": k,
        "all_targets_checked": tested,
        "targets_with_non_2_divisible_roots": len(expected),
        "classes_per_accepted_target": 2,
        "seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    print(
        json.dumps([full(n, k) for n, k in ((1, 4), (2, 4), (2, 5), (4, 4))], indent=2)
    )
