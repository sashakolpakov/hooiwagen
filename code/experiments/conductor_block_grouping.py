#!/usr/bin/env python3
"""Exact grouped conductor cut for q(y)=||(2+zeta)y||^2.

Run: python3 experiments/conductor_block_grouping.py
Standard library only.  Consecutive blocks of length k=1,2,4 give the
low/high halves after restriction to the basis 1,zeta,...,zeta^(k-1)
and a conductor split over Q(zeta^(2k)).  This is one structured family,
not a recognition theorem or a uniform SVP algorithm for other inputs.

For a general base module U the same argument is exact: the four-row
lower metric has minimum 3*mu(U), and the pure metric has minimum
5*mu(U).  Thus the eight-block scalar extension reduces to one base
SVP call.  The tests below use the integer coefficient base.
"""

from itertools import product
from math import isqrt
from random import Random
from time import perf_counter


def norm(v):
    return sum(x*x for x in v)


def shift(v, steps=1):
    result = tuple(v)
    for _ in range(steps % (2*len(v))):
        result = (-result[-1],) + result[:-1]
    return result


def original(v):
    return norm(tuple(2*a+b for a, b in zip(v, shift(v))))


def edge_form(v):
    return norm(v) + 2*norm(tuple(a+b for a, b in zip(v, shift(v))))


def lower_block(c):
    return norm(c) + 2*sum((a+b)**2 for a, b in zip(c, c[1:]))


def pure_block(c):
    # At k=1 the same endpoint occurs twice, representing two distinct edges.
    return lower_block(c) + 2*(c[0]**2+c[-1]**2)


def split(v, k):
    assert len(v) % (2*k) == 0
    blocks = [tuple(v[j:j+k]) for j in range(0, len(v), k)]
    low = sum(lower_block(c) for c in blocks[::2])
    high = sum(lower_block(c) for c in blocks[1::2])
    # Every internal boundary is a PLUS edge; the negacyclic wrap is MINUS.
    deleted = 2*((v[0]-v[-1])**2 + sum(
        (v[j-1]+v[j])**2 for j in range(k, len(v), k)))
    return blocks, low, high, deleted


def nonzero_halves(blocks):
    return (any(any(c) for c in blocks[::2]),
            any(any(c) for c in blocks[1::2]))


def verify_word(v, k):
    blocks, low, high, deleted = split(v, k)
    assert original(v) == edge_form(v) == low+high+deleted
    assert deleted >= 0
    # The actual lower scalar action preserves each half's metric, including wrap.
    _, shifted_low, shifted_high, _ = split(shift(v, 2*k), k)
    assert (low, high) == (shifted_low, shifted_high)
    active_low, active_high = nonzero_halves(blocks)
    d = min(k, 3)
    if active_low:
        assert low >= d
    if active_high:
        assert high >= d
    if not (active_low and active_high):
        assert original(v) == sum(pure_block(c) for c in blocks)
    if k == 4 and 0 < original(v) <= 5:
        assert not (active_low and active_high)  # 5 < 2*d_4 = 6


def exact_block_minima(k):
    # Lower endpoint units give cap<=3, hence every eligible coefficient is ±1/0.
    lower_values = [(lower_block(c), c) for c in product((-1, 0, 1), repeat=k)
                    if any(c)]
    d = min(value for value, _ in lower_values)
    assert d == min(k, 3)
    # The pure unit gives cap5, and pure_block>=||c||².  This entire box therefore
    # contains every vector that could improve/tie it, not a heuristic sample.
    radius = isqrt(5)
    pure_values = [(pure_block(c), c) for c in product(range(-radius, radius+1), repeat=k)
                   if any(c)]
    minimum = min(value for value, _ in pure_values)
    shell = {c for value, c in pure_values if value == minimum}
    expected = {tuple(sign if j == i else 0 for j in range(k))
                for i in range(k) for sign in (-1, 1)}
    assert minimum == 5 and shell == expected
    assert all(pure_block(c) == 5*norm(c)+4*sum(a*b for a, b in zip(c, c[1:]))
               for _, c in pure_values)
    return d, minimum, len(shell)


def check_wrap(n):
    first = tuple(int(i == 0) for i in range(n))
    last = tuple(int(i == n-1) for i in range(n))
    second = tuple(int(i == 1) for i in range(n))
    add = lambda a, b: tuple(x+y for x, y in zip(a, b))
    subtract = lambda a, b: tuple(x-y for x, y in zip(a, b))
    assert original(add(first, last)) == 6
    assert original(subtract(first, last)) == 14
    assert original(subtract(first, second)) == 6
    assert original(add(first, second)) == 14


def main():
    started = perf_counter()
    block_results = {k: exact_block_minima(k) for k in (1, 2, 4)}
    tested = 0
    # Exhaust the tiny coefficient cube; the unbounded minimum claim also follows
    # from q=||y||²+2||(1+zeta)y||²: the second norm is positive and even.
    n = 8
    minima = set()
    for v in product((-1, 0, 1), repeat=n):
        for k in (1, 2, 4):
            verify_word(v, k)
            tested += 1
        if any(v):
            assert original(v) >= 5
            if original(v) == 5:
                minima.add(v)
    expected = {tuple(sign if j == i else 0 for j in range(n))
                for i in range(n) for sign in (-1, 1)}
    assert minima == expected
    rng = Random(20261202)
    for n in (8, 16, 32, 64):
        check_wrap(n)
        samples = [tuple(rng.randrange(-3, 4) for _ in range(n)) for _ in range(20)]
        samples += [(1,)*n, tuple((-1)**i for i in range(n))]
        for v in samples:
            for k in (1, 2, 4):
                verify_word(v, k)
                tested += 1
        # Original witness from the fixed four-dimensional pure-block solve.
        y = (1,) + (0,)*(n-1)
        assert original(y) == 5 and norm(tuple(2*a+b for a, b in zip(y, shift(y)))) == 5
    print("PASS: block k -> (lower minimum, pure minimum, pure signed minima):", block_results)
    print(f"{tested} exact block/wrap identities; complete n8 cube has16 minima. "
          "At k4, 5<2*3 forces purity and the exact4D pure block returns5.")
    print(f"Scope: structured (2+zeta) family; n16/32/64 use deterministic samples, "
          f"not exhaustive shells. seconds={perf_counter()-started:.2f}")


if __name__ == "__main__":
    main()
