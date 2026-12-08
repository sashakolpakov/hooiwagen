"""Exhaust the even nonzero coefficient tags through squared weight six at n=8.

Check all eight odd evaluations over a split and a reciprocal prime. For every
start and every nonzero step, test when an entire Vandermonde run vanishes.
The finite checks do not assume the asymptotic norm guard holds.
"""

from collections import Counter
from functools import cache
from math import comb, gcd, isqrt


def even_tags(n, cap):
    def visit(prefix, budget):
        if len(prefix) == n:
            if budget < cap and sum(prefix) % 2 == 0:
                yield prefix
            return
        bound = isqrt(budget)
        for value in range(-bound, bound + 1):
            yield from visit(prefix + (value,), budget - value * value)

    yield from visit((), cap)


def square_mod_negacyclic(values):
    n = len(values)
    result = [0] * n
    for i, a in enumerate(values):
        for j, b in enumerate(values):
            sign = 1 if i + j < n else -1
            result[(i + j) % n] += sign * a * b
    return result


@cache
def cyclotomic_norm(values):
    if len(values) == 1:
        return values[0]
    even_square = square_mod_negacyclic(values[::2])
    odd_square = square_mod_negacyclic(values[1::2])
    times_z = [-odd_square[-1]] + odd_square[:-1]
    return cyclotomic_norm(tuple(u - v for u, v in zip(even_square, times_z)))


def roots_of_unity(n, p):
    # For p=17 use its prime field. For p=31 use i^2=-1 in F_p[i].
    split = p % (2 * n) == 1
    assert split or (p % (2 * n) == 2 * n - 1 and p % 4 == 3)
    for real in range(p):
        for imag in range(1 if split else p):
            powers = [(1, 0)]
            for _ in range(2 * n):
                a, b = powers[-1]
                powers.append(((real*a-imag*b) % p, (imag*a+real*b) % p))
            if powers[n] == (p-1, 0) and powers[-1] == (1, 0):
                if not split:
                    assert (real*real+imag*imag) % p == 1
                return powers[:-1]
    raise AssertionError("missing primitive root")


def check(n, p):
    powers = roots_of_unity(n, p)
    zeros_hist = Counter()
    prefix_hist = Counter()
    tally = Counter()
    valuation_groups = sorted({gcd(h, n) for h in range(1, n)})
    for tag in even_tags(n, 6):
        weight = sum(abs(c) for c in tag)
        values = []
        for j in range(n):
            real = sum(c * powers[((2*j+1)*b) % (2*n)][0] for b, c in enumerate(tag))
            imag = sum(c * powers[((2*j+1)*b) % (2*n)][1] for b, c in enumerate(tag))
            values.append((real % p, imag % p))
        is_zero = [v == (0, 0) for v in values]
        zeros_hist[sum(is_zero)] += 1
        prefix_hist[sum(is_zero[:n//2])] += 1
        for g in valuation_groups:
            stride = n // g
            groups = [(b, tag[b::stride]) for b in range(stride) if any(tag[b::stride])]
            guarded = p > weight**g
            for j in range(n):
                vanish = []
                for b, coeffs in groups:
                    norm = cyclotomic_norm(coeffs)
                    assert 0 < abs(norm) <= sum(map(abs, coeffs))**g
                    # The omitted outer unit omega^((2j+1)b) does not affect vanishing.
                    exps = [((2*j+1)*stride*q) % (2*n) for q in range(g)]
                    real = sum(c * powers[e][0] for c, e in zip(coeffs, exps))
                    imag = sum(c * powers[e][1] for c, e in zip(coeffs, exps))
                    vanishes = real % p == 0 and imag % p == 0
                    assert not vanishes or norm % p == 0
                    vanish.append(vanishes)
                    tally["groups"] += 1
                    tally["zero_groups"] += int(vanishes)
                for h in range(1, n):
                    if gcd(n, h) != g:
                        continue
                    length = len(groups)
                    run_zero = all(is_zero[(j + t*h) % n] for t in range(length))
                    assert run_zero == all(vanish)
                    assert not (guarded and run_zero)
                    tally["runs"] += 1
                    tally["guarded_runs"] += int(guarded)
                    tally["zero_runs"] += int(run_zero)
    expected = sum(2**k * comb(n, k) for k in (2, 4, 6)) + 2*n*(1+4*comb(n-1, 2))
    assert sum(zeros_hist.values()) == expected
    assert tally["runs"] == n*(n-1)*sum(zeros_hist.values())
    return powers[1], dict(sorted(zeros_hist.items())), dict(sorted(prefix_hist.items())), dict(sorted(tally.items()))


if __name__ == "__main__":
    for p in (17, 31):
        print(f"n=8 p={p} root, zero-count histogram (8 checks), zero-count histogram (first 4), totals")
        print(check(8, p))

    # The exhaustive reciprocal panel at n=8 has no zeros. This separate
    # example, found by the same lexicographic search through n=16 tags,
    # supplies an actual reciprocal zero without claiming a second census.
    n, p = 16, 31
    tag = (-1, -1, -1, 0, -1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0)
    powers = roots_of_unity(n, p)
    zero_j = []
    for j in range(n):
        values = [powers[((2*j+1)*b) % (2*n)] for b in range(n)]
        if all(sum(c*v[i] for c, v in zip(tag, values)) % p == 0 for i in (0, 1)):
            zero_j.append(j)
    assert 0 in zero_j and n-1 in zero_j
    print(f"additional single tag n={n} p={p} weight=6 root={powers[1]} zero_indices={zero_j}")
