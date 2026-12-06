"""Check the signed-gap transport, the quarter-cost transfer and parity ranks."""

from collections import Counter
from itertools import combinations_with_replacement
from math import gcd, isqrt


def energy(word):
    return sum(v * v for v in word)


def fold(word):
    n = len(word) // 2
    return tuple(v - w for v, w in zip(word[:n], word[n:]))


def shift(word, step):
    n = len(word)
    return tuple((-1) ** ((j - step) // n % 2) * word[(j - step) % n] for j in range(n))


def subtract(x, y):
    return tuple(a - b for a, b in zip(x, y))


def check_transport(n, sites, stride, step):
    period, size = 2 * n, len(sites)
    extended = sites + tuple(v + period for v in sites)
    slack = [extended[i + stride] - x - step for i, x in enumerate(sites)]
    assert min(slack) >= 0
    C = stride * period - size * step
    assert sum(slack) == C
    counts = Counter(sites)
    intervals = [0] * period
    extra = [0] * period
    first_atoms = [0] * period
    for x, c in zip(sites, slack):
        for j in range(c):
            key = (x + step + j) % period
            intervals[key] += 1
            if j:
                extra[key] += 1
            else:
                first_atoms[key] += 1
    # Independently form the count in an actual cyclic D-site window.
    windows = [
        stride - sum((j - x) % period < step for x in sites) for j in range(period)
    ]
    assert windows == intervals
    f = fold(tuple(counts[j] for j in range(period)))
    d = subtract(f, shift(f, step))
    g = fold(intervals)
    assert d == subtract(shift(g, 1), g)
    assert any(g) and sum(map(abs, g)) <= C and energy(g) <= stride * C
    if len(counts) == size:
        occupied = set(sites)
        moved = {(x + step) % period for x in sites}
        b = len(occupied - moved)
        a = len(occupied & {(x + n) % period for x in moved})
        w = tuple(y if abs(y) == 1 else 0 for y in d)
        u = tuple((y - v) // 2 for y, v in zip(d, w))
        s = sum(map(abs, w))
        assert s == 2 * (b - a) and energy(d) == 4 * b - s
        assert energy(u) == a and len(occupied) == energy(f)
        assert all(x * y == 0 for x, y in zip(u, w))
        A = sum(extra)
        assert A <= C - b and max(extra) ** 2 <= A
        assert max(first_atoms) <= 1 and sum(first_atoms) == C - A
        assert energy(g) <= C + A * (1 + isqrt(A))
        if energy(d) >= size:
            H = (4 * C - size - s) // 4
            assert 0 <= A <= H
            assert energy(g) <= C + H * (1 + isqrt(H))
    return d, g


def check_multisets(n, cap):
    words = tests = repeated = 0
    for size in range(2, cap + 1):
        for sites in combinations_with_replacement(range(2 * n), size):
            occupied = set(sites)
            if any((j + n) % (2 * n) in occupied for j in sites):
                continue
            words += 1
            extended = sites + tuple(j + 2 * n for j in sites)
            for stride in range(1, size):
                end = min(extended[i + stride] - j for i, j in enumerate(sites))
                for step in range(1, min(2 * n - 1, end) + 1):
                    check_transport(n, sites, stride, step)
                    tests += 1
                    repeated += int(len(occupied) != size)
    print(
        f"  degree {n}, L1 through {cap}: {words} signed multisets, "
        f"{tests} gap tests, {repeated} with repeated sites"
    )


def check_unconditioned_windows(n):
    from itertools import combinations
    from math import comb

    trials = 0
    for size in range(1, n + 1):
        for sites in combinations(range(2 * n), size):
            support = set(sites)
            if any((x + n) % (2 * n) in support for x in sites):
                continue
            for step in range(2, 2 * n):
                visits = [
                    sum((j - x) % (2 * n) < step for x in support) for j in range(2 * n)
                ]
                for stride in range(1, min(step, size)):
                    h = [stride - z for z in visits]
                    deficit = sum(max(0, -v) for v in h)
                    slack = stride * 2 * n - size * step
                    assert (
                        energy(fold(h))
                        <= stride * slack + (step + 2 * stride) * deficit
                    )
                    incidences = sum(comb(z, stride + 1) for z in visits if z > stride)
                    assert incidences >= deficit
                    ordered = tuple(sorted(support))
                    extended = ordered + tuple(v + 2 * n for v in ordered)
                    gaps = [
                        extended[i + stride] - x - step for i, x in enumerate(ordered)
                    ]
                    positive = sum(c > 0 for c in gaps)
                    extra = sum(max(0, c - 1) for c in gaps)
                    assert sum(max(0, -c) for c in gaps) == deficit
                    assert extra == slack + deficit - positive
                    residual = extra + deficit
                    assert energy(fold(h)) <= positive + 2 * residual + residual * (
                        isqrt(extra) + isqrt(deficit)
                    )
                    trials += 1
    print(f"  degree {n}, {trials} unconditioned signed-window bounds")


def parity_ranks(n):
    mask = (1 << n) - 1
    for step in range(1, 2 * n):
        j = step % n
        image = {x ^ (((x << j) | (x >> (n - j))) & mask) for x in range(1 << n)}
        assert len(image) == 1 << (n - gcd(n, step))


def main():
    check_unconditioned_windows(4)
    check_multisets(4, 6)
    check_multisets(8, 3)
    for n in (4, 8):
        parity_ranks(n)
    n, p, omega = 16, 97, 77
    sites = (0, 2, 5, 8, 10, 13, 15, 17, 20, 23, 25, 27, 30)
    assert pow(omega, n, p) == p - 1 and sum(pow(omega, i, p) for i in sites) % p == 0
    d, g = check_transport(n, sites, 3, 7)
    assert energy(d) == 16 and energy(g) == 5
    assert sum(v * pow(omega, i, p) for i, v in enumerate(g)) % p == 0
    print(
        "  native transport: input energy 13, first difference 16, divided difference 5"
    )
    print("  divided difference", [(i, v) for i, v in enumerate(g) if v])


if __name__ == "__main__":
    main()
