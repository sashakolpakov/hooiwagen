"""Check binary sections by direct enumeration and by independent local prices."""

from collections import Counter
from itertools import combinations, product
from math import comb, isqrt


def sphere(dimension, energy, coordinates=()):
    if dimension == 0:
        if not energy:
            yield coordinates
        return
    radius = isqrt(energy)
    for value in range(-radius, radius + 1):
        yield from sphere(dimension - 1, energy - value * value, coordinates + (value,))


def evaluate(word, base):
    return sum(digit * base**j for j, digit in enumerate(word))


def physical_check():
    h0, n, t = 1, 8, 16
    m, grade = n // 2, 1 + 2 * h0**2
    h, q = h0 * (1 + t**m), t**n + 1
    all_counts, prefix_counts, prefix_raw = Counter(), Counter(), Counter()
    for word in sphere(2 * n, grade):
        x, y = word[:n], word[n:]
        total = evaluate(x, t) + h * evaluate(y, t)
        all_counts[total % q] += 1
        if x[-1] == y[-1] == 0:
            prefix_counts[total % q] += 1
            prefix_raw[total] += 1
    masks = [sum(t**j for j in support) for support in combinations(range(m), grade)]
    for v, w in product(masks, repeat=2):
        s = h0 * (v + t**m * w)
        assert all_counts[s] == prefix_counts[s] == int(v == w)
    shorter = [sum(t**j for j in support) for support in combinations(range(m - 1), grade)]
    for v, w in product(shorter, repeat=2):
        s = h0 * (t**m * v + t**n * w)
        assert prefix_raw[s] == int(v == w)
    assert all_counts[0] == 2 * n
    for energy in range(1, grade):
        assert all((evaluate(w[:n], t) + h * evaluate(w[n:], t)) % q
                   for w in sphere(2 * n, energy))
    print(f"n={n}, H={h0}, direct {sum(all_counts.values())} shell words, "
          f"{all_counts[0]} at zero, modular/raw identity sizes "
          f"{len(masks)}/{len(shorter)}")


def local_check(h0):
    n, t, grade = 8 * h0**2, 16 * h0**2, 1 + 2 * h0**2
    m = n // 2
    assert (1 + 2 * h0) * isqrt(grade) + h0 < t - 1
    prices = {}
    for pair in product((0, 1), repeat=2):
        goal = tuple(h0 * v for v in pair)
        best, multiplicity = None, 0
        for energy in range(grade + 1):
            for x, z, y, u in sphere(4, energy):
                if (x + h0 * (y - u), z + h0 * (y + u)) == goal:
                    best, multiplicity = energy, multiplicity + 1
            if best is not None:
                break
        prices[pair] = best
        assert multiplicity == 1
    assert [prices[p] for p in sorted(prices)] == [0, h0**2, h0**2, 1]
    for swaps in range(1, min(grade, m - grade) + 1):
        assert grade - swaps + swaps * (prices[(1, 0)] + prices[(0, 1)]) > grade
    print(f"n={n}, H={h0}, T={grade}, exact local prices {list(prices.values())}, "
          f"modular/raw identity sizes {comb(m, grade)}/{comb(m - 1, grade)}")


def prefix_check(dimension, scale, cap):
    counts = [1] + [0] * cap
    for _ in range(dimension):
        next_counts = counts.copy()
        for digit in range(1, isqrt(cap // scale) + 1):
            energy = scale * digit * digit
            for j in range(energy, cap + 1):
                next_counts[j] += 2 * counts[j - energy]
        counts = next_counts
    total = 0
    for limit, size in enumerate(counts):
        total += size
        orbits, remainder = divmod(total - 1, 2 * dimension)
        predicted = isqrt(limit // scale) + isqrt(limit // (2 * scale))
        assert remainder == 0 and (orbits - predicted) % 2 == 0
    print(f"n={dimension}, squared scale={scale}, {cap + 1} scalar prefixes checked")


if __name__ == "__main__":
    physical_check()
    local_check(2)
    local_check(4)
    prefix_check(8, 3, 74)
    prefix_check(32, 9, 440)
