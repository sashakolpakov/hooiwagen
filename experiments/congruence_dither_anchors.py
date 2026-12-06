"""Check two kinds of named-fiber proposals from nonminimum native rows."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, pairwise, product
from math import isqrt

from flint import fmpz_mat


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def energy(word):
    return dot(word, word)


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def ball(dimension, cap):
    if not dimension:
        yield 0, ()
        return
    for digit in range(-isqrt(cap), isqrt(cap) + 1):
        for grade, tail in ball(dimension - 1, cap - digit * digit):
            yield grade + digit * digit, (digit, *tail)


def native_rows(p, powers):
    n = len(powers)
    inv = pow(powers[-1], -1, p)
    rows = []
    for j in range(n - 1):
        row = [int(i == j) for i in range(n)]
        row[-1] = -powers[j] * inv % p
        rows.append(row)
    rows.append([0] * (n - 1) + [p])
    reduced = fmpz_mat(rows).lll(delta=0.99, eta=0.51, gram="exact")
    return [tuple(map(int, row)) for row in reduced.tolist()]


class SplitBall:
    def __init__(self, p, powers, cap):
        self.p = p
        m = len(powers) // 2
        self.left = defaultdict(list)
        self.right = defaultdict(list)
        for grade, word in ball(m, cap):
            self.left[dot(powers[:m], word) % p].append((grade, word))
            self.right[dot(powers[m:], word) % p].append((grade, word))

    def fiber(self, key, cap):
        for first, left in self.left.items():
            right = self.right.get((key - first) % self.p, ())
            for e, a in left:
                for d, b in right:
                    if e + d <= cap:
                        yield a + b


def nearest(value):
    return (2 * value.numerator + value.denominator) // (2 * value.denominator)


def rounded_line(row, cap):
    bound = isqrt(cap)
    tmax = Fraction(2 * bound + 1, 2 * max(map(abs, row)))
    breaks = {-tmax, tmax}
    for entry in row:
        if entry:
            for k in range(-bound - 1, bound + 1):
                t = Fraction(2 * k + 1, 2 * entry)
                if abs(t) <= tmax:
                    breaks.add(t)
    cuts = sorted(breaks)
    probes = cuts + [(a + b) / 2 for a, b in pairwise(cuts)]
    for t in probes:
        word = tuple(nearest(t * x) for x in row)
        if energy(word) <= cap:
            yield word


def plane_points(a, b, shift, cap):
    aa, ab, bb = energy(a), dot(a, b), energy(b)
    determinant = aa * bb - ab * ab
    ar, br = dot(a, shift), dot(b, shift)
    c = Fraction(ab * br - bb * ar, determinant)
    d = Fraction(ab * ar - aa * br, determinant)
    xrad = 1 + isqrt(cap * bb // determinant)
    yrad = 1 + isqrt(cap * aa // determinant)
    for x in range(nearest(c) - xrad, nearest(c) + xrad + 1):
        for y in range(nearest(d) - yrad, nearest(d) + yrad + 1):
            word = tuple(x * u + y * v + w for u, v, w in zip(a, b, shift))
            if 0 < energy(word) <= cap:
                yield word


def quantized_plane(p, powers, rows, cap):
    scale = 4
    radius = cap // 2
    split = SplitBall(p, powers, radius)
    named = {}
    found = set()
    witness = None
    addresses = 0
    for (i, a), (j, b) in combinations(enumerate(rows), 2):
        for x, y in product(range(scale), repeat=2):
            anchor = tuple(
                nearest(Fraction(x * u + y * v, scale)) for u, v in zip(a, b)
            )
            key = dot(powers, anchor) % p
            addresses += 1
            if key not in named:
                named[key] = list(split.fiber(key, radius))
            for lift in named[key]:
                shift = subtract(anchor, lift)
                for word in plane_points(a, b, shift, cap):
                    found.add(word)
                    if witness is None:
                        witness = (i, j, x, y, anchor, lift, word)
    return found, addresses, len(named), witness


def dither(radius, residue, modulus):
    weight = sum(r * (modulus - r) for r in residue)
    cap = min(radius // modulus, (radius + weight) // modulus**2)
    for t in sorted({0, *residue}):
        e = tuple(r - modulus * (t < r) for r in residue)
        yield e, cap


def quotient_patterns(p, powers, rows, cap, modulus, max_rows):
    fibers = defaultdict(list)
    for grade, lift in ball(len(powers), cap // modulus):
        fibers[dot(powers, lift) % p].append((grade, lift))
    inv = pow(modulus, -1, p)
    found = set()
    witness = None
    patterns = 0
    queries = set()
    for k in range(max_rows + 1):
        for sites in combinations(range(len(rows)), k):
            for coeffs in product(range(1, modulus), repeat=k):
                residue = tuple(
                    sum(c * rows[i][j] for c, i in zip(coeffs, sites)) % modulus
                    for j in range(len(powers))
                )
                patterns += 1
                if sum(min(r, modulus - r) ** 2 for r in residue) > cap:
                    continue
                for e, small_cap in dither(cap, residue, modulus):
                    key = -inv * dot(powers, e) % p
                    queries.add((key, small_cap))
                    for grade, y in fibers[key]:
                        if grade > small_cap:
                            continue
                        word = tuple(a + modulus * b for a, b in zip(e, y))
                        if 0 < energy(word) <= cap:
                            found.add(word)
                            if witness is None:
                                witness = (sites, coeffs, e, y, word)
    return found, patterns, len(queries), witness


def main():
    n, p, omega = 16, 4166689, 3129791
    assert pow(omega, n, p) == p - 1
    powers = tuple(pow(omega, i, p) for i in range(n))
    rows = native_rows(p, powers)
    incumbent = min(map(energy, rows))
    assert incumbent == 15 and all(dot(powers, row) % p == 0 for row in rows)
    cap = incumbent - 1

    quantized, addresses, keys, first = quantized_plane(p, powers, rows, cap)
    patterns, tried, queries, second = quotient_patterns(p, powers, rows, cap, 3, 4)
    assert quantized and patterns and first and second
    all_native = set(SplitBall(p, powers, cap).fiber(0, cap)) - {(0,) * n}
    assert len(all_native) == 32 and {energy(f) for f in all_native} == {14}
    assert quantized <= all_native and patterns <= all_native
    assert min(energy(f) - max(x * x for x in f) for f in all_native) == 10

    h = cap // 2
    distance = min(
        energy(subtract(f, anchor))
        for row in rows
        for anchor in rounded_line(row, 2 * (cap + h))
        for f in all_native
    )
    assert distance > h
    i, j, x, y, anchor, lift, word = first
    assert len({i, j}) == 2 and energy(lift) <= h
    assert fmpz_mat([list(rows[i]), list(rows[j]), list(word)]).rank() == 3
    sites, coeffs, _, y_small, word = second
    assert len(sites) == 4 and energy(y_small) == 2
    assert energy(word) == 14
    print(
        f"input incumbent {incumbent}, independent minimum 14 with {len(all_native)} words"
    )
    print(f"one-row rounding distance {distance}, tested named cap {h}")
    print(
        f"two-row rounding: {addresses} addresses, {keys} distinct keys, {len(quantized)} minima"
    )
    print(f"first coefficients on rows {i, j}: {x, y}/4, anchor grade {energy(anchor)}")
    print(
        f"mod-3 patterns: {tried} patterns, {queries} bounded queries, {len(patterns)} minima"
    )
    print(
        f"first rows {sites}, coefficients {coeffs}, correction grade {energy(y_small)}"
    )


if __name__ == "__main__":
    main()
