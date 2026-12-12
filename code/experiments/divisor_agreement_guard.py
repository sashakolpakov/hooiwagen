"""Extract a positive-coefficient native word from separately priced auxiliary residues.

Let h be the centered native row, T a multiple of p, and |hx-T| <= H on a
physical grade. Every false target passes at most t distinct coprime moduli
when the product of the t+1 smallest exceeds H. For physical monomials phi,
sum the Grams restricted to each congruence, then subtract t times the full
Gram. An exactly positive quadratic direction yields a signed word weight
nonpositive on every miss. Follow a positive signed child through all digits.
No positive direction leaves this test inconclusive. The independent signed
ball enumeration at the end certifies the *unrestricted* minimum on the two
small replays. Its work is reported separately.
"""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm, prod

import numpy as np


def monomials(start, n, degree):
    return [
        term
        for k in range(degree + 1)
        for term in combinations_with_replacement(range(start, n), k)
    ]


def score_extrema(row, energy):
    bounds = {0: (0, 0)}
    for h in row:
        new = {}
        for e, (lo, hi) in bounds.items():
            for x in range(isqrt(energy - e) + 1):
                grade, a, b = e + x * x, lo + x * h, hi + x * h
                if grade in new:
                    a, b = min(a, new[grade][0]), max(b, new[grade][1])
                new[grade] = a, b
        bounds = new
    return bounds[energy]


class SuffixMoments:
    def __init__(self, row, energy, degree, moduli):
        n = len(row)
        self.energy = energy
        self.row = row
        self.terms = [monomials(i, n, degree) for i in range(n + 1)]
        self.lookup = [{v: k for k, v in enumerate(terms)} for terms in self.terms]
        self.tables = {}
        self.entries = 0
        digit_max = isqrt(energy)
        # Nonnegative suffix moments contain only positive chart digits.
        ceiling = (digit_max + 1) ** n * max(1, digit_max) ** degree
        dtype = np.int64 if ceiling < 2**63 else object
        for m in moduli:
            layers = [None] * (n + 1)
            layers[n] = np.zeros((1, energy + 1, m), dtype=dtype)
            layers[n][0, 0, 0] = 1
            for i in reversed(range(n)):
                terms = self.terms[i]
                layers[i] = np.zeros((len(terms), energy + 1, m), dtype=dtype)
                powers = np.array([v.count(i) for v in terms])
                index = [self.lookup[i + 1][v[a:]] for v, a in zip(terms, powers)]
                for x in range(digit_max + 1):
                    bound = energy + 1 - x * x
                    tail = layers[i + 1][index, :bound, :]
                    factor = np.array([x ** int(a) for a in powers], dtype=dtype)
                    layers[i][:, x * x :, :] += factor[:, None, None] * np.roll(
                        tail, x * row[i], axis=2
                    )
            self.tables[m] = layers
            self.entries += sum(a.size for a in layers)

    def moments(self, prefix, modulus, target):
        i = len(prefix)
        e = self.energy - sum(x * x for x in prefix)
        if e < 0:
            return [0] * len(self.terms[0])
        residue = (target - sum(x * h for x, h in zip(prefix, self.row))) % modulus
        tail = self.tables[modulus][i][:, e, residue]
        result = []
        for term in self.terms[0]:
            k = sum(v < i for v in term)
            result.append(prod(prefix[v] for v in term[:k]) * int(tail[self.lookup[i][term[k:]]]))
        return result


def rational_positive(matrix):
    """Exact symmetric elimination, with a rational positive direction or None."""
    if not len(matrix):
        return None
    a = matrix[0][0]
    row = matrix[0][1:]
    if a > 0:
        return [1] + [0] * len(row)
    if a == 0:
        for j, b in enumerate(row, 1):
            if b:
                v = [0] * len(matrix)
                v[j] = 1
                v[0] = (1 + abs(matrix[j][j])) / (2 * b)
                return v
    reduced = [r[1:] for r in matrix[1:]]
    if a:
        reduced = [[c - b * d / a for c, d in zip(r, row)] for r, b in zip(reduced, row)]
    tail = rational_positive(reduced)
    if tail is None:
        return None
    return [-sum(x * b for x, b in zip(tail, row)) / a if a else 0, *tail]


def positive_direction(matrix):
    # A deterministic exact fallback also decides negative semidefiniteness.
    # Accept a short proposed pilot only after integer verification.
    def valid(v):
        return sum(x * y * z for x, r in zip(v, matrix) for y, z in zip(v, r)) > 0

    magnitude = max(abs(x) for row in matrix for x in row)
    if not magnitude:
        return None
    scaled = [[float(Fraction(x, magnitude)) for x in r] for r in matrix]
    try:
        _, vectors = np.linalg.eigh(scaled)
    except np.linalg.LinAlgError:
        vectors = None
    if vectors is not None:
        for scale in (1, 2, 4, 8, 16, 32, 100):
            v = [round(scale * x) for x in vectors[:, -1]]
            if valid(v):
                return v
    v = rational_positive([[Fraction(c) for c in r] for r in matrix])
    if v is None:
        return None
    common = lcm(*(Fraction(x).denominator for x in v))
    integers = [int(common * x) for x in v]
    g = gcd(*integers)
    integers = [x // g for x in integers]
    assert valid(integers)
    return integers


def signed_ball(row, p, bound, target):
    n = len(row)
    counts = [0] * (bound + 1)
    visited = positive_hits = 0

    def walk(i, e, score, nonnegative):
        nonlocal visited, positive_hits
        if i == n:
            visited += 1
            if score % p == 0:
                counts[e] += 1
                positive_hits += int(nonnegative and e == bound and score == target)
            return
        size = isqrt(bound - e)
        for x in range(-size, size + 1):
            walk(i + 1, e + x * x, score + row[i] * x, nonnegative and x >= 0)

    walk(0, 0, 0, True)
    return visited, counts, positive_hits


def replay(n, p, omega, energy, target, degree, moduli):
    assert pow(omega, n, p) == p - 1 and target % p == 0
    assert moduli == sorted(set(moduli)) and all(
        gcd(m, k) == 1 for m in moduli for k in moduli if m != k
    )
    row = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
    lo, hi = score_extrema(row, energy)
    height = max(abs(lo - target), abs(hi - target))
    t = max((j for j in range(len(moduli) + 1) if prod(moduli[:j]) <= height), default=0)
    tables = SuffixMoments(row, energy, 2 * degree, [1, *moduli])
    features = monomials(0, n, degree)
    index = [[tables.lookup[0][tuple(sorted(a + b))] for b in features] for a in features]

    def signed_moments(prefix):
        moments = [-t * x for x in tables.moments(prefix, 1, target)]
        for modulus in moduli:
            group = tables.moments(prefix, modulus, target)
            moments = [a + b for a, b in zip(moments, group)]
        return moments

    initial = signed_moments(())
    matrix = [[initial[k] for k in r] for r in index]
    pilot = positive_direction(matrix)
    if pilot is None:
        print("No positive pilot at the supplied target and degree")
        return
    coefficients = [0] * len(initial)
    for a, r in zip(pilot, index):
        for b, k in zip(pilot, r):
            coefficients[k] += a * b

    def value(moments):
        return sum(a * b for a, b in zip(coefficients, moments))

    excess = value(initial)
    assert excess > 0
    prefix, masses, queries = (), [excess], 1
    while len(prefix) < n:
        options = range(isqrt(energy - sum(x * x for x in prefix)) + 1)
        children = [value(signed_moments(prefix + (x,))) for x in options]
        queries += len(children)
        assert sum(children) == masses[-1]
        digit = next(x for x in options if children[x] > 0)
        prefix += (digit,)
        masses.append(children[digit])
    assert (
        sum(x * x for x in prefix) == energy and sum(x * h for x, h in zip(prefix, row)) == target
    )
    passed = [tables.moments((), m, target)[0] for m in moduli]
    print(
        "native",
        (n, p, omega),
        "q",
        energy,
        "T",
        target,
        "H",
        height,
        "aux",
        len(moduli),
        "max modulus",
        max(moduli),
        "t",
        t,
        "feature degree",
        degree,
        "dimension",
        len(pilot),
    )
    print(
        "positive chart size",
        tables.moments((), 1, target)[0],
        "single tests min/max",
        (min(passed), max(passed)),
        "scalar excess",
        initial[0],
        "pilot excess",
        excess,
    )
    print(
        "signed physical path",
        masses,
        "word",
        prefix,
        "prefix queries",
        queries,
        "suffix entries",
        tables.entries,
    )
    visited, counts, positive_hits = signed_ball(row, p, energy, target)
    assert not any(counts[1:energy]) and counts[energy] > 0 and min(passed) > positive_hits
    print(
        "independent signed ball words",
        visited,
        "lower positive shells empty; shell size",
        counts[energy],
        "positive chart target hits",
        positive_hits,
    )


if __name__ == "__main__":
    for a in ([[0, 1], [1, -7]], [[-1, 4], [4, -1]], [[-2, 2], [2, -2]], [[0]]):
        v = rational_positive([[Fraction(x) for x in r] for r in a])
        if v is None:
            assert a in ([[-2, 2], [2, -2]], [[0]])
        else:
            assert sum(i * j * k for i, r in zip(v, a) for j, k in zip(v, r)) > 0
    n = 8
    replay(n, 113, 40, 5, 0, 2, [7, 11, 13, 17, 19, 23, 29, 31])
    primes = [i for i in range(43, 251) if all(i % j for j in range(2, isqrt(i) + 1))]
    replay(n, 65537, 64, 17, 0, 1, primes)
