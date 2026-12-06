"""Audit two physical pivots and recover each marginal from counts with <=3 bit pins.

The counters here enumerate the metric ball to implement a reference count oracle.
The readout receives only its modular replies, coordinate bounds, and lattice.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from pivot_metric_fibers import compile_gram, dot, gram_input, inverse, lattice_test, q_value


def ground_ball(basis, weights, residue):
    dimension = len(weights)
    upper = min(q_value(weights, c) for c in zip(*basis))
    records = []
    domain_points = 0

    def visit(left, y):
        nonlocal domain_points
        if len(y) == dimension:
            domain_points += 1
            if any(y) and not any(residue(y)):
                records.append((upper - left, y))
            return
        weight = weights[len(y)]
        bound = isqrt(left // weight)
        for digit in range(-bound, bound + 1):
            visit(left - weight * digit**2, y + (digit,))

    visit(upper, ())
    levels = sorted(set(score for score, _ in records))
    cap, cap_tests = 1, 1
    while cap < levels[0]:
        cap = min(upper, cap + max(1, cap // (16 * dimension)))
        cap_tests += 1
    return cap, levels[0], [y for score, y in records if score <= cap], domain_points, cap_tests


def pivot_indices(y, weights, cap):
    n = len(y)
    costs = [d * value**2 for d, value in zip(weights, y)]
    first = next(i for i in range(n) if 2 * n * costs[i] >= cap)
    cumulative = 0
    for i in range(n):
        if i != first:
            cumulative += costs[i]
            if 4 * n * cumulative >= (2 * n - 1) * cap:
                return first, i
    return first, n


def clouds(n, first, second):
    return tuple(i for i in range(second) if i != first), tuple(
        i for i in range(second + 1, n) if i != first)


def fiber_key(y, weights, cap, residue):
    first, second = pivot_indices(y, weights, cap)
    left, _ = clouds(len(y), first, second)
    packed_left = tuple(y[j] if j in left else 0 for j in range(len(y)))
    return first, second, y[first], y[second] if second < len(y) else 0, residue(packed_left)


def matvec(matrix, v):
    return tuple(dot(row, v) for row in matrix)


class BitCounts:
    def __init__(self, words, radii, modulus):
        self.features = [(j, k) for j, r in enumerate(radii)
                         for k in range((2*r).bit_length())]
        self.radii = radii
        self.modulus = modulus
        self.cache = {}
        self.rows = [tuple((y[j] + radii[j]) >> k & 1 for j, k in self.features)
                     for y in words]

    def count(self, *pins):
        pins = tuple(sorted(set(a for a in pins if a >= 0)))
        assert len(pins) <= 3
        if pins not in self.cache:
            self.cache[pins] = sum(all(row[a] for a in pins) for row in self.rows) % self.modulus
        return self.cache[pins]


def marginal(positions, oracle, size_cap):
    features = [a for a, (j, _) in enumerate(oracle.features) if j in positions]
    selected = [-1]  # The static feature -1 equals one on every word.
    gram_inverse = [[Q(1, oracle.count())]]
    for a in features:
        cross = [oracle.count(a, k) for k in selected]
        innovation = oracle.count(a) - dot(cross, matvec(gram_inverse, cross))
        if innovation < 0:
            return {}
        if innovation:
            selected.append(a)
            if len(selected) > size_cap:
                return {}
            gram_inverse = inverse([[oracle.count(i, j) for j in selected] for i in selected])

    constant = (1,) + (0,) * (len(selected) - 1)
    paths = {(): constant}
    for a in features:
        marked_gram = [[oracle.count(i, j, a) for j in selected] for i in selected]
        next_paths = {}
        for prefix, v in paths.items():
            one = matvec(gram_inverse, matvec(marked_gram, v))
            zero = tuple(x-y for x, y in zip(v, one))
            for bit, values in enumerate((zero, one)):
                if any(values):
                    next_paths[prefix + (bit,)] = values
        if len(next_paths) > size_cap:
            return {}
        paths = next_paths

    patterns = {}
    means = [oracle.count(i) for i in selected]
    for prefix, indicator in paths.items():
        mass = dot(means, indicator)
        if mass <= 0 or Q(mass).denominator != 1:
            return {}
        digits = {j: -oracle.radii[j] for j in positions}
        for a, bit in zip(features, prefix):
            j, k = oracle.features[a]
            digits[j] += bit << k
        if any(abs(value) > oracle.radii[j] for j, value in digits.items()):
            return {}
        patterns[tuple(digits[j] for j in positions)] = int(mass)
    return patterns


def recover(oracle, first, second, weights, cap, residue):
    n = len(weights)
    size = oracle.count()
    if not (0 < size <= (n + 1)**2):
        return set()
    pivots = {}
    for j in {first, second} - {n}:
        digit = -oracle.radii[j]
        for a, (pos, k) in enumerate(oracle.features):
            if pos == j:
                tally = oracle.count(a)
                if tally not in (0, size):
                    return set()
                digit += int(tally == size) << k
        if abs(digit) > oracle.radii[j]:
            return set()
        pivots[j] = digit
    left, right = clouds(n, first, second)
    answers = set()
    for x, y in product(marginal(left, oracle, len(left)+1),
                        marginal(right, oracle, len(right)+1)):
        word = [0]*n
        for j, value in (*pivots.items(), *zip(left, x), *zip(right, y)):
            word[j] = value
        if (any(word) and q_value(weights, word) <= cap and not any(residue(word))
                and pivot_indices(word, weights, cap) == (first, second)):
            answers.add(tuple(word))
    return answers


def split_tetrahedron():
    # Each 3-coordinate child is h*(1,1,1) plus the lattice 2*D3.
    rows = [[0]*8 for _ in range(8)]
    rows[0][0] = 1
    rows[4][0], rows[4][4] = 1, 4
    for begin in (1, 5):
        for j, pattern in enumerate(((2,2,0), (2,0,2), (0,2,2))):
            rows[begin+j][0] = 1
            rows[begin+j][begin:begin+3] = pattern
    return rows, [1]*8


def run(name, basis, weights):
    n = len(weights)
    _, residue = lattice_test(basis)
    cap, mu, words, volume, cap_tests = ground_ball(basis, weights, residue)
    assert (2*n-1)*cap < 2*n*mu
    radii = [isqrt(cap // w) for w in weights]
    modulus = 1009
    assert modulus > 9*n*n
    fibers = defaultdict(set)
    for y in words:
        fibers[fiber_key(y, weights, cap, residue)].add(y)
    queries, marginals, suppressed = Counter(), Counter(), 0
    for key, fiber in fibers.items():
        counts = BitCounts(fiber, radii, modulus)
        first, second = key[:2]
        answers = recover(counts, first, second, weights, cap, residue)
        # A proposed pair is also checked against the promised hash bucket.
        assert {y for y in answers if fiber_key(y, weights, cap, residue) == key} == fiber
        for pins in counts.cache:
            queries[len(pins)] += 1
        left, right = clouds(n, first, second)
        marginals[len({tuple(y[j] for j in left) for y in fiber}),
                  len({tuple(y[j] for j in right) for y in fiber})] += 1
    # Pool all keys at each index tag. In a mixed bucket only verified words may emerge.
    for indices in {k[:2] for k in fibers}:
        bucket = {y for key, fiber in fibers.items() if key[:2] == indices for y in fiber}
        got = recover(BitCounts(bucket, radii, modulus), *indices, weights, cap, residue)
        assert got <= bucket and len(got) <= (n+1)**2
        suppressed += len(bucket) - len(got)
    print(name, "dimension", n, "mu", mu, "first cap", cap,
          "graded caps", cap_tests, "exhaustive oracle points", volume,
          "first-cap words", len(words), "ground", sum(q_value(weights,y)==mu for y in words))
    print("marginal support sizes", dict(sorted(marginals.items())), "fiber histogram",
          dict(sorted(Counter(map(len, fibers.values())).items())),
          "isolated distinct calls by pin count", dict(sorted(queries.items())),
          "pooled words withheld", suppressed)
    if name == "paired tetrahedra":
        assert marginals[4,4] == 2
        # Opposite tetrahedra have identical two-bit statistics on each half.
        first = {(s,t,s*t) for s,t in product((-1,1),repeat=2)}
        second = {tuple(-x for x in u) for u in first}
        ac, bc = (BitCounts(s, [2]*3, modulus) for s in (first,second))
        for i,j in product(range(len(ac.features)), repeat=2):
            assert ac.count(i,j) == bc.count(i,j)
        assert any(ac.count(i,j,k) != bc.count(i,j,k)
                   for i,j,k in product(range(len(ac.features)),repeat=3))
    else:
        assert mu < cap and len(words) > sum(q_value(weights,y)==mu for y in words)


if __name__ == "__main__":
    _, basis, weights = compile_gram(gram_input())
    run("dense rational Gram", basis, weights)
    run("paired tetrahedra", *split_tetrahedron())
