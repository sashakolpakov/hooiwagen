"""Acquire short signed combinations of carry sections from unconditioned root runs."""

from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from heapq import heappop, heappush
from math import gcd, lcm
from random import Random


def factor(poly, degree, sign=1):
    result = Counter(poly)
    for e, value in poly.items():
        result[e + degree] += sign * value
    return {e: c for e, c in result.items() if c}


def positive_runs(jumps):
    """Convert unit-step signed endpoints to (start, number of sites, count)."""
    previous, height = 0, 0
    runs = []
    for end, change in sorted(jumps.items()):
        if height and previous < end:
            runs.append((previous, end - previous, height))
        height += change
        assert height >= 0
        previous = end
    assert height == 0
    return runs


def normalize(poly):
    items = sorted((e, c) for e, c in poly.items() if c)
    if not items:
        return ()
    first = items[0][0]
    return tuple((e - first, c) for e, c in items)


@dataclass
class SectionTable:
    g: int
    v: int
    period: int
    intervals: dict
    shapes: list

    def shape_at(self, residue):
        c = residue % self.g
        if c not in self.intervals:
            return ()
        theta = 0 if self.period == 1 else (
            (residue - c) // self.g * pow(self.v, -1, self.period)) % self.period
        cuts, ids = self.intervals[c]
        idx = ids[bisect_right(cuts, theta) - 1]
        return () if idx is None else self.shapes[idx]


def acquire_shapes(runs, h, q):
    g = gcd(h, q)
    v, period = h // g, q // g
    inv = pow(v, -1, period) if period > 1 else 0
    classes = defaultdict(list)
    for a, length, height in runs:
        c = a % g
        t = ((a - c) // g * inv) % period
        classes[c].append((a, length, height, t))
    shapes, lookup, intervals = [], {}, {}
    for c, records in classes.items():
        cuts = {0, period}
        for _, length, _, t in records:
            cuts.update((t, (t + length) % period))
        cuts = sorted(cuts)
        shape_ids = []
        for theta in cuts[:-1]:
            residue = c + g * ((v * theta) % period)
            endpoints = Counter()
            for a, length, height, t in records:
                start = (theta - t) % period
                if start >= length:
                    continue
                size = 1 + (length - 1 - start) // period
                score = a + h * start
                assert (score - residue) % q == 0
                first = (score - residue) // q
                endpoints[first] += height
                endpoints[first + size * v] -= height
            shape = normalize(endpoints)
            if shape and shape not in lookup:
                lookup[shape] = len(shapes)
                shapes.append(shape)
            shape_ids.append(lookup.get(shape))
        intervals[c] = cuts, shape_ids
    return SectionTable(g, v, period, intervals, shapes)


def combination_in_band(rows, first, width, column_count):
    """Rationally cancel all out-of-band rows and normalize the requested row."""
    pivots = {}
    for e, coefficients in rows.items():
        if first <= e <= first + width:
            continue
        row = list(map(Fraction, coefficients))
        for k in sorted(pivots):
            if row[k]:
                multiplier = row[k]
                row = [x - multiplier * y for x, y in zip(row, pivots[k])]
        k = next((j for j, v in enumerate(row) if v), None)
        if k is not None:
            pivots[k] = [v / row[k] for v in row]
            if len(pivots) == column_count:
                return None
    for free_index in range(column_count):
        if free_index in pivots:
            continue
        x = [Fraction(0)] * column_count
        x[free_index] = Fraction(1)
        for k in sorted(pivots, reverse=True):
            x[k] = -sum(pivots[k][i] * x[i] for i in range(k + 1, column_count))
        if sum(a * b for a, b in zip(rows[first], x)):
            scale = lcm(*(v.denominator for v in x))
            return tuple(int(v * scale) for v in x)
    return None


def configurations(support, maximum):
    """Enumerate connected translates by increasing diameter, up to global shift."""
    differences = {a - b for a in support for b in support}
    heap = [(0, 1, (0,))]
    seen = {(0,)}
    while heap:
        _, _, offsets = heappop(heap)
        yield offsets
        if len(offsets) == maximum:
            continue
        for old in offsets:
            for delta in differences:
                add = old + delta
                if add in offsets:
                    continue
                enlarged = sorted((*offsets, add))
                key = tuple(x - enlarged[0] for x in enlarged)
                if key not in seen:
                    seen.add(key)
                    heappush(heap, (key[-1], len(key), key))


def short_numerator(shapes, max_offsets, width, keep_low_endpoint=False):
    support = {e for shape in shapes for e, _ in shape}
    bands = 0
    for configs, offsets in enumerate(configurations(support, max_offsets), 1):
        columns = [(delta, i) for delta in offsets for i in range(len(shapes))]
        rows = defaultdict(lambda: [0] * len(columns))
        for j, (delta, i) in enumerate(columns):
            for e, coefficient in shapes[i]:
                rows[e + delta][j] = coefficient
        starts = [min(rows)] if keep_low_endpoint else sorted(rows)
        for first in starts:
            bands += 1
            coeffs = combination_in_band(rows, first, width, len(columns))
            if coeffs is None:
                continue
            scaled = {e - first: sum(a*b for a, b in zip(row, coeffs))
                      for e, row in rows.items()}
            numerator = {e: c for e, c in scaled.items() if c}
            assert min(numerator) == 0 and max(numerator) <= width
            chosen = [(d, i, c) for (d, i), c in zip(columns, coeffs) if c]
            return numerator, chosen, configs, bands
    raise ValueError("no short signed combination at this translation budget")


def small_quotient(numerator, weights, v, b):
    trunc = [1] + [0] * b
    for w in weights:
        for j in range(b, w - 1, -1):
            trunc[j] += trunc[j-w]
    divisor = [val - (trunc[i-v] if i >= v else 0) for i, val in enumerate(trunc)]
    assert divisor[0] == 1
    result = []
    for i in range(b + 1):
        result.append(numerator.get(i, 0) - sum(divisor[j] * result[i-j] for j in range(1,i+1)))
    while result and not result[-1]:
        result.pop()
    assert result and result[0] and max(numerator) == sum(weights) + v + len(result) - 1
    return result


def product_matrix(a, b, p):
    columns = tuple(zip(*b))
    return [[sum(x*y for x,y in zip(row, col)) % p for col in columns] for row in a]


class MatrixPowers:
    def __init__(self, matrix, prime):
        self.p = prime
        self.squares = [matrix]

    def apply(self, exponent, vector):
        j = 0
        while exponent:
            if len(self.squares) == j:
                last = self.squares[-1]
                self.squares.append(product_matrix(last, last, self.p))
            if exponent & 1:
                vector = [sum(x*y for x,y in zip(row,vector)) % self.p for row in self.squares[j]]
            exponent >>= 1
            j += 1
        return vector


class SuffixCounter:
    def __init__(self, numerator, quotient, v, prime):
        self.numerator, self.v, self.p = numerator, v, prime
        self.degree = len(quotient) - 1
        self.inv = pow(quotient[0], -1, prime)
        if self.degree:
            n = self.degree
            eye = [[int(i==j) for j in range(n)] for i in range(n)]
            recurrence = [[(-c*self.inv) % prime for c in quotient[1:]], *eye[:-1]]
            self.base = MatrixPowers(recurrence, prime)
            stride = list(zip(*(self.base.apply(v, col) for col in eye)))
            augmented = [list(row) + [0] for row in stride] + [[1] + [0]*(n-1) + [1]]
            self.stride = MatrixPowers(augmented, prime)
        self.cache = {}

    def reciprocal_sum(self, limit):
        if limit < 0:
            return 0
        if limit not in self.cache:
            length, remainder = divmod(limit, self.v)
            if self.degree:
                initial = [self.inv] + [0]*(self.degree-1)
                at_remainder = self.base.apply(remainder, initial)
                value = self.stride.apply(length+1, at_remainder + [0])[-1]
            else:
                value = self.inv if remainder == 0 else 0
            self.cache[limit] = value
        return self.cache[limit]

    def count(self, target):
        return sum(c*self.reciprocal_sum(target - e) for e, c in self.numerator.items()) % self.p


# The fixed Mersenne prime exceeds the assignment counts and quotient coefficients
# in both fixtures; the arithmetic never enumerates its residues.
PRIME = 2**521 - 1


def explicit_subset(weights):
    poly = {0: 1}
    for w in weights:
        poly = factor(poly, w)
    return poly


def measured_runs(histogram, h):
    atoms = sorted((x % h, x, v) for x,v in histogram.items() if v)
    runs = []
    for _, x, v in atoms:
        if runs:
            a, length, height = runs[-1]
            if a + h*length == x and height == v:
                runs[-1] = (a, length+1, height)
                continue
        runs.append((x, 1, v))
    return runs


def small_tests():
    rng = Random(20261204)
    residues = targets = nonunit_strides = 0
    for _ in range(64):
        q, h = rng.randint(1, 13), rng.randint(1, 10)
        prefix = [rng.randint(1, 12) for _ in range(rng.randint(0, 7))]
        tail = [rng.randint(1, 6) for _ in range(rng.randint(0, 6))]
        root = explicit_subset(prefix + [q*w for w in tail])
        actual = explicit_subset(tail)
        sections = acquire_shapes(measured_runs(root, h), h, q)
        nonunit_strides += int(sections.v > 1)
        for r in range(q):
            direct = {(k-r)//q: c for k,c in root.items() if k%q==r}
            assert sections.shape_at(r) == normalize(factor(direct, sections.v, -1))
            residues += 1
        b = sum(prefix)//q
        numerator, _, _, _ = short_numerator(sections.shapes, 1, sum(tail)+sections.v+b)
        quotient = small_quotient(numerator, tail, sections.v, b)
        reader = SuffixCounter(numerator, quotient, sections.v, PRIME)
        for target in range(-3, sum(tail) + 15):
            assert reader.count(target) == actual.get(target, 0)
            targets += 1
    print(f"small: 64 random inputs, {residues} residue classes, {targets} suffix counts, "
          f"{nonunit_strides} quotient strides larger than one")


def large_test():
    m = 1 << 65
    q, s, length = 2*m, (1 << 75) + 42, 1 << 105
    # Compressed, unconditioned root measurements. The calibration itself only sees
    # their runs, q, the written suffix weights, and its degree/translation budgets.
    raw_jumps = {0: 1}
    for exponent, sign in ((q*length,-1), (m,1), (m,1), (m*(2*s+1),1),
                          (7*q,1), (13*q,1)):
        raw_jumps = factor(raw_jumps, exponent, sign)
    runs = positive_runs(raw_jumps)
    tail = [1 << j for j in range(105)] + [7,13]
    degree = sum(tail)
    sections = acquire_shapes(runs, 1, q)
    widths = [max(e for e,_ in shape) - degree - sections.v for shape in sections.shapes]
    assert len(widths)==2 and min(widths)>1<<74
    b = 3
    numerator, selected, configs, bands = short_numerator(sections.shapes, 3, degree+sections.v+b)
    quotient = small_quotient(numerator, tail, sections.v, b)
    reader = SuffixCounter(numerator, quotient, sections.v, PRIME)
    # A second blind run keeps the unshifted low endpoint. The offset schedule
    # and all dictionary coefficients still come from connected configurations.
    low_num, low_selected, low_configs, low_bands = short_numerator(
        sections.shapes, 3, degree+sections.v+b, keep_low_endpoint=True)
    low_quotient = small_quotient(low_num, tail, sections.v, b)
    low_reader = SuffixCounter(low_num, low_quotient, sections.v, PRIME)

    # Independent unclipped suffix coefficients. Also independently check the true
    # section shapes at endpoints and at random residues of the 66-bit modulus.
    prefix = {0: 1}
    for weight in (1,1,1,2*s+1):
        prefix = factor(prefix, weight)
    suffix_jumps = {0: 1}
    for exponent, sign in ((length,-1),(7,1),(13,1)):
        suffix_jumps = factor(suffix_jumps, exponent, sign)
    rng = Random(1000003)
    check_r = {0,1,m-1,m,m+1,q-1}
    check_r.update(rng.randrange(q) for _ in range(37))
    for r in check_r:
        level = r//m
        direct = Counter()
        for j, c in prefix.items():
            if j%2==level:
                for e, v in suffix_jumps.items():
                    direct[(j-level)//2 + e] += c*v
        assert sections.shape_at(r) == normalize(direct)
    probes = {-1,0,1,6,7,12,13,19,20,s,length//2,length-1,length,length+7,
              length+19, degree,degree+1,degree+s+50,1<<173}
    probes.update(rng.randrange(0,degree+1000) for _ in range(50))
    for target in probes:
        expected = sum(0 <= target-e < length for e in (0,7,13,20))
        assert reader.count(target)==low_reader.count(target)==expected
    print(f"large: q=2^66, {len(raw_jumps)} root jumps, {len(runs)} runs, "
          f"{len(sections.shapes)} measured shapes, {len(check_r)} checked residues")
    print(f"  prefix profile diameters {widths}")
    print(f"  blind search: {configs} offset configurations, {bands} linear band tests")
    print(f"  selected (shift, shape ID, coefficient) {selected}")
    print(f"  quotient ascending coefficients {quotient}, {len(numerator)} numerator terms")
    print(f"  low-endpoint search: {low_configs} configurations, {low_bands} band tests, "
          f"selected {low_selected}, quotient {low_quotient}")
    print(f"  {len(probes)} checked targets by both readers: 2^105-1 -> {reader.count(length-1)}, "
          f"2^105+19 -> {reader.count(length+19)}, 2^173 -> {reader.count(1<<173)}")


if __name__=="__main__":
    small_tests()
    large_test()
