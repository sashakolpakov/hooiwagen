"""Count and recover physical words at a fixed integer target on a conductor tree.

Each stored sequence has finite support and is represented by the nonzero
backward differences of its zero extension, including the right-end padding.
A cap limits this support per node and budget. A cap exception is inconclusive.
"""

from collections import Counter
from dataclasses import dataclass, field
from functools import lru_cache
from math import comb, gcd, isqrt
from random import Random


@dataclass(frozen=True)
class Hull:
    lo: int
    hi: int
    stride: int

    def plus(self, other):
        return Hull(self.lo + other.lo, self.hi + other.hi, gcd(self.stride, other.stride))

    def union(self, other):
        return Hull(min(self.lo, other.lo), max(self.hi, other.hi),
                    gcd(self.stride, other.stride, self.lo - other.lo))


def combine_hulls(left, right, budget):
    result = {}
    for i, a in left.items():
        for j, b in right.items():
            if i + j <= budget:
                key = i + j
                adding = a.plus(b)
                result[key] = adding if key not in result else result[key].union(adding)
    return result


@dataclass(frozen=True)
class Grid:
    base: int
    stride: int
    size: int

    @property
    def high(self):
        return self.base + self.stride * (self.size - 1)


def grid(inside, outside, target, use_stride):
    lo = max(inside.lo, target - outside.hi)
    hi = min(inside.hi, target - outside.lo)
    if lo > hi:
        return None
    stride = outside.stride if use_stride else 1
    if not stride:
        return Grid(lo, 0, 1)
    first = lo + (target - outside.lo - lo) % stride
    if first > hi:
        return None
    size = (hi - first) // stride + 1
    return Grid(first, stride if size > 1 else 0, size)


@dataclass
class Table:
    grid: Grid
    degree: int
    knots: dict

    def terms(self):
        for i, coeff in self.knots.items():
            yield (self.grid.base + i * self.grid.stride, self.grid.stride, self.degree, coeff)


class KnotCap(Exception):
    pass


class HomogeneousWitness(Exception):
    """An independently verified threshold witness from an incompletely counted cell."""

    def __init__(self, word, source_energy, sources, indices, mechanism):
        self.word = word
        self.source_energy = source_energy
        self.sources = tuple(sources)
        self.indices = tuple(indices)
        self.mechanism = mechanism
        super().__init__(f"{mechanism} at energy {source_energy}: q={sum(x*x for x in word)}")


def finite_differences(values):
    firsts = []
    values = list(values)
    while values:
        firsts.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    return firsts


def ray(degree, index):
    return 0 if index < 0 else comb(index + degree, degree)


@dataclass(frozen=True)
class Pair:
    """Product of two shifted unary rays. A zero step is a singleton."""
    a: int
    h: int
    k: int
    b: int
    g: int
    l: int

    def first(self, base):
        residue = base - self.a - self.b
        if not self.h or not self.g:
            stride = self.h or self.g
            if stride and residue % stride:
                return None
            return self.a + self.b
        divisor = gcd(self.h, self.g)
        if residue % divisor:
            return None
        h, g = self.h // divisor, self.g // divisor
        i = ((residue // divisor) * pow(h, -1, g)) % g
        j = ((residue - self.h * i) // self.g) % h
        return self.a + self.b + self.h * i + self.g * j

    def count(self, target, left_max=None):
        m = target - self.a - self.b
        if m < 0 or (left_max is not None and left_max < self.a):
            return 0
        if not self.h:
            if not self.g:
                return int(m == 0)
            return 0 if m % self.g else ray(self.l, m // self.g)
        if not self.g:
            if m % self.h or (left_max is not None and self.a + m > left_max):
                return 0
            return ray(self.k, m // self.h)
        divisor = gcd(self.h, self.g)
        if m % divisor:
            return 0
        h, g = self.h // divisor, self.g // divisor
        i0 = (m // divisor * pow(h, -1, g)) % g
        j0 = (m - self.h * i0) // self.g
        last = j0 // h
        if left_max is not None:
            last = min(last, (left_max - self.a - self.h * i0) // (self.h * g))
        if last < 0:
            return 0

        def term(j):
            return ray(self.k, i0 + g * j) * ray(self.l, j0 - h * j)

        degree = self.k + self.l
        if last <= degree:
            return sum(term(j) for j in range(last + 1))
        delta = finite_differences(term(j) for j in range(degree + 1))
        return sum(c * comb(last + 1, j + 1) for j, c in enumerate(delta))


def ceildiv(a, b):
    return -((-a) // b)


def acquire(domain, degree, pieces_degree, breaks, value, cap):
    """Compute nonzero differences without walking long zero-polynomial cells."""
    if domain.size == 1:
        count = value(0)
        if count and cap == 0:
            raise KnotCap("singleton exceeds zero knot cap")
        return Table(domain, 0, {0: count} if count else {})
    order = degree + 1
    stop = domain.size + order
    cuts = {0, stop}
    for start in {0, domain.size} | breaks:
        for j in range(order + 1):
            if 0 < start + j < stop:
                cuts.add(start + j)
    signs = [(-1) ** j * comb(order, j) for j in range(order + 1)]

    @lru_cache(maxsize=None)
    def at(i):
        return value(i) if 0 <= i < domain.size else 0

    def difference(i):
        return sum(c * at(i - j) for j, c in enumerate(signs))

    out = {}
    cuts = sorted(cuts)
    for low, end in zip(cuts, cuts[1:]):
        length = end - low
        pilot = min(pieces_degree + 1, length)
        samples = [difference(low + j) for j in range(pilot)]
        if not any(samples):
            continue
        if cap is not None and length > pieces_degree and len(out) + length - pieces_degree > cap:
            raise KnotCap("nonzero polynomial exposes more knots than cap")
        for i in range(low, end):
            coeff = samples[i - low] if i - low < pilot else difference(i)
            if coeff:
                out[i] = coeff
                if cap is not None and len(out) > cap:
                    raise KnotCap("knot cap exceeded")
    return Table(domain, degree, out)


def pair_dictionary(left, right):
    result = Counter()
    for a, h, k, x in left.terms():
        for b, g, l, y in right.terms():
            result[Pair(a, h, k, b, g, l)] += x * y
    return result


def count_pairs(pairs, target, left_max=None):
    value = sum(weight * pair.count(target, left_max) for pair, weight in pairs.items() if weight)
    assert value >= 0
    return value


@dataclass
class Node:
    indices: tuple
    left: object = None
    right: object = None
    inside: dict = field(default_factory=dict)
    outside: dict = field(default_factory=dict)
    tables: dict = field(default_factory=dict)


class Tree:
    def __init__(self, weights, budget, target, *, degree=None, cap=None, use_stride=True,
                 adaptive=False, extract_light=False, leaf_options=None):
        if not weights or budget < 0 or (degree is not None and degree < 0):
            raise ValueError("nonempty weights, nonnegative budget and degree required")
        self.weights = tuple(weights)
        self.budget = budget
        self.target = target
        self.degree = degree
        self.cap = cap
        if cap is not None and cap < 0:
            raise ValueError("nonnegative knot cap required")
        self.adaptive = adaptive
        self.extract_light = extract_light
        self.leaf_options = None
        if leaf_options is not None:
            if len(leaf_options) != len(weights) or extract_light:
                raise ValueError("finite alphabets require one menu per leaf and ordinary counting")
            self.leaf_options = []
            for menu in leaf_options:
                choices = {}
                for score, grade, digit in menu:
                    if (not all(isinstance(v,int) for v in (score,grade,digit)) or
                            grade < 0 or digit in choices):
                        raise ValueError("require integer triples, nonnegative grades and distinct digits")
                    choices[digit] = (score, grade)
                self.leaf_options.append(choices)
        self.use_stride = use_stride
        self.stats = dict(max_knots=0, total_knots=0, max_grid=0, max_raw_width=0,
                          stride_savings=0, raw_cells=0, strided_cells=0,
                          order_trials=0, higher_order_rescues=0)
        self.root = self._inside(tuple(range(len(weights))))
        self._outside(self.root, {0: Hull(0, 0, 0)})
        self._price(self.root)

    @classmethod
    def from_leaves(cls, menus, budget, target, **options):
        """Count a finite menu of integer (score, grade, digit) triples per leaf."""
        menus = list(menus)
        return cls([0] * len(menus), budget, target, leaf_options=menus, **options)

    def _inside(self, indices):
        node = Node(indices)
        if len(indices) == 1:
            i = indices[0]
            if self.leaf_options is None:
                for x in range(isqrt(self.budget) + 1):
                    radius = abs(self.weights[i] * x)
                    node.inside[x * x] = Hull(-radius, radius, 2 * radius)
            else:
                for score, grade in self.leaf_options[i].values():
                    if grade <= self.budget:
                        term = Hull(score, score, 0)
                        node.inside[grade] = (node.inside[grade].union(term)
                                              if grade in node.inside else term)
        else:
            node.left = self._inside(indices[::2])
            node.right = self._inside(indices[1::2])
            node.inside = combine_hulls(node.left.inside, node.right.inside, self.budget)
        return node

    def _outside(self, node, exterior):
        node.outside = exterior
        if node.left:
            self._outside(node.left, combine_hulls(exterior, node.right.inside, self.budget))
            self._outside(node.right, combine_hulls(exterior, node.left.inside, self.budget))

    def _price(self, node):
        if node.left:
            self._price(node.left)
            self._price(node.right)
        for energy in sorted(node.inside):
            internal = node.inside[energy]
            exterior = node.outside.get(self.budget - energy)
            if exterior is None:
                continue
            domain = grid(internal, exterior, self.target, self.use_stride)
            if domain is None:
                continue
            raw = grid(internal, exterior, self.target, False).size
            self.stats["stride_savings"] += int(raw > domain.size)
            self.stats["raw_cells"] += raw
            self.stats["strided_cells"] += domain.size
            self.stats["max_grid"] = max(self.stats["max_grid"], domain.size)
            self.stats["max_raw_width"] = max(self.stats["max_raw_width"], raw)
            if not node.left:
                leaf = node.indices[0]
                if self.leaf_options is None:
                    x = isqrt(energy)
                    scores = Counter(self.weights[leaf] * d for d in {x, -x})
                else:
                    scores = Counter(score for score, grade in self.leaf_options[leaf].values()
                                     if grade == energy)
                breaks = set()
                if domain.stride:
                    for y in scores:
                        if (y - domain.base) % domain.stride == 0:
                            i = (y - domain.base) // domain.stride
                            breaks.update((i, i + 1))
                max_degree = 0
                def value(i):
                    return scores[domain.base + i * domain.stride]
            else:
                pairs = Counter()
                for e, left in node.left.tables.items():
                    right = node.right.tables.get(energy - e)
                    if right:
                        pairs.update(pair_dictionary(left, right))
                breaks = set()
                max_degree = 0
                if domain.stride:
                    for pair, coeff in pairs.items():
                        if not coeff:
                            continue
                        assert (not pair.h or domain.stride % pair.h == 0)
                        assert (not pair.g or domain.stride % pair.g == 0)
                        first = pair.first(domain.base)
                        if first is None:
                            continue
                        start = ceildiv(first - domain.base, domain.stride)
                        breaks.add(start)
                        if not pair.h and not pair.g:
                            breaks.add(start + 1)
                        else:
                            max_degree = max(max_degree, pair.k + pair.l + int(bool(pair.h and pair.g)))
                def value(i):
                    return count_pairs(pairs, domain.base + domain.stride * i)
            cached_value = lru_cache(maxsize=None)(value)
            max_order_degree = len(node.indices) - 1
            if self.degree is not None:
                max_order_degree = min(max_order_degree, self.degree)
            degrees = range(max_order_degree + 1) if self.adaptive else (max_order_degree,)
            limit = 1 if self.adaptive and self.cap is None else self.cap
            while True:
                for candidate in degrees:
                    self.stats["order_trials"] += 1
                    try:
                        table = acquire(domain, candidate, max_degree, breaks, cached_value, limit)
                    except KnotCap:
                        continue
                    if self.adaptive and candidate > 0:
                        self.stats["higher_order_rescues"] += 1
                    break
                else:
                    if self.adaptive and self.cap is None:
                        limit *= 2
                        continue
                    if self.extract_light and energy > 0 and 4 * energy <= self.budget:
                        self._light_cut(node, energy, domain, max_degree, breaks, cached_value)
                    raise KnotCap(f"no tested order fits {self.cap} knots at {node.indices}, e={energy}")
                break
            if table.knots:
                node.tables[energy] = table
                self.stats["total_knots"] += len(table.knots)
                self.stats["max_knots"] = max(self.stats["max_knots"], len(table.knots))

    def count(self):
        tab = self.root.tables.get(self.budget)
        return 0 if tab is None else tab.knots[0]

    def _light_cut(self, node, energy, domain, degree, breaks, value):
        """After all allowed orders overflow, try a homogeneous move on the original coordinates.

        On each polynomial cell, its first 3d+3 indices contain an occupied
        consecutive triple whenever its length exceeds 3d+2 and it is nonzero.
        Additional triples across cells and multiplicities use only those probes.
        """
        cuts = sorted({0, domain.size} | {x for x in breaks if 0 < x < domain.size})
        occupied = set()

        def emit(mechanism, positions, ranks, factors):
            scores = [domain.base + domain.stride * i for i in positions]
            words = [self._word_at(node, energy, t, rank) for t, rank in zip(scores, ranks)]
            result = tuple(sum(a * z for a, z in zip(factors, column)) for column in zip(*words))
            assert 0 < sum(t * t for t in result) <= self.budget
            assert sum(w * t for w, t in zip(self.weights, result)) == 0
            raise HomogeneousWitness(result, energy, scores, node.indices, mechanism)

        for lo, end in zip(cuts, cuts[1:]):
            for i in range(lo, min(end, lo + 3 * degree + 3)):
                count = value(i)
                if count:
                    occupied.add(i)
                if 16 * energy <= self.budget and i - 1 in occupied and i - 2 in occupied and count:
                    where = "one polynomial cell" if i - 2 >= lo else "adjacent cells"
                    emit(f"consecutive triple ({where})", (i - 2, i - 1, i), (0, 0, 0), (1, -2, 1))
                if count > 1:
                    emit("repeated score", (i, i), (0, 1), (1, -1))
        if 16 * energy <= self.budget:
            ordered = sorted(occupied)
            for j, middle in enumerate(ordered):
                for first in ordered[:j]:
                    last = 2 * middle - first
                    if last in occupied:
                        emit("three sampled scores", (first, middle, last), (0, 0, 0), (1, -2, 1))

    def _word_at(self, node, energy, target, rank):
        """Decode a zero-based rank using the *completed child* tables, even if node overflowed."""
        result = [0] * len(self.weights)

        def descend(v, e, t, r):
            if not v.left:
                i = v.indices[0]
                if self.leaf_options is None:
                    x = isqrt(e)
                    digits = [d for d in sorted({x, -x}) if d * self.weights[i] == t]
                else:
                    digits = sorted(d for d, pair in self.leaf_options[i].items() if pair == (t,e))
                result[i] = digits[r]
                return
            for e_left, left in v.left.tables.items():
                right = v.right.tables.get(e - e_left)
                if not right:
                    continue
                pairs = pair_dictionary(left, right)
                count = count_pairs(pairs, t)
                if r >= count:
                    r -= count
                    continue
                lo, high = left.grid.base, left.grid.high
                while lo < high:
                    mid = (lo + high) // 2
                    if r < count_pairs(pairs, t, mid):
                        high = mid
                    else:
                        lo = mid + 1
                local = r - count_pairs(pairs, t, lo - 1)
                n_right = table_count(right, t - lo)
                rank_left, rank_right = divmod(local, n_right)
                descend(v.left, e_left, lo, rank_left)
                descend(v.right, e - e_left, t - lo, rank_right)
                return
            raise RuntimeError("rank without a compatible split")

        descend(node, energy, target, rank)
        if self.leaf_options is None:
            assert sum(x * x for x in result) == energy
            assert sum(w * x for w, x in zip(self.weights, result)) == target
        else:
            picked = [self.leaf_options[i][result[i]] for i in node.indices]
            assert sum(s for s, _ in picked) == target and sum(g for _, g in picked) == energy
        return tuple(result)

    def word(self, rank=0):
        if not self.count() and rank == 0:
            return None
        if not 0 <= rank < self.count():
            raise IndexError("rank outside count")
        return self._word_at(self.root, self.budget, self.target, rank)


def table_count(table, target):
    g = table.grid
    if not g.base <= target <= g.high:
        return 0
    if not g.stride:
        return table.knots.get(0, 0)
    i, residue = divmod(target - g.base, g.stride)
    if residue:
        return 0
    return sum(c * ray(table.degree, i - j) for j, c in table.knots.items())


def shell(weights, p, r, B, **options):
    """Search all integer lifts; partial sums from capped lifts are lower bounds.

    With extract_light=True a HomogeneousWitness exception is a separate
    threshold result. It never certifies this exact shell or affine residue.
    """
    raw_limit = max(map(abs, weights)) * B
    begin = -raw_limit + (r + raw_limit) % p
    counts, missed = {}, []
    selected = None
    for target in range(begin, raw_limit + 1, p):
        try:
            tree = Tree(weights, B, target, **options)
        except KnotCap:
            missed.append(target)
            continue
        number = tree.count()
        if number:
            counts[target] = number
            if selected is None:
                selected = tree.word()
    if missed:
        status = "partial"
    else:
        status = "found" if counts else "empty"
    return status, counts, selected, missed


def audit():
    from native_coarse_interval import brute_words

    rng = Random(724)
    for _ in range(100):
        n, B = rng.randrange(1, 9), rng.randrange(8)
        weights = [rng.randrange(-10, 17) for _ in range(n)]
        target = rng.randrange(-35, 36)
        degree = rng.choice((None, 0, 1, 2))
        hits = {x for x in brute_words(n, B, True)
                if sum(c * y for c, y in zip(x, weights)) == target}
        tree = Tree(weights, B, target, degree=degree, cap=128)
        assert tree.count() == len(hits) and tree.word() in (hits or {None})
        if len(hits) <= 40:
            assert {tree.word(rank) for rank in range(tree.count())} == hits

    for p, omega, minimum, expected in ((113, 35, 5, (6, 20, 6)), (337, 191, 6, (4, 8, 4))):
        weights = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(8)]
        for B in range(1, minimum + 1):
            direct = Counter(sum(a * b for a, b in zip(weights, word))
                             for word in brute_words(8, B, True))
            direct = {t: count for t, count in direct.items() if t % p == 0}
            status, counts, word, missed = shell(weights, p, 0, B, degree=1, cap=128)
            assert not missed and counts == direct
            assert status == ("found" if B == minimum else "empty")
            if B == minimum:
                assert counts == dict(zip((-p, 0, p), expected)) and word is not None
        print("native shell", p, minimum, counts, "witness", word)

    # Keep every congruence exact while lifting odd coordinates to multiples of four.
    p = 17
    weights = [1, 20, -8, -24, -4, -12, -2, 28]
    assert all(w % p == pow(3, i, p) for i, w in enumerate(weights))
    true = Tree(weights, 3, 17, degree=0, cap=8)
    dense_grid = Tree(weights, 3, 17, degree=0, use_stride=False)
    assert true.count() == dense_grid.count() == 5
    assert true.stats["max_knots"] == 8 and dense_grid.stats["max_knots"] == 18
    try:
        Tree(weights, 3, 17, degree=0, cap=8, use_stride=False)
    except KnotCap:
        pass
    else:
        raise AssertionError("unstrided cap should be inconclusive")
    status, _, _, missed = shell(weights, p, 0, 3, degree=0, cap=0)
    assert status == "partial" and missed

    # Native three-term progression across sampled polynomial cells. Under the
    # eight-knot cap neither local order fits. Cost 68 is a homogeneous threshold
    # witness, not a count on the original energy-80 shell or a minimum claim.
    weights = [(pow(3, i, 17) + 8) % 17 - 8 for i in range(8)]
    try:
        Tree(weights, 80, 0, adaptive=True, cap=8)
    except KnotCap:
        pass
    else:
        raise AssertionError("the source cell must overflow before extraction")
    try:
        Tree(weights, 80, 0, adaptive=True, cap=8, extract_light=True)
    except HomogeneousWitness as found:
        assert found.mechanism == "three sampled scores"
        assert found.indices == (0, 4) and found.sources == (-6, -2, 2)
        assert 16 * found.source_energy == 80
        assert sum(x * x for x in found.word) == 68
        assert sum(pow(3, i, 17) * x for i, x in enumerate(found.word)) % 17 == 0
        print("native light overflow", found.mechanism, found.sources, found.word)
    else:
        raise AssertionError("light cell should give a physical threshold witness")

    # A genuine physical energy table where local choice of order saves two
    # overflowing tables. At energy two only pairs of opposite units on equal
    # weights cancel. Checking the multiplicity formula does not use the tree.
    weights = [i for i in range(1, 8) for _ in range(2 * i)]
    flexible = Tree(weights, 2, 0, adaptive=True, cap=14)
    assert flexible.count() == sum(t * (t - 1) for t in Counter(weights).values()) == 504
    assert flexible.stats["higher_order_rescues"] == 2
    assert Tree(weights, 2, 0, degree=0).stats["max_knots"] == 16
    print("adaptive order", flexible.count(), "words, rescued", flexible.stats["higher_order_rescues"])

    # Test two-variable coefficient summation at bit sizes that preclude period expansion.
    h, g = 2 ** 83 + 1, 2 ** 61
    large = 2 ** 95 + 37
    pair = Pair(1, h, 1, 7, g, 0)
    t = 8 + h * g * large
    assert pair.count(t) == (large + 1) + g * large * (large + 1) // 2
    half = large // 2
    assert pair.count(t, 1 + h * g * half) == (half + 1) + g * half * (half + 1) // 2
    assert pair.first(8) == 8

    # Piecewise linear triangle. Its first differences are dense, second differences sparse.
    side = 2 ** 130
    domain = Grid(0, 1, 2 * side + 1)
    triangle = lambda x: min(x + 1, 2 * side + 1 - x)
    knots = acquire(domain, 1, 1, {side + 1}, triangle, 3).knots
    assert knots == {0: 1, side + 1: -2, 2 * side + 2: 1}
    try:
        acquire(domain, 0, 1, {side + 1}, triangle, 10)
    except KnotCap:
        pass
    else:
        raise AssertionError("dense first differences should exceed cap before scanning")

    weights = [side + j for j in (1, 3, 7, 11)] + [1, 3, 5, 7]
    big = Tree(weights, 4, 0, degree=1, cap=38)
    words = {x for x in brute_words(8, 4, True) if sum(a * v for a, v in zip(weights, x)) == 0}
    assert big.count() == len(words) == 30 and big.word() in words
    assert big.stats["max_grid"] > side
    print("130-bit fixture", big.stats, "count", big.count(), "witness", big.word())
    print("native stride fixture: degree 0, 5 words at T=17, costs 8 / 18 knots")
    print("100 exhaustive targets and every capped, singleton and long-gap control passed")


if __name__ == "__main__":
    audit()
