"""Compile one actual terminal guard to signed ordinal lists for rank readout."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import product
from random import Random

from packed_replica_donors import physical_halves, reverse_chain, subsets
from replica_range_sampler import RangeTree, TileSampler, arc, guards
from scalar_replica_windows import (
    Half,
    Replica,
    ScoreCell,
    assemble,
    check,
    q,
    ternary_halves,
)


def collect_ranges(tree, bounds, sign, out, work):
    work["rectangle index visits"] += 1
    lo, hi = bounds[0]
    if tree.coords is not None:
        a = bisect_left(tree.coords, lo)
        b = bisect_right(tree.coords, hi)
        if a < b:
            out.append((tree.coords, a, b, sign))
        return
    if hi < tree.low or lo > tree.high:
        return
    if lo <= tree.low and tree.high <= hi:
        collect_ranges(tree.tail, bounds[1:], sign, out, work)
    else:
        for child in tree.children:
            collect_ranges(child, bounds, sign, out, work)


def total_mass(lists):
    return sum(sign * (b - a) for _, a, b, sign in lists)


def select_ordinal(lists, rank, size, work):
    lo, hi = 0, size
    assert 0 <= rank < total_mass(lists)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        split = []
        for values, start, stop, sign in lists:
            j = bisect_left(values, mid, start, stop)
            split.append((values, start, j, stop, sign))
            work["signed list prefix terms"] += 1
        left = sum(sign * (j - start) for _, start, j, _, sign in split)
        work["right rank bit decisions"] += 1
        if rank < left:
            hi = mid
            lists = [(values, a, j, sign) for values, a, j, _, sign in split if a < j]
        else:
            lo = mid
            rank -= left
            lists = [(values, j, b, sign) for values, _, j, b, sign in split if j < b]
    assert rank == 0 and total_mass(lists) == 1
    return lo


class OrdinalTile:
    def __init__(self, left, right, guard, work):
        self.left = left
        self.right = sorted(right, key=lambda row: row[0])
        self.labels = [score for score, _ in self.right]
        self.guard = guard
        covers = []
        for side in (left, right):
            mask = 0
            for _, record in side:
                mask |= record.mask
            covers.append(mask)
        self.common = covers[0] & covers[1]
        self.degree = min(
            max((u.mask & self.common).bit_count() for _, u in side)
            for side in (left, right)
        )
        buckets = defaultdict(list)
        for ordinal, (score, half) in enumerate(self.right):
            point = (*(score % m for m, _, _ in guard[1]), ordinal)
            for support in subsets(half.mask & self.common, self.degree):
                buckets[support].append(point)
                work["right subset records"] += 1
        self.index = {s: RangeTree(rows, work) for s, rows in buckets.items()}
        self.counts = [total_mass(self.compile(s, u, work)) for s, u in self.left]
        self.population = sum(self.counts)

    def compile(self, score, record, work):
        (a, b), windows = self.guard
        lo = bisect_left(self.labels, score - b)
        hi = bisect_right(self.labels, score - a)
        out = []
        if lo == hi:
            return out
        residues = [
            arc(score - upper, score - lower, modulus)
            for modulus, lower, upper in windows
        ]
        for rectangle in product(*residues):
            for support in subsets(record.mask & self.common, self.degree):
                tree = self.index.get(support)
                if tree is not None:
                    sign = -1 if support.bit_count() % 2 else 1
                    collect_ranges(tree, (*rectangle, (lo, hi - 1)), sign, out, work)
                    work["entire rectangle queries"] += 1
        return out

    def unrank(self, rank, work):
        for (score, u), count in zip(self.left, self.counts):
            if rank < count:
                break
            rank -= count
        else:
            raise ValueError("rank exceeds the actual tile population")
        terms = self.compile(score, u, work)
        work["once-compiled signed ordinal slices"] += len(terms)
        i = select_ordinal(terms, rank, len(self.right), work)
        t, v = self.right[i]
        assert u.mask & v.mask == 0
        return score - t, u, v


def native_control():
    n, prime, omega = 16, 1153, 194
    ratio, error, cap = 9, 2, 50
    weights = [pow(omega, i, prime) for i in range(n)]
    prep = Counter()
    root = Replica(
        ternary_halves(weights, 2, prime, 1, prep),
        ternary_halves(weights, 2, prime, 0, prep),
        prime,
        1,
        cap + 1,
        prep,
    )
    right = physical_halves(weights, range(8, 16), 4, prime, 0, prep)
    middle = Replica(
        physical_halves(weights, range(1, 8), 4, prime, -1, prep),
        right,
        prime,
        ratio,
        cap + 1,
        prep,
    )
    terminal = Replica(
        physical_halves(weights, range(1, 8), 4, prime, 1, prep),
        right,
        prime,
        ratio**2,
        cap + 1,
        prep,
    )
    ancestor = Counter()
    first = next(root.named(0, ancestor))
    donors = {d: next(middle.named(d, ancestor)) for d in range(-error, error + 1)}
    shapes = guards(
        ratio, error, cap, 3, (ScoreCell(0, 0, 0, 0), ScoreCell(-error, error))
    )

    tiles = defaultdict(lambda: ([], []))
    for wing, row in enumerate((terminal.left, terminal.right)):
        for score, records in row.items():
            tiles[score // terminal.width][wing].extend(
                (score, half) for half in records
            )
    work = Counter()
    indexed = [OrdinalTile(a, b, shapes, work) for a, b in tiles.values() if a and b]
    total = sum(tile.population for tile in indexed)
    assert total == 5316
    rank = Random(7223).randrange(total)
    for tile in indexed:
        if rank < tile.population:
            break
        rank -= tile.population
    else:
        raise AssertionError("one exact terminal rank")
    measured = Counter()
    d, u, v = tile.unrank(rank, measured)
    control = Counter()
    reference = TileSampler(tile.left, tile.right, shapes, control)
    before = control.copy()
    assert (d, u, v) == reference.unrank(rank)
    control.subtract(before)
    chain = reverse_chain(d, ratio, 3, error, cap)
    assert chain and chain[0] == 0
    f0 = assemble(first, n)
    f1 = assemble(donors[chain[1]], n)
    f2 = assemble((u, v), n)
    assert q(f0) == 4 and check(f0, weights, prime) == 0
    assert all(
        (ratio**j * check(word, weights, prime) - key) % prime == 0
        for j, (key, word) in enumerate(zip(chain, (f0, f1, f2)))
    )
    print("Original wide terminal population", total, "one trajectory", chain)
    print("Presampled exact indexes", dict(prep), dict(ancestor), dict(work))
    print(
        "Compiled ordinal readout",
        dict(measured),
        "repeated rectangle readout",
        +control,
    )


def overlap_controls():
    rng = Random(3817)
    checked = 0
    for _ in range(300):
        weights = [rng.randrange(-4, 5) for _ in range(7)]

        def side(weights, size):
            words = set()
            while len(words) < size:
                support = sorted(rng.sample(range(7), rng.randrange(1, 4)))
                words.add(tuple((i, rng.choice((-1, 1))) for i in support))
            return [
                (
                    sum(weights[i] * s for i, s in w),
                    Half(w, sum(1 << i for i, _ in w), 0),
                )
                for w in sorted(words)
            ]

        left, right = side(weights, 10), side(weights, 15)
        windows = tuple(
            (m, a, a + rng.randrange(1, 6))
            for m, a in ((7, rng.randrange(7)), (11, rng.randrange(11)))
        )
        shape = (-11, 11), windows
        work = Counter()
        actual = OrdinalTile(left, right, shape, work)
        expected = []
        for s, u in left:
            for t, v in sorted(right, key=lambda row: row[0]):
                d = s - t
                if (
                    u.mask & v.mask == 0
                    and -11 <= d <= 11
                    and all(
                        any(a <= d % m <= b for a, b in arc(lo, hi, m))
                        for m, lo, hi in windows
                    )
                ):
                    expected.append((d, u, v))
        assert actual.population == len(expected)
        for j, witness in enumerate(expected):
            assert actual.unrank(j, work) == witness
            checked += 1
    print("Signed-overlap and score-tie controls", 300, "exact ordinal ranks", checked)


if __name__ == "__main__":
    native_control()
    overlap_controls()
