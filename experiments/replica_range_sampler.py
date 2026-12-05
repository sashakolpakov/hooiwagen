"""Exact terminal sampling over wide signed-digit carry windows."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from copy import copy
from itertools import product
from random import Random

from packed_replica_donors import physical_halves, reverse_chain, subsets
from scalar_replica_windows import (
    Half,
    Replica,
    ScoreCell,
    assemble,
    check,
    q,
    ternary_halves,
)


def arc(lower, upper, modulus):
    length = upper - lower + 1
    if length >= modulus:
        return ((0, modulus - 1),)
    start = lower % modulus
    end = start + length - 1
    if end < modulus:
        return ((start, end),)
    return ((start, modulus - 1), (0, end - modulus))


def guards(ratio, error, cap, copies, ancestors=()):
    """Translate a reverse-unique trajectory into intervals on terminal score."""
    assert 0 <= error <= (ratio - 1) // 4
    lo, hi = -cap, cap
    windows = []
    for h in range(1, copies):
        scale = ratio**h
        remainder = error * ((scale - 1) // (ratio - 1))
        j = copies - 1 - h
        cell = ancestors[j] if ancestors else ScoreCell(-cap, cap)
        low, high = max(-cap, cell.lower), min(cap, cell.upper)
        if not cell.stride:
            low, high = max(low, cell.origin), min(high, cell.origin)
        lo = max(lo, scale * low - remainder)
        hi = min(hi, scale * high + remainder)
        windows.append((scale, -remainder, remainder))
        if cell.stride > 1:
            origin = scale * (cell.origin % cell.stride)
            windows.append(
                (scale * cell.stride, origin - remainder, origin + remainder)
            )
    return (lo, hi), tuple(windows)


class RangeTree:
    """Static orthogonal range counts, preserving duplicate actual records."""

    def __init__(self, points, work):
        ordered = sorted(points)
        work["range index memberships"] += len(points)
        if len(ordered[0]) == 1:
            self.coords = [x for (x,) in ordered]
        else:
            self.coords = None
            self.low, self.high = ordered[0][0], ordered[-1][0]
            self.tail = RangeTree([p[1:] for p in ordered], work)
            if self.low == self.high:
                self.children = ()
            else:
                mid = len(ordered) // 2
                self.children = (
                    RangeTree(ordered[:mid], work),
                    RangeTree(ordered[mid:], work),
                )

    def count(self, intervals, work):
        work["range tree node visits"] += 1
        lo, hi = intervals[0]
        if lo > hi:
            return 0
        if self.coords is not None:
            return bisect_right(self.coords, hi) - bisect_left(self.coords, lo)
        if hi < self.low or lo > self.high:
            return 0
        if lo <= self.low and self.high <= hi:
            return self.tail.count(intervals[1:], work)
        return sum(c.count(intervals, work) for c in self.children)


class TileSampler:
    """Count ordered disjoint physical pairs in a rooted cell of actual tapes."""

    def __init__(self, left, right, guard, work):
        self.left = left
        self.right = sorted(right, key=lambda x: x[0])
        self.labels = [z for z, _ in self.right]
        self.work = work
        self.interval, self.windows = guard
        left_union = right_union = 0
        for _, record in left:
            left_union |= record.mask
        for _, record in right:
            right_union |= record.mask
        self.active = left_union & right_union
        self.degree = min(
            max((u.mask & self.active).bit_count() for _, u in side)
            for side in (left, right)
        )
        points = defaultdict(list)
        for j, (score, record) in enumerate(self.right):
            point = (j, *(score % m for m, _, _ in self.windows))
            for part in subsets(record.mask & self.active, self.degree):
                points[part].append(point)
                work["right subset records"] += 1
        self.trees = {s: RangeTree(rows, work) for s, rows in points.items()}
        self.price_all_left()

    def price_all_left(self):
        self.choices = []
        for score, record in self.left:
            witness = self.query_shape(score, record)
            count = self.price(witness, len(self.right))
            if count:
                self.choices.append((score, record, witness, count))
        self.population = sum(c for _, _, _, c in self.choices)

    def retarget(self, guard, work):
        assert tuple(m for m, _, _ in guard[1]) == tuple(m for m, _, _ in self.windows)
        outcome = copy(self)
        outcome.interval, outcome.windows = guard
        outcome.work = work
        outcome.price_all_left()
        return outcome

    def query_shape(self, score, record):
        lo, hi = self.interval
        start = bisect_left(self.labels, score - hi)
        stop = bisect_right(self.labels, score - lo)
        projections = [
            arc(score - upper, score - lower, m) for m, lower, upper in self.windows
        ]
        trees = [
            (self.trees[s], -1 if s.bit_count() % 2 else 1)
            for s in subsets(record.mask & self.active, self.degree)
            if s in self.trees
        ]
        return start, stop, tuple(product(*projections)), trees

    def price(self, query, end):
        start, stop, rectangles, trees = query
        hi = min(stop, end) - 1
        self.work["left/rank count queries"] += 1
        if hi < start:
            return 0
        total = 0
        for ranges in rectangles:
            for tree, sign in trees:
                total += sign * tree.count(((start, hi), *ranges), self.work)
                self.work["signed subset range queries"] += 1
        assert total >= 0
        return total

    def unrank(self, rank):
        if not 0 <= rank < self.population:
            raise ValueError("outside the counted physical pool")
        for score, u, query, count in self.choices:
            if rank < count:
                break
            rank -= count
        start, stop, _, _ = query
        while start < stop:
            mid = (start + stop) // 2
            if self.price(query, mid + 1) > rank:
                stop = mid
            else:
                start = mid + 1
        right_score, v = self.right[start]
        assert not u.mask & v.mask
        d = score - right_score
        assert self.interval[0] <= d <= self.interval[1]
        assert all(
            any(lo <= d % m <= hi for lo, hi in arc(a, b, m))
            for m, a, b in self.windows
        )
        return d, u, v


def sample_replica(arm, guards_list, work):
    tiles = defaultdict(lambda: ([], []))
    for side, data in enumerate((arm.left, arm.right)):
        for label, records in data.items():
            tiles[label // arm.width][side].extend((label, h) for h in records)
    return [
        TileSampler(u, v, guard, work)
        for guard in guards_list
        for u, v in tiles.values()
        if u and v
    ]


def draw(pools, seed):
    total = sum(pool.population for pool in pools)
    rank = Random(seed).randrange(total)
    for pool in pools:
        if rank < pool.population:
            return total, pool.unrank(rank)
        rank -= pool.population
    raise AssertionError("one exact terminal rank")


def consecutive_runs(values):
    out = []
    for value in sorted(values):
        if out and value == out[-1][1] + 1:
            out[-1] = out[-1][0], value
        else:
            out.append((value, value))
    return out


def native_control():
    n, prime, root = 16, 1153, 194
    ratio, error, cap, copies = 9, 2, 50, 3
    weights = [pow(root, i, prime) for i in range(n)]
    prep = Counter()
    small = (
        ternary_halves(weights, 2, prime, 1, prep),
        ternary_halves(weights, 2, prime, 0, prep),
    )
    right = physical_halves(weights, range(8, 16), 4, prime, 0, prep)
    middle = physical_halves(weights, range(1, 8), 4, prime, -1, prep)
    terminal = physical_halves(weights, range(1, 8), 4, prime, 1, prep)
    first = Replica(*small, prime, 1, cap + 1, prep)
    last = Replica(terminal, right, prime, ratio**2, cap + 1, prep)
    root_named = Counter()
    native = next(first.named(0, root_named))
    last_histogram = last.histogram(Counter())  # Independent finite audit.
    assert (
        q(assemble(native, n)) == 4 and check(assemble(native, n), weights, prime) == 0
    )
    baseline = Counter()
    root_cell = ScoreCell(0, 0, 0, 0)
    broad = guards(ratio, error, cap, copies, (root_cell, ScoreCell(-error, error)))
    base_pools = sample_replica(last, [broad], baseline)
    arithmetic_mass = sum(pool.population for pool in base_pools)
    assert arithmetic_mass == sum(
        c
        for z, c in last_histogram.items()
        if reverse_chain(z, ratio, copies, error, cap)
    )
    print(
        "Width-free arithmetic source",
        arithmetic_mass,
        dict(baseline),
        "one root named test",
        dict(root_named),
    )
    for middle_width in (cap + 1, 2):
        predecessor = Replica(middle, right, prime, ratio, middle_width, prep)
        donor_work = Counter()
        available = {}
        for d in range(-error, error + 1):
            if abs(d) >= middle_width:
                donor_work["donors ruled out by actual cell width"] += 1
                continue
            donor_work["distinct named donors tested"] += 1
            hit = next(predecessor.named(d, donor_work), None)
            if hit is not None:
                available[d] = hit
        candidates = [
            (root_cell, ScoreCell(lo, hi)) for lo, hi in consecutive_runs(available)
        ]
        work = Counter()
        pulses = [guards(ratio, error, cap, copies, cells) for cells in candidates]
        pools = (
            base_pools
            if pulses == [broad]
            else [pool.retarget(w, work) for w in pulses for pool in base_pools]
        )
        for pool in pools:
            pool.work = work
        count, (d, a, b) = draw(pools, 7223)
        work["final terminal rank draws"] += 1
        trajectory = reverse_chain(d, ratio, copies, error, cap)
        assert (
            trajectory is not None and trajectory[0] == 0 and trajectory[1] in available
        )
        root, prior, end = [
            assemble(row, n) for row in (native, available[trajectory[1]], (a, b))
        ]
        assert all(
            (ratio**j * check(word, weights, prime) - value) % prime == 0
            for j, (word, value) in enumerate(zip((root, prior, end), trajectory))
        )
        actual = Counter()
        for z, count_z in last_histogram.items():
            chain = reverse_chain(z, ratio, copies, error, cap)
            if chain:
                actual[chain[1]] += count_z
        missed = sum(weight for key, weight in actual.items() if key not in available)
        assert count == arithmetic_mass - missed
        print(
            "Range sampler native",
            middle_width,
            "donors",
            sorted(available),
            "available",
            count,
            "arithmetic mass",
            arithmetic_mass,
            "missed donor mass",
            missed,
            "one trajectory",
            trajectory,
            dict(work),
            "priced donor keys",
            dict(donor_work),
        )
    print("Range sampler half preparation", dict(prep))


def wide_control():
    ratio = (1 << 60) + 1
    error = (ratio - 1) // 4
    cap = (ratio**2) // 2
    rng = Random(231)

    def generate(n, offset):
        out = []
        for i in range(n):
            x, y = rng.randint(-error, error), rng.randint(-error, error)
            z = x * ratio + y
            word = tuple(((i % 9, 1),) if i % 3 else ()) + ((offset + i, 1),)
            bits = sum(1 << j for j, _ in word)
            out.append((z, Half(word, bits, 0)))
        return out

    left, right = generate(60, 10), generate(75, 80)
    cells = ScoreCell(0, 0, 0, 0), ScoreCell(-error, error, 3, 7)
    shape = guards(ratio, error, cap, 3, cells)
    work = Counter()
    pool = TileSampler(left, right, shape, work)
    count = 0
    for s, u in left:
        for t, v in right:
            d = s - t
            if not u.mask & v.mask and abs(d) <= cap:
                chain = reverse_chain(d, ratio, 3, error, cap)
                if chain and all(cell.owns(z) for cell, z in zip(cells, chain)):
                    count += 1
    assert count == pool.population and count > 0
    witnessed_total, (score, _, _) = draw([pool], 1601)
    assert witnessed_total == count
    chain = reverse_chain(score, ratio, 3, error, cap)
    assert chain and chain[0] == 0 and chain[1] % 7 == 3
    print(
        "Wide exact orthogonal sampler",
        "cap bits",
        cap.bit_length(),
        "path count",
        count,
        "endpoint pair audit",
        len(left) * len(right),
        "one trajectory",
        chain,
        dict(work),
    )


def guard_controls():
    rng = Random(7118)
    comparisons = 0
    for _ in range(120):
        k = rng.randrange(5, 17)
        budget = rng.randrange((k - 1) // 4 + 1)
        copies = rng.randrange(2, 6)
        cap = rng.randrange(100, 300)
        cells = []
        for _ in range(copies - 1):
            lo = rng.randrange(-cap, cap + 1)
            cells.append(
                ScoreCell(
                    lo,
                    rng.randrange(lo, cap + 1),
                    rng.randrange(-cap, cap + 1),
                    rng.randrange(5),
                )
            )
        interval, windows = guards(k, budget, cap, copies, cells)
        for d in range(-cap, cap + 1):
            literal = reverse_chain(d, k, copies, budget, cap)
            expected = bool(
                literal and all(cell.owns(z) for cell, z in zip(cells, literal))
            )
            implied = interval[0] <= d <= interval[1] and all(
                any(a <= d % m <= b for a, b in arc(lo, hi, m)) for m, lo, hi in windows
            )
            assert bool(implied) == expected
            comparisons += 1
    print("Literal signed carry / orthogonal guard comparisons", comparisons)


def discover_full_runs(pool, origin, stride, length, work):
    """Acquire occupied intervals on a scalar chart with a proved injective grid."""
    runs = []
    todo = [(0, length - 1)]
    while todo:
        a, b = todo.pop()
        sample_guard = ((origin + stride * a, origin + stride * b), ())
        count = pool.retarget(sample_guard, work).population
        work["certified scalar interval probes"] += 1
        if count > b - a + 1:
            raise ValueError("overfull scalar cell at a claimed injective chart")
        if count == b - a + 1:
            if runs and runs[-1][1] + 1 == a:
                runs[-1] = runs[-1][0], b
            else:
                runs.append((a, b))
        elif count:
            mid = (a + b) // 2
            todo.extend(((mid + 1, b), (a, mid)))
    return runs


def acquisition_control():
    # Real signed input words at sigma(f)=f(2) mod (2^16+1), all on fixed support.
    def side(sites, fixed=(), sign=1):
        out = []
        for values in product((-1, 1), repeat=len(sites)):
            word = fixed + tuple(zip(sites, values))
            raw = sign * sum(v << i for i, v in word)
            out.append((raw, Half(word, sum(1 << i for i, _ in word), raw % 65537)))
        return sorted(out, key=lambda row: row[0])

    left = side(range(1, 8), ((0, 1),))
    right = side(range(8, 16), sign=-1)
    # Remove two prescribed half records. Each deletes one whole run of 128 keys.
    removed = 49, 177
    right = [row for i, row in enumerate(right) if i not in removed]
    origin = left[0][0] - right[-1][0]
    last = left[-1][0] - right[0][0]
    stride = 4
    length = (last - origin) // stride + 1
    assert length == 32768
    prep = Counter()
    pool = TileSampler(left, right, ((origin, last), ()), prep)
    assert pool.population == len(left) * len(right)
    work = Counter()
    runs = discover_full_runs(pool, origin, stride, length, work)
    holes = sorted((255 - i) * len(left) for i in removed)
    expected = [
        (0, holes[0] - 1),
        (holes[0] + len(left), holes[1] - 1),
        (holes[1] + len(left), length - 1),
    ]
    assert runs == expected
    print(
        "Acquired occupied donor grid",
        length,
        "occupied",
        pool.population,
        "maximal runs",
        runs,
        "half preparation",
        dict(prep),
        "carry-cover pricing",
        dict(work),
    )


if __name__ == "__main__":
    native_control()
    wide_control()
    guard_controls()
    acquisition_control()
