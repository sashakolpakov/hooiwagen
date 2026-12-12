"""Read admissible child progressions from projected flag quotients."""

from collections import defaultdict
from dataclasses import dataclass
from heapq import heapify, heappop, heappush
from math import gcd
from random import Random

from flint import fmpz_mat


def order_residue(value, order):
    return value % order if order else value


@dataclass
class CyclicCut:
    sites: tuple
    parent: tuple
    pivots: tuple
    order: int
    buckets: dict

    def reading(self, word):
        points = list(word)
        value = 0
        for col, row, coefficient in self.pivots:
            quotient = points[col] // row[col]
            if quotient:
                value += quotient * coefficient
                for j in range(col, len(points)):
                    points[j] -= quotient * row[j]
        return tuple(points), order_residue(value, self.order)

    def candidates(self, point):
        bucket, value = self.reading(point)
        return {
            order_residue(k - value, self.order) for k in self.buckets.get(bucket, ())
        }


def make_cut(lift, tail, sites):
    hermite, change = fmpz_mat([lift, *tail]).hnf(transform=True)
    rows = [
        (tuple(map(int, row)), int(trans[0]))
        for row, trans in zip(hermite.tolist(), change.tolist())
    ]
    order = gcd(*(v for row, v in rows if not any(row)))
    pivots = tuple(
        (next(i for i, x in enumerate(row) if x), row, v) for row, v in rows if any(row)
    )
    parent = tuple(row for _, row, _ in pivots)
    return CyclicCut(sites, parent, pivots, order, {})


def compile_prechild(lifts, domains, degree, stats):
    steps = [[] for _ in lifts]
    for lane, words in enumerate(domains):
        if words is None:
            continue
        sites = tuple(range(lane * degree, (lane + 1) * degree))
        tail = ()
        for i in reversed(range(len(lifts))):
            gate = make_cut(tuple(lifts[i][j] for j in sites), tail, sites)
            tail = gate.parent
            stats["cyclic_hnfs"] += 1
            if gate.order == 1 and i:
                continue
            for word in words:
                key, digit = gate.reading(word)
                gate.buckets.setdefault(key, set()).add(digit)
            stats["cyclic_bucket_entries"] += sum(map(len, gate.buckets.values()))
            steps[i].append(gate)
    return steps


def progression_count(lo, hi, order, classes):
    if order == 0:
        return sum(lo <= k <= hi for k in classes)
    return sum((hi - c) // order - (lo - 1 - c) // order for c in classes)


def ordered_progressions(lo, hi, near, order, classes):
    if order == 0:
        yield from sorted(
            (k for k in classes if lo <= k <= hi), key=lambda k: (abs(k - near), k)
        )
        return
    starts = []
    for c in classes:
        lower = near - (near - c) % order
        upper = lower + order
        if lower >= lo:
            starts.append((near - lower, lower, -order))
        if upper <= hi:
            starts.append((upper - near, upper, order))
    heapify(starts)
    while starts:
        _, k, stride = heappop(starts)
        yield k
        nxt = k + stride
        if lo <= nxt <= hi:
            heappush(starts, (abs(nxt - near), nxt, stride))


def cheap_pair(driver, second, stats):
    count, d, left = driver
    _, e, right = second
    if not d or not e or len(left) + len(right) >= count:
        return None
    g = gcd(d, e)
    split = defaultdict(list)
    for y in right:
        split[y % g].append(y)
    pairs = sum(len(split[x % g]) for x in left)
    stats["cyclic_pair_plans"] += 1
    if len(left) + len(right) + pairs >= count:
        return None
    scale = e // g
    inverse = pow(d // g, -1, scale) if scale > 1 else 0
    order = d * scale
    joined = {
        (x + d * (((y - x) // g) * inverse % scale)) % order
        for x in left
        for y in split[x % g]
    }
    assert len(joined) == pairs
    stats["cyclic_crt_pairs"] += pairs
    return order, joined


def prechild_options(gates, point, lo, hi, stats):
    allowed = []
    for gate in gates:
        point_j = point(gate.sites)
        stats["cyclic_queries"] += 1
        classes = gate.candidates(point_j)
        count = progression_count(lo, hi, gate.order, classes)
        if not count:
            stats["cyclic_rejections"] += 1
            return None
        if count != hi - lo + 1:
            allowed.append((count, gate.order, classes))
    return sorted(allowed, key=lambda item: item[0])


def iter_prechild_options(allowed, lo, hi, nearest, stats):
    if allowed is None:
        return
    if not allowed:
        for k in ordered_progressions(lo, hi, nearest, 1, (0,)):
            yield k
        return
    _, order, classes = allowed[0]
    others = allowed[1:]
    if others:
        pair = cheap_pair(allowed[0], others[0], stats)
        if pair is not None:
            order, classes = pair
            others = others[1:]
    for k in ordered_progressions(lo, hi, nearest, order, classes):
        stats["cyclic_driver_candidates"] += 1
        if all(order_residue(k, d) in residues for _, d, residues in others):
            yield k


def prechild_values(gates, point, lo, hi, nearest, stats):
    allowed = prechild_options(gates, point, lo, hi, stats)
    yield from iter_prechild_options(allowed, lo, hi, nearest, stats)


def controls():
    rng = Random(314)
    for _ in range(400):
        width = rng.randrange(1, 5)
        rows = [
            [rng.randrange(-7, 8) for _ in range(width)]
            for _ in range(rng.randrange(1, 6))
        ]
        lift, *rows = rows
        tail = tuple(
            tuple(map(int, row))
            for row in fmpz_mat(rows or [[0] * width]).hnf().tolist()
            if any(row)
        )
        gate = make_cut(lift, tail, tuple(range(width)))
        point = tuple(rng.randrange(-5, 6) for _ in range(width))
        words = [tuple(rng.randrange(-7, 8) for _ in range(width)) for _ in range(20)]
        words += [tuple(x + v * q for x, v in zip(point, lift)) for q in (-8, -3, 1, 9)]
        independent = CyclicCut(
            gate.sites,
            tail,
            tuple((next(j for j, x in enumerate(row) if x), row, 0) for row in tail),
            0,
            {},
        )
        true_fine = {independent.reading(word)[0] for word in words}
        for word in words:
            key, digit = gate.reading(word)
            gate.buckets.setdefault(key, set()).add(digit)
        actual = list(
            prechild_values(
                [gate], lambda _, point=point: point, -12, 12, 0, defaultdict(int)
            )
        )
        expected = {
            k
            for k in range(-12, 13)
            if independent.reading(tuple(x + k * v for x, v in zip(point, lift)))[0]
            in true_fine
        }
        assert len(actual) == len(expected) and set(actual) == expected
    q = 10**100 + 7
    for tail, order in ((((q, 0), (0, 1)), q), (((0, 1),), 0)):
        gate = make_cut((1, 0), tail, (0, 1))
        assert gate.order == order
        for word in ((-1, 0), (1, 0), (0, -1), (0, 1)):
            key, k = gate.reading(word)
            gate.buckets.setdefault(key, set()).add(k)
        candidates = list(
            prechild_values(
                [gate], lambda _: (0, 0), -(10**80), 10**80, 0, defaultdict(int)
            )
        )
        assert candidates == [0, -1, 1]
    gates = []
    for col, p in enumerate((10**50 + 151, 10**50 + 161)):
        gate = make_cut((1,), ((p,),), (col,))
        gate.buckets[0,] = {1}
        gates.append(gate)
    stats = defaultdict(int)
    candidates = list(
        prechild_values(gates, lambda _: (0,), -(10**80), 10**80, 0, stats)
    )
    assert (
        candidates == [1]
        and stats["cyclic_driver_candidates"] == 1
        and stats["cyclic_crt_pairs"] == 1
    )
    print(
        "400 projected-lattice controls and width-10^80 finite, infinite and CRT cases verified"
    )


if __name__ == "__main__":
    controls()
