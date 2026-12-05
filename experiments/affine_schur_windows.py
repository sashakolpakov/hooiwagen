"""Generate the next flag reading after pinning one whole attained lane."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from heapq import merge
from random import Random

import affine_residual_carry_search as replay
from affine_prechild_progressions import (
    iter_prechild_options,
    make_cut,
    order_residue,
    ordered_progressions,
    prechild_options,
)
from congruence_dither_anchors import dot
from flint import fmpq, fmpq_mat, fmpz_mat


def merged_pieces(pieces, order, near):
    if order == 0:
        yield from sorted(pieces, key=lambda k: (abs(k - near), k))
        return
    streams = []
    for residue, intervals in pieces.items():
        first, end = None, None
        for low, high in sorted(intervals):
            low += (residue - low) % order
            high -= (high - residue) % order
            if low > high:
                continue
            if first is not None and low > end + order:
                center = min(end, max(first, near))
                streams.append(
                    ordered_progressions(first, end, center, order, (residue,))
                )
                first, end = None, None
            first = low if first is None else first
            end = high if end is None else max(end, high)
        if first is not None:
            center = min(end, max(first, near))
            streams.append(ordered_progressions(first, end, center, order, (residue,)))
    yield from merge(*streams, key=lambda k: (abs(k - near), k))


@dataclass
class SchurLane:
    quotient: object
    buckets: dict
    centers: tuple
    steps: tuple
    inverse: tuple
    direction: tuple
    coefficient: object

    def values(self, point, shifted, offset, slack, lo, hi, nearest, gates, stats):
        key, digit = self.quotient.reading(point(self.quotient.sites))
        order = self.quotient.order
        stats["schur_queries"] += 1
        center = tuple(
            a + dot(row, shifted) for a, row in zip(self.centers, self.steps)
        )
        pieces = defaultdict(list)
        for code, word in self.buckets.get(key, ()):
            stats["schur_quadratics"] += 1
            delta = tuple(x - y for x, y in zip(word, center))
            applied = tuple(dot(row, delta) for row in self.inverse)
            b = dot(self.direction, applied) / self.coefficient
            remaining = slack - dot(delta, applied) + b * b * self.coefficient
            if remaining < 0:
                continue
            l, h = replay.integral_interval(b - offset, remaining / self.coefficient)
            l, h = max(l, lo), min(h, hi)
            v = code - digit
            if order:
                v %= order
                if l + (v - l) % order <= h:
                    pieces[v].append((l, h))
            elif l <= v <= h:
                pieces[v].append((v, v))
        if not pieces:
            stats["schur_empty"] += 1
            return
        allowed = prechild_options(gates, point, lo, hi, stats)
        if allowed is None:
            return
        count = (
            sum(
                (h - r) // order - (l - 1 - r) // order
                for r, intervals in pieces.items()
                for l, h in intervals
            )
            if order
            else len(pieces)
        )
        if allowed and count >= allowed[0][0]:
            for k in iter_prechild_options(allowed, lo, hi, nearest, stats):
                interval = pieces.get(k % order if order else k, ())
                if any(l <= k <= h for l, h in interval):
                    yield k
                else:
                    stats["schur_rejections"] += 1
        else:
            for k in merged_pieces(pieces, order, nearest):
                stats["schur_driver_candidates"] += 1
                if all(order_residue(k, d) in residues for _, d, residues in allowed):
                    yield k


def compile_lane(lifts, motions, lengths, origin_center, sites, words):
    rank = len(lifts)
    results = []
    tail = ()
    size = len(sites)
    cov = fmpq_mat(size, size)
    for i in reversed(range(rank)):
        quotient = make_cut(tuple(lifts[i][j] for j in sites), tail, sites)
        pivots = tuple(next(k for k, x in enumerate(row) if x) for row in tail)
        physical = tuple(sites[k] for k in pivots)
        if pivots:
            inverse = tuple(
                tuple(r)
                for r in fmpq_mat([[cov[j, k] for k in pivots] for j in pivots])
                .inv()
                .tolist()
            )
        else:
            inverse = ()
        direction = tuple(motions[i][k] for k in physical)
        tilt = dot(direction, tuple(dot(row, direction) for row in inverse))
        buckets = defaultdict(set)
        for word in words:
            key, reading = quotient.reading(word)
            buckets[key].add((reading, tuple(word[k] for k in pivots)))
        lane = SchurLane(
            quotient,
            buckets,
            tuple(origin_center[k] for k in physical),
            tuple(tuple(move[k] for move in motions[:i]) for k in physical),
            inverse,
            direction,
            1 / lengths[i] + tilt,
        )
        results.append((tilt * lengths[i], lane))
        d = fmpq_mat([[motions[i][k]] for k in sites])
        cov = cov + (d * d.transpose()) * lengths[i]
        tail = quotient.parent
    return results[::-1]


def compile_schur(flag, origin, metrics, grades, degree, stats):
    lifts, normals, lengths, _ = flag
    if not lifts:
        return []
    motions = tuple(
        tuple(u / (g * t) for u, g in zip(row, metrics))
        for row, t in zip(normals, lengths)
    )
    read = tuple(dot(u, origin) for u in normals)
    center = tuple(a - dot(read, axis) for a, axis in zip(origin, zip(*motions)))
    best = [(-1, None) for _ in lifts]
    for j, e in enumerate(grades):
        words = replay.small_grade_words(degree, e, 64)
        if words is None:
            continue
        sites = tuple(range(j * degree, (j + 1) * degree))
        for i, (score, lane) in enumerate(
            compile_lane(lifts, motions, lengths, center, sites, words)
        ):
            stats["schur_compiled_lanes"] += 1
            stats["schur_compiled_entries"] += sum(map(len, lane.buckets.values()))
            if lane.quotient.order and lane.inverse and score > best[i][0]:
                best[i] = score, lane
    return [lane for _, lane in best]


def brute_real_minimum(child, tail, sites, word, metrics):
    size = len(tail)
    equations = fmpq_mat(
        [[row[j] for row in tail] + [w - child[j]] for j, w in zip(sites, word)]
    )
    reduced, rank = equations.rref()
    pivots = [next(j for j in range(size + 1) if reduced[i, j]) for i in range(rank)]
    assert size not in pivots
    particular = [fmpq(0)] * size
    for i, pivot in enumerate(pivots):
        particular[pivot] = reduced[i, size]
    base = (
        tuple(x + dot(particular, row) for x, row in zip(child, zip(*tail)))
        if tail
        else child
    )
    directions = [
        tuple(
            tail[j][k] - sum(reduced[i, j] * tail[p][k] for i, p in enumerate(pivots))
            for k in range(len(child))
        )
        for j in range(size)
        if j not in pivots
    ]
    cost = sum(g * x * x for g, x in zip(metrics, base))
    if not directions:
        return cost
    weighted = fmpq_mat([[g * x for g, x in zip(metrics, row)] for row in directions])
    gram = weighted * fmpq_mat(directions).transpose()
    cross = weighted * fmpq_mat([[x] for x in base])
    return cost - (cross.transpose() * gram.inv() * cross)[0, 0]


def verify_schur(rng):
    for _ in range(120):
        n = rng.randrange(2, 6)
        rank = rng.randrange(1, n + 1)
        while True:
            basis = fmpq_mat(
                [[rng.randrange(-4, 5) for _ in range(n)] for _ in range(rank)]
            )
            if basis.rref()[1] == rank:
                break
        metrics = tuple(fmpq(1, rng.randrange(1, 5)) for _ in range(n))
        flag = replay.compile_flag(basis, metrics)
        lifts, normals, lengths, link = flag
        origin = tuple(rng.randrange(-3, 4) for _ in range(n))
        depth = rng.randrange(rank)
        previous = tuple(rng.randrange(-2, 3) for _ in range(depth))
        shifts = tuple(
            dot(normals[i], origin) + dot(link[i], previous[: i + 1])
            for i in range(depth)
        )
        moves = tuple(
            tuple(u / (g * t) for u, g in zip(row, metrics))
            for row, t in zip(normals, lengths)
        )
        r = tuple(dot(u, origin) for u in normals)
        center = tuple(a - dot(r, axis) for a, axis in zip(origin, zip(*moves)))
        point = tuple(x + dot(previous, row) for x, row in zip(origin, zip(*lifts)))
        sites = tuple(sorted(rng.sample(range(n), rng.randrange(1, n))))
        tail = lifts[depth + 1 :]
        lattice = (
            fmpz_mat([[row[j] for j in sites] for row in tail] or [[0] * len(sites)])
            .hnf()
            .tolist()
        )
        pivots = tuple(
            (next(i for i, x in enumerate(row) if x), row)
            for row in lattice
            if any(row)
        )
        selected = range(-4, 5)
        children = {
            k: tuple(a + k * b for a, b in zip(point, lifts[depth])) for k in selected
        }
        words = {
            tuple(
                children[k][j] + sum(rng.randrange(-2, 3) * row[j] for row in tail)
                for j in sites
            )
            for k in selected
        } | {tuple(child[j] for j in sites) for child in children.values()}
        cap = rng.randrange(5, 150)
        lower = replay.real_minimum(flag, origin, metrics) + sum(
            t * t / l for t, l in zip(shifts, lengths)
        )
        offset = dot(normals[depth], origin) + dot(link[depth], previous)
        _, gate = compile_lane(lifts, moves, lengths, center, sites, words)[depth]
        expected = {
            k
            for k, child in children.items()
            if any(
                not any(
                    replay.quotient_remainder(
                        tuple(w - child[j] for j, w in zip(sites, word)), pivots
                    )
                )
                and brute_real_minimum(child, tail, sites, word, metrics) <= cap
                for word in words
            )
        }
        actual = list(
            gate.values(
                lambda places, point=point: tuple(point[j] for j in places),
                shifts,
                offset,
                cap - lower,
                min(selected),
                max(selected),
                0,
                (),
                Counter(),
            )
        )
        assert set(actual) == expected and len(actual) == len(expected)


def controls():
    rng = Random(133)
    for _ in range(300):
        length = rng.randrange(1, 12)
        pieces = defaultdict(list)
        for _ in range(30):
            start = rng.randrange(-30, 30)
            end = start + rng.randrange(21)
            pieces[rng.randrange(length)].append((start, end))
        near = rng.randrange(-50, 50)
        expect = sorted(
            (
                v
                for v in range(-30, 50)
                if any(l <= v <= h for l, h in pieces[v % length])
            ),
            key=lambda k: (abs(k - near), k),
        )
        assert list(merged_pieces(dict(pieces), length, near)) == expect

    verify_schur(rng)

    h = 10**80
    flag = (((1, 0), (0, 1)), ((1, 0), (0, 1)), (fmpq(h * h), fmpq(1)), ())
    lifts, _, lengths, _ = flag
    test = compile_lane(lifts, ((1, 0), (0, 1)), lengths, (0, 0), (1,), ((-1,), (1,)))[
        0
    ][1]
    stats = Counter()
    assert test.quotient.order == 1
    assert list(test.values(lambda _: (0,), (), fmpq(0), 1, -h, h, 0, (), stats)) == [0]
    assert stats["schur_quadratics"] == 2
    print(
        "300 progression unions and 120 independent rational minima checked. "
        "An order-one lane gives one reading in radius 10^80."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree-64", action="store_true")
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    controls()
    if args.native or args.degree_64:
        parameters = (64, 67073, 1266, 8) if args.degree_64 else ()
        replay.run(
            *parameters,
            parity=True,
            signed=not args.degree_64,
            projection=2,
            prechild=True,
            forward_factory=compile_schur,
        )
