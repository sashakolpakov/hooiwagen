"""Exact full even--odd joins at degrees eight and sixteen.

Run python3 experiments/native_full_lane_join.py. The fixtures were selected
by a preliminary sweep of small split primes, using the smallest order-2n
root. The degree-eight case was chosen for a strict native LLL improvement,
and both examples for minimum support at least two on each full lane. The
searches receive only n,p,omega. Independent integer-ball audits follow them.

The quartic join starts from a native LLL bound and uses a no-wrap carrier
matrix. The octic join starts at energy one and includes integral translates
on every wrap cell. Its output reports the cost of all four thresholds.
"""

import json
from collections import Counter
from itertools import product
from math import gcd, isqrt

from native_interval_inverse import dot, lll_basis, matmul, transpose
from native_interval_progressions import (
    ResidueRuns,
    Run,
    calibrated_rows,
    centered,
    inverse_numerators,
    least_index,
)
from ramified_filtration import integer_ball


def energy(v):
    return dot(v, v)


def kernel_incumbent(p, weights):
    n = len(weights)
    inv = pow(weights[-1], -1, p)
    rows = [
        [int(j == i) for j in range(n - 1)] + [(-h * inv) % p]
        for i, h in enumerate(weights[:-1])
    ]
    rows.append([0] * (n - 1) + [p])
    gram = matmul(rows, transpose(rows))
    reduced = matmul(transpose(lll_basis(gram)), rows)
    first = min(reduced, key=energy)
    assert any(first) and dot(first, weights) % p == 0
    return first


def orbit_carrier(p, weights):
    first = min((row for row in calibrated_rows(p, weights) if row[0] % p), key=energy)
    # Every nonzero word in Q[Y]/(Y^m+1) has a full pullback on the lane.
    orbit = [first]
    for _ in range(1, len(weights)):
        old = orbit[-1]
        orbit.append((-old[-1],) + old[:-1])
    assert all(energy(row) == energy(first) for row in orbit)
    return orbit


def run_intersection(left, right):
    end_l = left.first_t + (left.count - 1) * left.step_t
    end_r = right.first_t + (right.count - 1) * right.step_t
    low, high = max(left.first_t, right.first_t), min(end_l, end_r)
    if low > high:
        return None
    divisor = gcd(left.step_t, right.step_t)
    delta = right.first_t - left.first_t
    if delta % divisor:
        return None
    reduced = right.step_t // divisor
    jump = (
        0
        if reduced == 1
        else (delta // divisor) * pow(left.step_t // divisor, -1, reduced) % reduced
    )
    step = left.step_t * reduced
    first = left.first_t + left.step_t * jump
    first += -((first - low) // step) * step
    if first > high:
        return None
    return first, step, 1 + (high - first) // step


def affine_lane(run, first, step):
    assert (first - run.first_t) % run.step_t == 0 and step % run.step_t == 0
    initial = (first - run.first_t) // run.step_t
    change = step // run.step_t
    return (
        tuple(a + initial * b for a, b in zip(run.first_word, run.step_word)),
        tuple(change * b for b in run.step_word),
    )


def interleave(a, b):
    return tuple(value for pair in zip(a, b) for value in pair)


def search(n, p, omega):
    assert n > 1 and not n & (n - 1) and pow(omega, n, p) == p - 1
    weights = tuple(pow(omega, j, p) for j in range(n))
    left_weights, right_weights = weights[::2], weights[1::2]
    incumbent = kernel_incumbent(p, weights)
    bound = energy(incumbent)
    rows = orbit_carrier(p, left_weights)
    row = rows[0]
    width = isqrt(bound * energy(row))
    # The same integral dual matrix calibrates both lanes because the odd
    # evaluation weights are omega times the even weights.
    left = ResidueRuns(p, left_weights, rows, bound)
    right = ResidueRuns(p, right_weights, rows, bound)
    if not left.certified or not right.certified:
        raise ValueError("full-lane guard did not pass")
    scale = pow(left.multipliers[0], -1, p)
    left_runs, left_cells = left.query(0, scale, width)
    right_runs, right_cells = right.query(0, -scale, width)
    best = bound
    minima = set()
    pairs_tested = 0
    joint_runs = 0
    common_offsets = 0
    tested_points = 0
    i = j = 0
    while i < len(left_runs) and j < len(right_runs):
        a, b = left_runs[i], right_runs[j]
        intersection = run_intersection(a, b)
        pairs_tested += 1
        if intersection:
            first, step, count = intersection
            u, du = affine_lane(a, first, step)
            v, dv = affine_lane(b, first, step)
            base, change = interleave(u, v), interleave(du, dv)
            assert dot(weights, base) % p == 0 and dot(row, u) == first
            if count > 1:
                assert dot(weights, change) % p == 0 and dot(row, du) == step
            joint_runs += 1
            common_offsets += count
            pos = least_index(base, change, count)
            # Include both possible integral ties and the adjacent points if
            # the unconstrained quadratic minimizer is the excluded zero.
            for k in range(max(0, pos - 1), min(count, pos + 2)):
                word = tuple(x + k * y for x, y in zip(base, change))
                tested_points += 1
                q = energy(word)
                if 0 < q <= best:
                    assert dot(weights, word) % p == 0
                    if q < best:
                        minima.clear()
                        best = q
                    minima.add(word)
        end_l = a.first_t + (a.count - 1) * a.step_t
        end_r = b.first_t + (b.count - 1) * b.step_t
        i += end_l <= end_r
        j += end_r <= end_l
    assert minima
    return minima, {
        "n": n,
        "p": p,
        "root": omega,
        "incumbent": incumbent,
        "incumbent_energy": bound,
        "carrier": row,
        "carrier_squared_norm": energy(row),
        "width": width,
        "left_scale": scale,
        "left_cells": left_cells,
        "right_cells": right_cells,
        "left_runs": len(left_runs),
        "right_runs": len(right_runs),
        "linear_merge_pairs": pairs_tested,
        "joint_runs": joint_runs,
        "common_offsets": common_offsets,
        "tested_points": tested_points,
        "minimum": best,
        "number_of_minima": len(minima),
        "witness": min(minima),
    }


def capped_line(base, step, start, last, cap):
    aa, ab, cc = energy(step), dot(step, base), energy(base)
    lo, hi = 0, last - start
    if aa:
        disc = ab * ab + aa * (cap - cc)
        if disc < 0:
            return None
        root = isqrt(disc)
        lo = max(lo, -((ab + root) // aa))
        hi = min(hi, (root - ab) // aa)
    elif cc > cap:
        return None
    if lo > hi:
        return None
    return Run(
        start + lo, 1, hi - lo + 1, tuple(a + lo * b for a, b in zip(base, step)), step
    )


class IntegralLaneSection:
    """The primitive dual row matrix gives an integral centered lift for every residue."""

    def __init__(self, p, weights, rows, scale):
        self.p = p
        self.rows = rows
        mult = [w[0] * pow(weights[0], -1, p) % p for w in rows]
        assert all(
            (a - k * h) % p == 0 for w, k in zip(rows, mult) for a, h in zip(w, weights)
        )
        divisor, numerators = inverse_numerators(rows)
        if any(p * x % divisor for row in numerators for x in row):
            raise ValueError(
                "section requires p times the inverse matrix to be integral"
            )
        self.kernel = tuple(tuple(p * x // divisor for x in row) for row in numerators)
        self.bin_slopes = tuple(centered(k * scale, p) for k in mult)
        self.word_step = self.word_at(self.bin_slopes)
        self.offsets = {}

    def word_at(self, z):
        tmp = tuple(dot(row, z) for row in self.kernel)
        assert all(x % self.p == 0 for x in tmp)
        return tuple(x // self.p for x in tmp)

    def wrap_cell(self, start, limit):
        z = tuple(centered(b * start, self.p) for b in self.bin_slopes)
        last = limit
        for a, b in zip(z, self.bin_slopes):
            if b > 0:
                last = min(last, start + (self.p // 2 - a) // b)
            elif b < 0:
                last = min(last, start + (a + self.p // 2) // -b)
        return z, last

    def local_runs(self, z, start, last, cap, anchor_first, counts):
        base = self.word_at(z)
        choices = []
        for i, (a, b, row) in enumerate(zip(z, self.bin_slopes, self.rows)):
            other = a + b * (last - start)
            cutoff = isqrt(cap * energy(row))
            lo = -((cutoff + max(a, other)) // self.p)
            hi = (cutoff - min(a, other)) // self.p
            if i == 0 and anchor_first:
                assert self.bin_slopes[0] == 1 and (start - a) % self.p == 0
                wrap = (start - a) // self.p
                lo, hi = max(lo, wrap), min(hi, wrap)
            choices.append(range(lo, hi + 1))
        runs = []
        for wrap in product(*choices):
            counts["wrap_tuples"] += 1
            offset = self.offsets.get(wrap)
            if offset is None:
                offset = tuple(dot(row, wrap) for row in self.kernel)
                self.offsets[wrap] = offset
            initial = tuple(a + b for a, b in zip(base, offset))
            run = capped_line(initial, self.word_step, start, last, cap)
            if run:
                runs.append(run)
        counts["lane_runs"] += len(runs)
        return runs


def overflow_threshold(p, weights, carrier, sections, bound):
    width = isqrt(bound * energy(carrier))
    start = -width
    minima = set()
    best = bound
    counts = Counter()
    while start <= width:
        zl, left_last = sections[0].wrap_cell(start, width)
        zr, right_last = sections[1].wrap_cell(start, width)
        last = min(left_last, right_last)
        counts["common_cells"] += 1
        left = sections[0].local_runs(zl, start, last, bound, True, counts)
        if left:
            right = sections[1].local_runs(zr, start, last, bound, False, counts)
            for a, b in product(left, right):
                counts["local_run_pairs"] += 1
                hit = run_intersection(a, b)
                if hit is None:
                    continue
                first, step, count = hit
                u, du = affine_lane(a, first, step)
                v, dv = affine_lane(b, first, step)
                base, change = interleave(u, v), interleave(du, dv)
                assert dot(base, weights) % p == 0 and dot(carrier, u) == first
                if count > 1:
                    assert dot(change, weights) % p == 0 and dot(carrier, du) == step
                pos = least_index(base, change, count)
                for k in range(max(0, pos - 1), min(count, pos + 2)):
                    candidate = tuple(x + k * y for x, y in zip(base, change))
                    counts["physical_verifications"] += 1
                    q = energy(candidate)
                    if 0 < q <= best:
                        assert dot(candidate, weights) % p == 0
                        if q < best:
                            best = q
                            minima.clear()
                        minima.add(candidate)
        start = last + 1
    return minima, counts


def octic_replay():
    n, p, omega = 16, 1153, 194
    assert pow(omega, n, p) == p - 1
    weights = tuple(pow(omega, i, p) for i in range(n))
    left, right = weights[::2], weights[1::2]
    orbit = orbit_carrier(p, left)
    carrier = orbit[0]
    scale = pow(carrier[0], -1, p)
    sections = (
        IntegralLaneSection(p, left, orbit, scale),
        IntegralLaneSection(p, right, orbit, -scale),
    )
    counts = Counter()
    stages = []
    # Binary words on n sites outnumber the p syndromes for this input.
    assert 2**n > p
    for bound in range(1, n + 1):
        minima, work = overflow_threshold(p, weights, carrier, sections, bound)
        stages.append({"bound": bound, "affordable_words": len(minima), **work})
        counts.update(work)
        if minima:
            break
    else:
        raise AssertionError("finite binary collision cap exhausted")
    brute = set()
    visited = 0
    for f in integer_ball(n, bound):
        visited += 1
        if any(f) and dot(f, weights) % p == 0:
            brute.add(f)
    assert brute == minima
    min_lane_support = min(sum(x != 0 for x in f[j::2]) for f in minima for j in (0, 1))
    assert min_lane_support >= 2
    return {
        "n": n,
        "p": p,
        "root": omega,
        "minimum": bound,
        "count": len(minima),
        "witness": min(minima),
        "carrier": carrier,
        "carrier_squared_norm": energy(carrier),
        "nowrap_cap": (p * p - 1) // (4 * energy(carrier)),
        "width_at_minimum": isqrt(bound * energy(carrier)),
        "smallest_lane_support_at_minimum": min_lane_support,
        "brute_ball_points": visited,
        "work": dict(counts),
        "stages": stages,
    }


def replay():
    n, p, omega = 8, 3217, 279
    minima, report = search(n, p, omega)
    # Independent certification enumerates all words only AFTER the join.
    # It also checks the minimum-shell multiplicities of both entire lanes.
    weights = tuple(pow(omega, i, p) for i in range(n))
    brute = set()
    visited = 0
    for word in integer_ball(n, report["minimum"]):
        visited += 1
        if any(word) and dot(word, weights) % p == 0:
            brute.add(word)
    assert minima == brute and report["minimum"] < report["incumbent_energy"]
    lower = min(
        sum(x != 0 for x in word[parity::2]) for word in minima for parity in (0, 1)
    )
    assert lower >= 2
    return report | {
        "brute_ball_points": visited,
        "least_lane_support_at_minimum": lower,
    }


if __name__ == "__main__":
    print(json.dumps({"quartic": replay(), "octic": octic_replay()}, indent=2))
