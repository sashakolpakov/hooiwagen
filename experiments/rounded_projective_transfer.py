"""Exact projective moments on the singleton rounded native transfer."""

import argparse
from collections import defaultdict
from math import comb, isqrt
from time import perf_counter

import numpy as np
from congruence_dither_anchors import SplitBall, energy
from exact_grade_projective_moments import (
    conjugate,
    field_polynomial_roots,
    mark_from_ratio,
    relations_from_gram,
)
from flint import fmpq_poly
from native_coarse_interval import digit_steps, live_pass, successors
from native_pair_orbit_alias import complete_small_shell, decode_mark


def native_dag(weights, prime, grade, state_cap=None):
    """Refine to an exact graph with one path per word at the requested grade."""
    if grade < 1:
        raise ValueError("The projective source needs a positive exact grade")
    size = len(weights)
    scale = 1
    live = None
    stats = {"passes": 0, "generated_peak": 0, "live_peak": 0, "live_total": 0}
    while True:
        steps = digit_steps(weights, prime, grade, scale)
        live, peak = live_pass(
            steps, prime, 0, 1, grade, scale, live, True, state_cap, state_cap
        )
        stats["passes"] += 1
        stats["generated_peak"] = max(stats["generated_peak"], peak)
        stats["live_peak"] = max(stats["live_peak"], max(map(len, live)))
        stats["live_total"] += sum(map(len, live))
        if not live[0] or scale >= 4 * min(grade, size) * prime:
            break
        scale *= 2
    stats["scale"] = scale
    stats["final_live_peak"] = max(map(len, live))
    if not live[0]:
        stats.update(edges=0, words=0)
        return [], stats

    edges_by_site = []
    counts = {(0, 0): 1}
    intervals = {(0, 0): (0, 0)}
    for site, row in enumerate(steps):
        edges = []
        next_counts = defaultdict(int)
        next_intervals = {}
        for source, count in counts.items():
            lo, hi = intervals[source]
            for digit, error, dest in successors(source, row, grade, scale):
                if dest not in live[site + 1]:
                    continue
                edges.append((source, digit, dest))
                next_counts[dest] += count
                low, high = lo + error, hi + error
                if dest in next_intervals:
                    old_low, old_high = next_intervals[dest]
                    low, high = min(low, old_low), max(high, old_high)
                next_intervals[dest] = low, high
        edges_by_site.append(edges)
        counts, intervals = next_counts, next_intervals
    assert set(counts) == live[-1]
    for (used, tick), (low, high) in intervals.items():
        assert used == grade
        first, remainder = divmod(prime * tick + low, scale)
        last, last_remainder = divmod(prime * tick + high, scale)
        assert not remainder and not last_remainder and first == last
        assert first % prime == 0
    stats.update(
        edges=sum(map(len, edges_by_site)),
        terminal_states=len(counts),
        words=sum(counts.values()),
    )
    return edges_by_site, stats


class MixedJet:
    """Coefficients of the four-variable exponential jet, scaled by factorials."""

    angles = (1, -1, 3, -3)

    def __init__(self, size, degree, grade, word_count, force_object=False):
        self.size, self.degree = size, degree
        self.exponents = [
            (a, b, c, d)
            for a in range(degree + 1)
            for b in range(degree + 1 - a)
            for c in range(degree + 1 - a - b)
            for d in range(degree + 1 - a - b - c)
        ]
        self.index = {alpha: i for i, alpha in enumerate(self.exponents)}
        # Every live prefix injects into a terminal word on one common suffix.
        # During each axis shift the absolute binomial sum is bounded by B^D.
        limit = max(
            word_count * max(1, grade) ** degree,
            (2 * max(1, isqrt(grade))) ** degree,
        )
        self.dtype = object if force_object or limit >= 2**62 else np.int64
        self.axis_steps = []
        for axis in range(len(self.angles)):
            moves = []
            for power in range(1, degree + 1):
                sources, targets, weights = [], [], []
                for target, alpha in enumerate(self.exponents):
                    if alpha[axis] < power:
                        continue
                    old = list(alpha)
                    old[axis] -= power
                    sources.append(self.index[tuple(old)])
                    targets.append(target)
                    weights.append(comb(alpha[axis], power))
                moves.append(
                    (
                        np.asarray(sources),
                        np.asarray(targets),
                        np.asarray(weights, dtype=self.dtype)[:, None],
                    )
                )
            self.axis_steps.append(moves)
        positions = np.arange(size)
        self.rotations = []
        for shift in range(2 * size):
            source = (positions - shift) % size
            sign = 1 - 2 * (((source + shift) // size) % 2)
            self.rotations.append((source, sign))
        self.axis_updates = sum(
            len(sources) for moves in self.axis_steps for sources, _, _ in moves
        )

    def empty(self):
        return np.zeros((len(self.exponents), self.size), dtype=self.dtype)

    def translated(self, jet, site, digit):
        if not digit:
            return jet
        for angle, moves in zip(self.angles, self.axis_steps):
            result = jet.copy()
            multiplier = digit
            for power, (sources, targets, weights) in enumerate(moves, 1):
                shift = angle * site * power % (2 * self.size)
                positions, sign = self.rotations[shift]
                rotated = jet[sources[:, None], positions] * sign
                result[targets] += rotated * (multiplier * weights)
                multiplier *= digit
            jet = result
        return jet

    def moment(self, jet, exponents):
        return fmpq_poly([int(c) for c in jet[self.index[exponents]]])

    def gram(self, jet, order):
        if 4 * order > self.degree:
            raise ValueError("Gram order exceeds the acquired jet")
        # The row coordinates are a^(K-j)b^j with a=F^2 and b=sigma3(F)*barF.
        return [
            [
                self.moment(jet, (2 * (order - j) + i, 2 * (order - i) + j, j, i))
                for j in range(order + 1)
            ]
            for i in range(order + 1)
        ]


def moment_transfer(size, edges_by_site, degree, grade, word_count, force_object=False):
    reader = MixedJet(size, degree, grade, word_count, force_object)
    initial = reader.empty()
    initial[0, 0] = 1
    active = {(0, 0): initial}
    translated_edges = 0
    merges = 0
    for site, edges in enumerate(edges_by_site):
        next_active = {}
        for source, digit, dest in edges:
            contribution = reader.translated(active[source], site, digit)
            translated_edges += bool(digit)
            if dest in next_active:
                next_active[dest] += contribution
                merges += 1
            else:
                next_active[dest] = contribution.copy() if not digit else contribution
        active = next_active
    result = sum(active.values(), reader.empty()) if edges_by_site else reader.empty()
    assert int(result[0, 0]) == word_count
    operations = {
        "jet_cells": len(reader.exponents),
        "translated_edges": translated_edges,
        "monomial_multiply_adds": translated_edges * reader.axis_updates,
        "jet_merge_additions": (merges + (len(active) if edges_by_site else 0))
        * len(reader.exponents),
    }
    return reader, result, operations


def acquire_grams(weights, prime, grade, order, state_cap=None, force_object=False):
    """Return exact unnormalized Grams of every order from 1 through order."""
    if order < 1:
        raise ValueError("A positive projective order is required")
    edges, stats = native_dag(weights, prime, grade, state_cap)
    if not stats["words"]:
        return {
            k: [[fmpq_poly() for _ in range(k + 1)] for _ in range(k + 1)]
            for k in range(1, order + 1)
        }, stats
    reader, jet, operations = moment_transfer(
        len(weights), edges, 4 * order, grade, stats["words"], force_object
    )
    stats.update(operations, integer_storage=reader.dtype.__name__)
    return {k: reader.gram(jet, k) for k in range(1, order + 1)}, stats


def direct_gram(words, order, cyclotomic):
    """Independent fixture audit by field multiplication on each physical word."""
    size = cyclotomic.degree()
    gram = [[fmpq_poly() for _ in range(order + 1)] for _ in range(order + 1)]
    for word in words:
        f = fmpq_poly(list(word))
        a = f * f % cyclotomic
        b = conjugate(f, 3, size) * conjugate(f, -1, size) % cyclotomic
        values = [(a ** (order - j) * b**j) % cyclotomic for j in range(order + 1)]
        for i, left in enumerate(values):
            for j, right in enumerate(values):
                gram[i][j] += conjugate(left, -1, size) * right % cyclotomic
    return gram


def eager_state_counts(weights, prime, grade):
    """Price the ordinary eager residue/grade table without terminal trimming."""
    digits = [(a * a, a) for a in range(-isqrt(grade), isqrt(grade) + 1)]
    active = {(0, 0)}
    peak = total = 1
    for weight in weights:
        active = {
            (energy_used + price, (residue + digit * weight) % prime)
            for energy_used, residue in active
            for price, digit in digits
            if energy_used + price <= grade
        }
        peak = max(peak, len(active))
        total += len(active)
    return {
        "eager_reachable_peak": peak,
        "eager_reachable_total": total,
        "eager_dense_peak": (grade + 1) * prime,
    }


def search(n, prime, root, upper_grade, order, state_cap=None, audit=False):
    if n < 2 or n & (n - 1) or pow(root, n, prime) != prime - 1:
        raise ValueError("Expected a proper native dyadic root")
    weights = tuple(pow(root, i, prime) for i in range(n))
    cyclotomic = fmpq_poly([1] + [0] * (n - 1) + [1])
    for grade in range(1, upper_grade + 1):
        start = perf_counter()
        grams, stats = acquire_grams(weights, prime, grade, order, state_cap)
        if not stats["words"]:
            print(f"p={prime} grade={grade} empty {stats}", flush=True)
            continue
        print(
            f"p={prime} grade={grade} {stats}, "
            f"jet_and_dag_seconds={perf_counter() - start:.3f}",
            flush=True,
        )
        for trial_order, gram in grams.items():
            polynomial = relations_from_gram(gram, cyclotomic)
            if polynomial is None:
                print(f"p={prime} projective order {trial_order} overflow", flush=True)
                continue
            ratios, lift = field_polynomial_roots(polynomial, grade, cyclotomic)
            marks = {mark_from_ratio(ratio, grade, cyclotomic) for ratio in ratios}
            decoded = set().union(
                *(decode_mark(mark, grade, prime, root)[0] for mark in marks)
            )
            assert len(decoded) == stats["words"]
            assert all(energy(word) == grade for word in decoded)
            if audit:
                truth = (
                    complete_small_shell(n, prime, root)[0]
                    if (n, prime, root, grade) == (16, 641, 160, 4)
                    else {
                        word
                        for word in SplitBall(prime, weights, grade).fiber(0, grade)
                        if any(word)
                    }
                )
                assert decoded == truth
                for k, actual in grams.items():
                    assert actual == direct_gram(truth, k, cyclotomic)
                eager = eager_state_counts(weights, prime, grade)
                print(f"p={prime} grade={grade} baseline {eager}", flush=True)
            print(
                f"p={prime} {len(ratios)} ratios via {lift[0]}^{lift[1]}, "
                f"{len(decoded)} verified degree-{grade} words",
                flush=True,
            )
            return grade, decoded
        raise RuntimeError("Occupied first grade exceeded the projective rank cap")
    return None, set()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", choices=("641", "47809", "both"), default="both")
    parser.add_argument("--state-cap", type=int)
    args = parser.parse_args()
    if args.fixture in {"641", "both"}:
        result = search(16, 641, 160, 4, 3, args.state_cap, audit=True)
        assert result[0] == 4 and len(result[1]) == 96
    if args.fixture in {"47809", "both"}:
        result = search(16, 47809, 21588, 8, 1, args.state_cap, audit=True)
        assert result[0] == 8 and len(result[1]) == 32


if __name__ == "__main__":
    main()
