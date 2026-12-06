"""Return every affordable native residue in a calibrated interval as affine runs.

Run python3 experiments/native_interval_progressions.py. The small exhaustive
control compares every emitted (signed offset, physical word) with enumeration.
The degree-64 replay chooses two-site supports in order and prices each entire
run after adding the fixed exterior and removing the nuisance contribution.
Its 29-word compression control has a constant corrected word and includes
the optimum at offset zero. A separate disjoint-support search requires a
nonzero offset and charges its squared value to the final native energy.
"""

import argparse
import json
from bisect import bisect_right
from collections import Counter
from dataclasses import asdict, dataclass
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, lcm

from native_interval_inverse import (
    NativeInterval,
    dot,
    lll_basis,
    matmul,
    nearest_integer,
    transpose,
)


def centered(x, p):
    return (x + p // 2) % p - p // 2


def calibrated_rows(prime, weights):
    first_inverse = pow(weights[0], -1, prime)
    rows = [[h * first_inverse % prime for h in weights]]
    rows.extend(
        [prime * (i == j) for j in range(len(weights))] for i in range(1, len(weights))
    )
    gram = matmul(rows, transpose(rows))
    return matmul(transpose(lll_basis(gram)), rows)


def inverse_numerators(matrix):
    """Return a positive common denominator and integral inverse numerators."""
    n = len(matrix)
    if not n or any(len(row) != n for row in matrix):
        raise ValueError("expected a nonempty square carrier matrix")
    table = [
        list(map(Fraction, row)) + [Fraction(i == j) for j in range(n)]
        for i, row in enumerate(matrix)
    ]
    for i in range(n):
        pivot = next((j for j in range(i, n) if table[j][i]), None)
        if pivot is None:
            raise ValueError("singular carrier matrix")
        table[i], table[pivot] = table[pivot], table[i]
        value = table[i][i]
        table[i] = [a / value for a in table[i]]
        for j in range(n):
            if j != i:
                factor = table[j][i]
                table[j] = [a - factor * b for a, b in zip(table[j], table[i])]
    inverse = [row[n:] for row in table]
    denominator = lcm(*(v.denominator for row in inverse for v in row))
    numerators = tuple(tuple(int(v * denominator) for v in row) for row in inverse)
    assert matmul(numerators, matrix) == tuple(
        tuple(denominator * (i == j) for j in range(n)) for i in range(n)
    )
    return denominator, numerators


def integral_offsets(base, slopes, denominator):
    """Intersect all b*x=-a (mod denominator), allowing nonunit slopes."""
    residue, period = 0, 1
    for a, b in zip(base, slopes):
        # Substitute x=residue+period*k into the next congruence.
        factor = b * period
        rhs = -(a + b * residue)
        divisor = gcd(factor, denominator)
        if rhs % divisor:
            return None
        modulus = denominator // divisor
        if modulus > 1:
            k = rhs // divisor * pow(factor // divisor, -1, modulus) % modulus
            residue += period * k
            period *= modulus
    return residue, period


@dataclass(frozen=True)
class Run:
    first_t: int
    step_t: int
    count: int
    first_word: tuple
    step_word: tuple


class OffsetIndex:
    """Bijection between consecutive indices and the offsets in disjoint runs."""

    def __init__(self, runs):
        self.runs = tuple(runs)
        self.starts = [run.first_t for run in self.runs]
        self.counts = [0]
        for run in self.runs:
            self.counts.append(self.counts[-1] + run.count)

    @property
    def size(self):
        return self.counts[-1]

    def unrank(self, index):
        if not 0 <= index < self.size:
            raise IndexError(index)
        pos = bisect_right(self.counts, index) - 1
        run = self.runs[pos]
        k = index - self.counts[pos]
        word = tuple(a + k * b for a, b in zip(run.first_word, run.step_word))
        return run.first_t + k * run.step_t, word

    def rank(self, offset):
        pos = bisect_right(self.starts, offset) - 1
        if pos < 0:
            return None
        run = self.runs[pos]
        k, remainder = divmod(offset - run.first_t, run.step_t)
        if remainder or k >= run.count:
            return None
        return self.counts[pos] + k


def cell_run(start, last, z, slope, inverse, denominator, radius):
    base = [dot(row, z) for row in inverse]
    increments = [dot(row, slope) for row in inverse]
    congruence = integral_offsets(base, increments, denominator)
    if congruence is None:
        return None
    first, step = congruence
    if first > last - start:
        return None
    upper = (last - start - first) // step
    word = tuple((a + first * b) // denominator for a, b in zip(base, increments))
    change = tuple(step * b // denominator for b in increments)
    assert all(
        (a + first * b) % denominator == 0 and step * b % denominator == 0
        for a, b in zip(base, increments)
    )
    aa, ab, cc = dot(change, change), dot(word, change), dot(word, word)
    lower = 0
    if aa:
        discriminant = ab * ab + aa * (radius - cc)
        if discriminant < 0:
            return None
        root = isqrt(discriminant)
        lower = max(0, -((ab + root) // aa))
        upper = min(upper, (root - ab) // aa)
    elif cc > radius:
        return None
    if lower > upper:
        return None
    return Run(
        start + first + lower * step,
        step,
        upper - lower + 1,
        tuple(a + lower * b for a, b in zip(word, change)),
        change,
    )


class ResidueRuns:
    """Return None for an unavailable no-wrap guard, [] for certified emptiness."""

    def __init__(self, p, weights, rows, radius):
        if p < 3 or p % 2 == 0 or radius < 0 or len(weights) != len(rows):
            raise ValueError(
                "expected an odd prime, matching dimension and nonnegative cap"
            )
        self.p = p
        self.weights = tuple(weights)
        self.radius = radius
        self.denominator, self.inverse = inverse_numerators(rows)
        first_inverse = pow(weights[0], -1, p)
        self.multipliers = tuple(row[0] * first_inverse % p for row in rows)
        for row, multiplier in zip(rows, self.multipliers):
            if any((a - multiplier * h) % p for a, h in zip(row, weights)):
                raise ValueError(
                    "row is not a scalar multiple of the evaluation modulo p"
                )
        self.certified = any(self.multipliers) and all(
            4 * radius * dot(row, row) < p * p for row in rows
        )

    def query(self, center, scale, width):
        if width < 0 or not scale % self.p:
            raise ValueError("invalid width or zero residue scale")
        if not self.certified:
            return None, 0
        p = self.p
        slope = tuple(centered(m * scale, p) for m in self.multipliers)
        intercept = tuple(centered(m * center, p) for m in self.multipliers)
        runs = []
        start = -width
        cells = 0
        while start <= width:
            z = tuple(centered(a + b * start, p) for a, b in zip(intercept, slope))
            last = width
            for a, b in zip(z, slope):
                if b > 0:
                    last = min(last, start + (p // 2 - a) // b)
                elif b < 0:
                    last = min(last, start + (a + p // 2) // -b)
            run = cell_run(
                start, last, z, slope, self.inverse, self.denominator, self.radius
            )
            cells += 1
            if run:
                end_word = tuple(
                    a + (run.count - 1) * b
                    for a, b in zip(run.first_word, run.step_word)
                )
                assert (
                    max(dot(run.first_word, run.first_word), dot(end_word, end_word))
                    <= self.radius
                )
                assert (
                    dot(self.weights, run.first_word) - center - scale * run.first_t
                ) % p == 0
                if run.count > 1:
                    assert (
                        dot(self.weights, run.step_word) - scale * run.step_t
                    ) % p == 0
                runs.append(run)
            start = last + 1
        return runs, cells


def exhaustive_control():
    n, p, omega = 8, 97, 8
    assert pow(omega, n, p) == p - 1
    counts = Counter()
    for sites in ((0,), (0, 2), (1, 3), (1, 2, 4)):
        weights = tuple(pow(omega, j, p) for j in sites)
        basis = calibrated_rows(p, weights)
        # The doubled row also exercises nonsaturated input charts.
        for factor in (1, 2):
            rows = (tuple(factor * x for x in basis[0]),) + basis[1:]
            for radius in (1, 4):
                box = range(-isqrt(radius), isqrt(radius) + 1)
                words = [
                    (v, dot(weights, v) % p)
                    for v in product(box, repeat=len(sites))
                    if dot(v, v) <= radius
                ]
                inverse = ResidueRuns(p, weights, rows, radius)
                for scale, width in ((1, 0), (7, 5), (13, 12), (p - 1, 51)):
                    for center in range(p):
                        runs, cells = inverse.query(center, scale, width)
                        if runs is None:
                            counts["unknown"] += 1
                            continue
                        lookup = OffsetIndex(runs)
                        actual = {}
                        for index in range(lookup.size):
                            t, v = lookup.unrank(index)
                            assert lookup.rank(t) == index and t not in actual
                            actual[t] = v
                        expected = {
                            (t, v)
                            for t in range(-width, width + 1)
                            for v, g in words
                            if g == (center + scale * t) % p
                        }
                        assert set(actual.items()) == expected
                        assert all(
                            (lookup.rank(t) is not None) == (t in actual)
                            for t in range(-width, width + 1)
                        )
                        counts["complete"] += 1
                        counts["empty" if not runs else "nonempty"] += 1
                        counts["cells"] += cells
    assert counts["unknown"] and counts["empty"] and counts["nonempty"]
    return dict(counts)


def least_index(base, change, count):
    norm = dot(change, change)
    if not norm:
        return 0
    return max(0, min(count - 1, nearest_integer(Fraction(-dot(base, change), norm))))


def minimize_native_run(run):
    # The exterior is +X^0; the nuisance word is t*(X^i+2X^j).
    base = (run.first_word[0] - run.first_t, run.first_word[1] - 2 * run.first_t)
    change = (run.step_word[0] - run.step_t, run.step_word[1] - 2 * run.step_t)
    k = least_index(base, change, run.count)
    pair = tuple(a + k * b for a, b in zip(base, change))
    return 1 + dot(pair, pair), pair


def native_join():
    n, p, omega = 64, 65537, 13987
    assert pow(omega, n, p) == p - 1
    weights = [pow(omega, j, p) for j in range(n)]
    radius, width = 1024, 256
    counts = Counter()
    for i, j in combinations(range(1, n), 2):
        physical = (weights[i], weights[j])
        center = -1
        scale = (weights[i] + 2 * weights[j]) % p
        rows = calibrated_rows(p, physical)
        inverse = ResidueRuns(p, physical, rows, radius)
        runs, cells = inverse.query(center, scale, width)
        counts["pairs"] += 1
        if runs is None:
            counts["uncertified"] += 1
            continue
        counts["cells"] += cells
        counts["priced_runs"] += len(runs)
        counts["empty"] += not runs
        for run in runs:
            energy, pair = minimize_native_run(run)
            assert (1 + dot(physical, pair)) % p == 0
            if energy == 3:
                old = NativeInterval(p, physical, scale, radius, width).query(center)
                assert scale not in (0, 1, p - 1)
                assert old.status == "UNKNOWN"
                assert run.count > 1
                smaller_runs, smaller_cells = inverse.query(center, scale, 64)
                assert len(smaller_runs) == 1 and smaller_runs[0].count == 29
                short = smaller_runs[0]
                assert short.step_word == (short.step_t, 2 * short.step_t)
                assert -short.first_t % short.step_t == 0
                zero_index = -short.first_t // short.step_t
                assert 0 <= zero_index < short.count
                at_zero = tuple(
                    a + zero_index * b
                    for a, b in zip(short.first_word, short.step_word)
                )
                assert at_zero == pair and 1 + dot(at_zero, at_zero) == energy
                # Distinct powers in the signed orbit cannot cancel in pairs.
                return {
                    "n": n,
                    "p": p,
                    "root": omega,
                    "sites": [i, j],
                    "physical_cap": radius,
                    "width": width,
                    "scale": scale,
                    "center": center % p,
                    "rows": rows,
                    "old_gate": old.status,
                    "winning_chart_cells": cells,
                    "all_chart_runs": [asdict(r) for r in runs],
                    "one_run_subwindow": {
                        "width": 64,
                        "cells": smaller_cells,
                        "run": asdict(short),
                        "distinct_corrected_words": 1,
                        "native_energy_at_offset_zero": energy,
                    },
                    "minimum_word": {0: 1, i: pair[0], j: pair[1]},
                    "minimum_energy": energy,
                    "work": dict(counts),
                }
    raise AssertionError("no native minimum found in the input-only pair search")


def disjoint_charts(n, p, weights, radius, width):
    systems = {}
    for j in range(1, n):
        scale = weights[j]
        for start in range(1, n, 2):
            sites = tuple(i for i in range(start, min(start + 2, n)) if i != j)
            if not sites:
                continue
            if sites not in systems:
                physical = tuple(weights[i] for i in sites)
                systems[sites] = ResidueRuns(
                    p, physical, calibrated_rows(p, physical), radius
                )
            inverse = systems[sites]
            runs, cells = inverse.query(-1, scale, width)
            yield j, sites, inverse, runs, cells


def disjoint_join():
    n, p, omega = 64, 65537, 13987
    assert pow(omega, n, p) == p - 1
    weights = [pow(omega, i, p) for i in range(n)]
    radius, width = 16, 256
    counts = Counter()
    seen_systems = set()
    for j, sites, inverse, runs, cells in disjoint_charts(n, p, weights, radius, width):
        scale = weights[j]
        seen_systems.add(sites)
        counts["right_systems"] = len(seen_systems)
        counts["charts"] += 1
        if runs is None:
            counts["uncertified"] += 1
            continue
        counts["cells"] += cells
        counts["priced_runs"] += len(runs)
        counts["empty"] += not runs
        best = None
        zero_energy = None
        for run in runs:
            base = run.first_word + (-run.first_t,)
            change = run.step_word + (-run.step_t,)
            pos = least_index(base, change, run.count)
            values = tuple(a + pos * b for a, b in zip(base, change))
            energy = 1 + dot(values, values)
            offset = -values[-1]
            word = {i: a for i, a in zip(sites + (j,), values) if a} | {0: 1}
            assert sum(a * weights[i] for i, a in word.items()) % p == 0
            if best is None or energy < best[0]:
                best = (energy, offset, word)
            if -run.first_t % run.step_t == 0:
                k = -run.first_t // run.step_t
                if 0 <= k < run.count:
                    at_zero = tuple(
                        a + k * b for a, b in zip(run.first_word, run.step_word)
                    )
                    zero_energy = 1 + dot(at_zero, at_zero)
        if best is None or best[0] != 3 or not best[1] or zero_energy == 3:
            continue
        old = NativeInterval(p, inverse.weights, scale, radius, width).query(-1)
        counts["old_gate_tests"] += 1
        if old.status == "UNKNOWN":
            lookup = OffsetIndex(runs)
            assert lookup.size == 3
            energies = {}
            for index in range(lookup.size):
                t, v = lookup.unrank(index)
                energies[t] = 1 + t * t + dot(v, v)
            mass = Fraction(sum(e == best[0] for e in energies.values()), lookup.size)
            assert mass == Fraction(1, 3)
            return {
                "n": n,
                "p": p,
                "root": omega,
                "right_sites": sites,
                "nuisance_site": j,
                "scale": scale,
                "center": p - 1,
                "physical_cap": radius,
                "width": width,
                "old_gate": old.status,
                "winning_chart_cells": cells,
                "winning_chart_runs": [asdict(run) for run in runs],
                "zero_offset_energy": zero_energy,
                "winning_offset": best[1],
                "minimum_native_energy": best[0],
                "minimum_word": best[2],
                "prepared_offset_energies": energies,
                "minimum_mass_on_uniform_offsets": [mass.numerator, mass.denominator],
                "work": dict(counts),
            }
    raise AssertionError("no nonzero-offset global minimum in the disjoint search")


def full_menu_source():
    """Compile a normalized source before inspecting any assembled word's energy."""
    n, p, omega = 64, 65537, 13987
    weights = [pow(omega, i, p) for i in range(n)]
    charts = []
    ends = [0]
    counts = Counter()
    for j, sites, _, runs, cells in disjoint_charts(n, p, weights, 16, 256):
        counts["charts"] += 1
        counts["wrap_cells"] += cells
        counts["max_cells_per_chart"] = max(counts["max_cells_per_chart"], cells)
        if runs is None:
            counts["uncertified_charts"] += 1
        elif not runs:
            counts["empty_charts"] += 1
        else:
            index = OffsetIndex(runs)
            charts.append((j, sites, index))
            ends.append(ends[-1] + index.size)
    if not charts:
        raise AssertionError("the input menu has no priced states")

    # Source construction ends here. The audit reads out its entire finite
    # support and checks the native equation and the inverse global rank.
    energies = Counter()
    weighted_energies = Counter()
    for label in range(ends[-1]):
        chart = bisect_right(ends, label) - 1
        j, sites, index = charts[chart]
        t, v = index.unrank(label - ends[chart])
        assert ends[chart] + index.rank(t) == label
        evaluation = 1 - weights[j] * t + sum(weights[i] * x for i, x in zip(sites, v))
        assert evaluation % p == 0
        energy = 1 + t * t + dot(v, v)
        energies[energy] += 1
        weighted_energies[energy] += Fraction(1, index.size)
    minimum = min(energies)
    assert pow(omega, n, p) == p - 1 and minimum == 3
    probability = Fraction(energies[minimum], ends[-1])
    uniform_charts = weighted_energies[minimum] / counts["charts"]
    return {
        "p": p,
        "n": n,
        "root": omega,
        "work": dict(counts),
        "occupied_charts": len(charts),
        "state_labels": ends[-1],
        "minimum_energy": minimum,
        "minimum_labels": energies[minimum],
        "minimum_probability": [probability.numerator, probability.denominator],
        "uniform_chart_minimum_probability": [
            uniform_charts.numerator,
            uniform_charts.denominator,
        ],
    }


def custom_query(args):
    n, p, omega = args.instance
    if n < 1 or n & (n - 1) or p < 3 or pow(omega, n, p) != p - 1:
        raise ValueError(
            "expected a dyadic degree and an order-2n root in the supplied prime field"
        )
    sites = tuple(map(int, args.sites.split(",")))
    if (
        not sites
        or len(set(sites)) != len(sites)
        or any(i < 0 or i >= n for i in sites)
    ):
        raise ValueError("physical sites must be distinct and in 0..n-1")
    weights = [pow(omega, i, p) for i in sites]
    rows = json.loads(args.rows) if args.rows else calibrated_rows(p, weights)
    inverse = ResidueRuns(p, weights, rows, args.radius)
    runs, cells = inverse.query(args.center, args.scale, args.width)
    return {
        "status": "UNKNOWN" if runs is None else "COMPLETE",
        "sites": sites,
        "rows": rows,
        "cells": cells,
        "runs": None if runs is None else [asdict(run) for run in runs],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instance", nargs=3, type=int, metavar=("N", "P", "OMEGA"))
    parser.add_argument("--sites", default="0")
    parser.add_argument(
        "--rows", help="optional JSON integer matrix; otherwise calibrate by exact LLL"
    )
    parser.add_argument("--radius", type=int, default=1)
    parser.add_argument("--width", type=int, default=0)
    parser.add_argument("--scale", type=int, default=1)
    parser.add_argument("--center", type=int, default=0)
    args = parser.parse_args()
    result = (
        custom_query(args)
        if args.instance
        else {
            "exhaustive": exhaustive_control(),
            "compression_control": native_join(),
            "disjoint_join": disjoint_join(),
            "full_menu_state": full_menu_source(),
        }
    )
    print(json.dumps(result, indent=2))
