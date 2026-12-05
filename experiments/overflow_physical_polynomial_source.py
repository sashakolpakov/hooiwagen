"""Fit a physical vector with low-degree polynomial nuisance on actual paths."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import comb

from congruence_dither_anchors import SplitBall, energy
from flint import fmpq, fmpq_mat
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_schur_cuts import nuisance_pivots, submatrix


class MarkedMoments:
    def __init__(self, physical_order, score_order):
        self.physical_order = physical_order
        self.score_order = score_order
        self.binomial = [
            [comb(k, i) for i in range(k + 1)] for k in range(score_order + 1)
        ]

    def origin(self):
        return {(): [1] + [0] * self.score_order}

    def shift(self, row, score):
        powers = [score**i for i in range(self.score_order + 1)]
        return [
            sum(self.binomial[k][i] * powers[k - i] * row[i] for i in range(k + 1))
            for k in range(self.score_order + 1)
        ]

    def add_arc(self, dest, source, site, digit, error):
        for mark, row in source.items():
            shifted = self.shift(row, error)
            length = self.physical_order - len(mark) if digit else 0
            for exponent in range(length + 1):
                extended = tuple(sorted(mark + (site,) * exponent))
                target = dest.setdefault(extended, [0] * (self.score_order + 1))
                factor = digit**exponent
                for i, value in enumerate(shifted):
                    target[i] += factor * value

    def side(self, edges, layer, stats, terminal=None, pins=()):
        states = {(0, 0) if terminal is None else terminal: self.origin()}
        sites = (
            range(layer) if terminal is None else range(len(edges) - 1, layer - 1, -1)
        )
        for site in sites:
            next_states = {}
            for a, b, digit, error in edges[site]:
                if site < len(pins) and pins[site] != digit:
                    continue
                if terminal is not None:
                    a, b = b, a
                    error = -error
                if a in states:
                    stats["marked_arc_updates"] += 1
                    self.add_arc(
                        next_states.setdefault(b, {}), states[a], site, digit, error
                    )
            states = next_states
        return states

    def join(self, left, right, layer, target):
        @cache
        def moment(mark, degree):
            a = left.get(tuple(i for i in mark if i < layer))
            b = right.get(tuple(i for i in mark if i >= layer))
            if a is None or b is None:
                return 0
            shifted = self.shift(b, target)
            return sum(
                self.binomial[degree][i]
                * (-1) ** (degree - i)
                * a[i]
                * shifted[degree - i]
                for i in range(degree + 1)
            )

        return moment


def merged_mark(left, right):
    return tuple(sorted(left + right))


def physical_dictionary(n, degree):
    return [
        mark
        for size in range(degree + 1)
        for mark in combinations_with_replacement(range(n), size)
    ]


def source_gram(moment, features):
    return fmpq_mat(
        [
            [moment(merged_mark(mark, other), d + e) for other, e in features]
            for mark, d in features
        ]
    )


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def fit_vector(moment, n, degree, dictionary, grade, stats):
    target = list(range(n))
    features = [((i,), 0) for i in target]
    features += [
        (mark, k)
        for k in range(1, degree + 1)
        for mark in dictionary
        if moment(merged_mark(mark, mark), 2 * k)
    ]
    stats["largest_dictionary"] = max(stats["largest_dictionary"], len(features))
    gram = source_gram(moment, features)
    pivots = nuisance_pivots(gram, n)
    fixed = [features[i] for i in target + pivots]
    residual = fmpq_mat([[int(i == j) for j in target] for i in target])
    if pivots:
        coefficients = (
            submatrix(gram, target, pivots) * submatrix(gram, pivots, pivots).inv()
        )
        residual = fmpq_mat(
            [
                row + neg
                for row, neg in zip(
                    residual.tolist(), (-coefficients).tolist(), strict=True
                )
            ]
        )
    restricted = submatrix(gram, target + pivots, target + pivots)
    weight = trace(residual * restricted * residual.transpose()) / grade
    return fixed, residual, weight


def find_word(backend, edges, layer, charts, grade, stats):
    # The root plan was fitted before following any digits. All prefixes retain
    # those coefficients, including their original constant feature.
    alphabets = [sorted({digit for _, _, digit, _ in arcs}) for arcs in edges]

    def descend(bridge, terminal, target, features, residual, prefix):
        if len(prefix) == len(edges):
            return prefix
        for digit in alphabets[len(prefix)]:
            pins = prefix + (digit,)
            stats["prefix_prices"] += 1
            left = backend.side(edges, layer, stats, pins=pins).get(bridge)
            if left is None:
                continue
            right = backend.side(edges, layer, stats, terminal, pins).get(bridge)
            if right is None:
                continue
            moment = backend.join(left, right, layer, target)
            gram = source_gram(moment, features)
            mass = trace(residual * gram * residual.transpose()) / grade
            if mass < 1:
                continue
            if len(pins) == len(edges) and moment((), 2):
                continue
            word = descend(bridge, terminal, target, features, residual, pins)
            if word is not None:
                return word
        return None

    for bridge, terminal, target, features, residual, weight in charts:
        if weight >= 1:
            result = descend(bridge, terminal, target, features, residual, ())
            if result is not None:
                return result
    return None


def replay(n, prime, root, grade, cap, degree, physical_degree):
    weights = tuple(
        (pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, edges, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    work = Counter()
    backend = MarkedMoments(2 * physical_degree, 2 * degree)
    baseline_dictionary = physical_dictionary(n, 1)
    rich_dictionary = physical_dictionary(n, physical_degree)
    left = backend.side(edges, layer, work)
    charts = []
    baseline = rich = fmpq(0)
    for terminal, target in terminal_targets(edges, prime, scale):
        right = backend.side(edges, layer, work, terminal)
        for bridge in sorted(left.keys() & right.keys()):
            work["charts"] += 1
            moment = backend.join(left[bridge], right[bridge], layer, target)
            _, _, base = fit_vector(moment, n, degree, baseline_dictionary, grade, work)
            features, residual, mass = fit_vector(
                moment, n, degree, rich_dictionary, grade, work
            )
            assert 0 <= mass <= base
            baseline += base
            rich += mass
            charts.append((bridge, terminal, target, features, residual, mass))
    preparation_work = dict(work)
    witness_stats = Counter()
    word = find_word(backend, edges, layer, charts, grade, witness_stats)
    truth = {f for f in SplitBall(prime, weights, grade).fiber(0, grade) if any(f)}
    assert all(energy(f) == grade for f in truth)
    assert len(truth) <= rich
    assert (word is None and not truth) or word in truth
    print(
        f"p={prime} grade={grade} scale={scale} width={width} raw_degree={degree} "
        f"physical_degree={physical_degree} baseline={float(baseline):.9f} "
        f"rich={float(rich):.9f} natives={len(truth)} exact={rich == len(truth)} "
        f"witness={word} preparation={preparation_work} descent={dict(witness_stats)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-degree", type=int, default=1)
    parser.add_argument("--physical-degree", type=int, default=2)
    parser.add_argument("--medium", action="store_true")
    args = parser.parse_args()
    if args.raw_degree < 1 or args.physical_degree < 1:
        parser.error("degrees must both be positive")
    cases = (
        ((16, 47809, 21588, 8, 500),)
        if args.medium
        else ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100))
    )
    for fixture in cases:
        replay(*fixture, args.raw_degree, args.physical_degree)
