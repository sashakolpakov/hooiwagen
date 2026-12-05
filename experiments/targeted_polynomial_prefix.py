"""Find a physical lift with a fitted signed marker and one cached prefix tape."""

import argparse
from collections import Counter
from functools import cache

from congruence_dither_anchors import SplitBall, energy
from flint import fmpq, fmpq_mat
from overflow_physical_polynomial_source import (
    MarkedMoments,
    fit_vector,
    merged_mark,
    physical_dictionary,
    source_gram,
)
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_tiled_moments import RangeTape, normalized_edges


def candidate_charts(
    raw_edges, live, prime, scale, bridge_layer, stats, *, include_height=False
):
    edges = normalized_edges(raw_edges, prime, scale)
    reversed_prefix = [
        [(dest, src, digit, raw) for src, dest, digit, raw in row]
        for row in reversed(edges[:bridge_layer])
    ]
    left = RangeTape(reversed_prefix, 0, bridge_layer, (0, 0), 1, 0)
    suffixes = {}
    chosen = []
    for terminal, target in terminal_targets(raw_edges, prime, scale):
        if terminal not in suffixes:
            suffixes[terminal] = RangeTape(
                edges, bridge_layer, len(edges), terminal, 1, 0
            )
        right = suffixes[terminal]
        translated, remainder = divmod(target + prime * terminal[1], scale)
        assert not remainder
        for bridge in sorted(live[bridge_layer]):
            lh = left.suffix.get((0, bridge))
            rh = right.suffix.get((bridge_layer, bridge))
            if lh is None or rh is None:
                continue
            stats["charts"] += 1
            if not lh[0] + rh[0] <= translated <= lh[1] + rh[1]:
                stats["range_exclusions"] += 1
                continue
            height = max(translated - lh[0] - rh[0], lh[1] + rh[1] - translated)
            chart = (lh[2][0] * rh[2][0], terminal, bridge, translated)
            chosen.append(chart + (height,) if include_height else chart)
    stats["range_states"] = len(left.suffix) + sum(
        len(tape.suffix) for tape in suffixes.values()
    )
    return edges, sorted(chosen)


def compile_marker(features, residual, grade, guard):
    """Compress the fitted squared norm times a written discrepancy guard."""
    coeff = residual.transpose() * residual / grade
    entries = {}
    for j, (a, r) in enumerate(features):
        for i, (b, s) in enumerate(features[: j + 1]):
            value = coeff[i, j] if i == j else 2 * coeff[i, j]
            if not value:
                continue
            mark = merged_mark(a, b)
            for degree, multiplicity in guard:
                key = (mark, r + s + degree)
                entries[key] = entries.get(key, fmpq(0)) + multiplicity * value
    return {key: value for key, value in entries.items() if value}


def chart_suffixes(backend, edges, layer, bridge, terminal, marker, stats):
    """Compile only the physical suffix marks that the fixed marker uses."""
    n = len(edges)
    suffix = [None] * (n + 1)
    suffix[n] = {terminal: backend.origin()}
    supports = {mark for mark, _ in marker}
    for site in range(n - 1, -1, -1):
        needed = {tuple(j for j in mark if j >= site) for mark in supports}
        restriction = [
            (mark, mark.count(site), tuple(j for j in mark if j > site))
            for mark in sorted(needed)
        ]
        current = {}
        for source, dest, digit, change in edges[site]:
            if dest not in suffix[site + 1] or (site == layer and source != bridge):
                continue
            stats["suffix_arc_updates"] += 1
            incoming = suffix[site + 1][dest]
            table = current.setdefault(source, {})
            for mark, exponent, tail_mark in restriction:
                row = incoming.get(tail_mark)
                if row is None or (not digit and exponent):
                    continue
                moved = backend.shift(row, change)
                factor = digit**exponent
                into = table.setdefault(mark, [0] * (backend.score_order + 1))
                for k, value in enumerate(moved):
                    into[k] += factor * value
                stats["suffix_mark_updates"] += 1
        suffix[site] = current
    return suffix


def price_prefix(backend, marker, moments, prefix, shift):
    @cache
    def selected(mark):
        factor = 1
        for i in mark:
            if i >= len(prefix):
                break
            factor *= prefix[i]
        tail = tuple(i for i in mark if i >= len(prefix))
        row = moments.get(tail)
        if not factor or row is None:
            return None
        return [factor * value for value in backend.shift(row, shift)]

    total = fmpq(0)
    for (mark, degree), coefficient in marker.items():
        values = selected(mark)
        if values is not None:
            total += coefficient * values[degree]
    return total


def descend(
    backend, edges, layer, bridge, terminal, target, marker, mass, work, signed
):
    tape = chart_suffixes(backend, edges, layer, bridge, terminal, marker, work)
    start = (0, 0)
    assert price_prefix(backend, marker, tape[0][start], (), -target) == mass
    outgoing = []
    for arcs in edges:
        table = {}
        for source, dest, digit, score in arcs:
            table.setdefault(source, []).append((dest, digit, score))
        outgoing.append(table)

    def visit(node, prefix, shift, parent_mass):
        site = len(prefix)
        if site == len(edges):
            assert node == terminal
            work["leaves"] += 1
            if shift == 0:
                assert (parent_mass > 0) if signed else (parent_mass == 1)
                return prefix
            assert not signed
            return None

        choices = []
        for dest, digit, score in outgoing[site].get(node, ()):
            if dest not in tape[site + 1] or (site == layer and node != bridge):
                continue
            extension = prefix + (digit,)
            reading = shift + score
            work["prefix_prices"] += 1
            price = price_prefix(
                backend, marker, tape[site + 1][dest], extension, reading
            )
            choices.append((price, dest, extension, reading))

        assert sum(c[0] for c in choices) == parent_mass
        if signed:
            price, dest, digits, reading = max(choices)
            assert price > 0
            return visit(dest, digits, reading, price)

        for price, dest, digits, reading in sorted(choices, reverse=True):
            assert price >= 0
            if price < 1:
                break
            word = visit(dest, digits, reading, price)
            if word is not None:
                return word
        return None

    return visit(start, (), -target, mass)


def positive_direction(matrix):
    """Find a rational positive direction by exact symmetric elimination."""
    size = matrix.nrows()
    entries = matrix.tolist()
    basis = [[fmpq(int(i == j)) for j in range(size)] for i in range(size)]
    while entries:
        active = range(len(entries))
        for i in active:
            if entries[i][i] > 0:
                return fmpq_mat([basis[i]])
        pivot = next((i for i in active if entries[i][i] < 0), None)
        if pivot is None:
            for i in active:
                for j in range(i):
                    if entries[i][j]:
                        sign = 1 if entries[i][j] > 0 else -1
                        return fmpq_mat(
                            [[x + sign * y for x, y in zip(basis[i], basis[j])]]
                        )
            return None
        keep = [i for i in active if i != pivot]
        divisor = entries[pivot][pivot]
        scales = {i: entries[i][pivot] / divisor for i in keep}
        basis = [
            [x - scales[i] * y for x, y in zip(basis[i], basis[pivot])] for i in keep
        ]
        entries = [
            [entries[i][j] - scales[i] * entries[pivot][j] for j in keep] for i in keep
        ]
    return None


def replay(n, prime, root, grade, cap, degree, physical_degree, signed, angular):
    weights = tuple(
        (pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, raw, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    work = Counter()
    edges, candidates = candidate_charts(raw, live, prime, scale, layer, work)
    dictionary = physical_dictionary(n, physical_degree)
    backend = MarkedMoments(2 * physical_degree, 2 * degree + (2 if signed else 0))
    guard = ((0, 1), (2, -1)) if signed else ((0, 1),)
    left = backend.side(edges, layer, work)
    suffixes = {}
    word = None
    for _, terminal, bridge, target in candidates:
        if terminal not in suffixes:
            suffixes[terminal] = backend.side(edges, layer, work, terminal)
        right = suffixes[terminal]
        moment = backend.join(left[bridge], right[bridge], layer, target)

        def loss(mark, k, paired=moment):
            return paired(mark, k + 2) - paired(mark, k)

        work["chart_fits"] += 1
        features, residual, cost = fit_vector(
            loss if signed else moment, n, degree, dictionary, grade, work
        )
        score = -cost if signed else cost
        if angular and score <= 0:
            work["direction_tests"] += 1
            gram = source_gram(loss, features)
            direction = positive_direction(-(residual * gram * residual.transpose()))
            if direction is not None:
                residual = direction * residual
                score = -(residual * gram * residual.transpose())[0, 0] / grade
                assert score > 0
                work["directional_certificates"] += 1
        if (signed and score <= 0) or (not signed and score < 1):
            continue
        marker = compile_marker(features, residual, grade, guard)
        assert (
            sum(value * moment(mark, d) for (mark, d), value in marker.items()) == score
        )
        work["peak_marker_terms"] = max(work["peak_marker_terms"], len(marker))
        word = descend(
            backend, edges, layer, bridge, terminal, target, marker, score, work, signed
        )
        if word is not None:
            break
    truth = {f for f in SplitBall(prime, weights, grade).fiber(0, grade) if any(f)}
    assert all(energy(f) == grade for f in truth)
    if word is not None:
        assert word in truth
    print(
        f"p={prime} grade={grade} width={width} raw_degree={degree} "
        f"physical_degree={physical_degree} signed={signed} witness={word} "
        f"independent_native_count={len(truth)} work={dict(work)}",
        flush=True,
    )
    return word


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--medium", action="store_true")
    parser.add_argument("--physical-degree", type=int, default=2)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--nonnegative", action="store_true")
    mode.add_argument("--angular", action="store_true")
    args = parser.parse_args()
    if args.physical_degree < 1:
        parser.error("physical degree must be positive")
    cases = (
        ((16, 47809, 21588, 8, 500),)
        if args.medium
        else ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100))
    )
    for fixture in cases:
        replay(*fixture, 1, args.physical_degree, not args.nonnegative, args.angular)
