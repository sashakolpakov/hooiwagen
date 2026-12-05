"""Prepare a marked physical source by fitting every coefficient at once."""

from collections import Counter
from math import comb

from congruence_dither_anchors import SplitBall, energy
from flint import fmpq, fmpq_mat
from overflow_difference_jets import ChildMoments, block_gram
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_schur_cuts import nuisance_pivots, schur_bound, submatrix


def polynomial_fit(joint, degree, marks):
    """Return the fixed residual coefficient matrix and its training mass."""
    gram = block_gram(joint, degree)
    size = len(joint[0])
    pivots = nuisance_pivots(gram, size)
    rows = [[int(i == j) for j in range(gram.nrows())] for i in marks]
    if pivots:
        weights = submatrix(gram, marks, pivots) * submatrix(gram, pivots, pivots).inv()
        for i, row in enumerate(rows):
            for j, pivot in enumerate(pivots):
                row[pivot] = -weights[i, j]
    fit = fmpq_mat(rows)
    return fit, fit * gram * fit.transpose()


def suffix_tape(backend, edges, bridge, terminal, layer, stats):
    """Moments of all remaining suffixes within one actual overflow chart."""
    n = len(edges)
    tape = [None] * (n + 1)
    tape[n] = {terminal: backend.origin(1)}
    for site in range(n - 1, -1, -1):
        states = {}
        for source, dest, digit, error in edges[site]:
            if site == layer and source != bridge:
                continue
            if dest not in tape[site + 1]:
                continue
            stats["conditional_arc_updates"] += 1
            moved = backend.move(tape[site + 1][dest], site, digit, error)
            if source not in states:
                states[source] = moved
                continue
            for output_row, extra_row in zip(states[source], moved):
                for j, value in enumerate(extra_row):
                    output_row[j] += value
        tape[site] = states
    return tape


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def prefix_feature_gram(backend, degree, suffix, prefix, discrepancy_shift):
    moments = backend.shift(suffix, discrepancy_shift)
    for site, digit in enumerate(prefix):
        if digit:
            moments = backend.move(moments, site, digit, 0)
    size = backend.size
    offset = 1 + size
    joint = [
        [row[offset + j * size : offset + (j + 1) * size] for j in range(size)]
        for row in moments
    ]
    return block_gram(joint, degree)


def prefix_weight(backend, degree, fit, suffix, prefix, discrepancy_shift, grade):
    gram = prefix_feature_gram(backend, degree, suffix, prefix, discrepancy_shift)
    return trace(fit * gram * fit.transpose()) / grade


def score_moments(left, right, target, degree):
    """Unmarked alternative at the same degree and on the same words."""
    shifted = [
        sum(comb(k, b) * target ** (k - b) * right[b][0] for b in range(k + 1))
        for k in range(2 * degree + 1)
    ]
    return [
        [
            [
                sum(
                    comb(k, a) * (-1) ** (k - a) * left[a][0] * shifted[k - a]
                    for a in range(k + 1)
                )
            ]
        ]
        for k in range(2 * degree + 1)
    ]


def weighted_descent(
    backend,
    degree,
    fit,
    edges,
    layer,
    bridge,
    terminal,
    target,
    upper,
    grade,
    stats,
):
    if upper < 1:
        return set()
    tape = suffix_tape(backend, edges, bridge, terminal, layer, stats)
    routes = []
    for arcs in edges:
        by_source = {}
        for start, end, digit, error in arcs:
            by_source.setdefault(start, []).append((end, digit, error))
        routes.append(by_source)
    root = (0, 0)
    assert (
        prefix_weight(backend, degree, fit, tape[0][root], (), -target, grade) == upper
    )
    results = set()
    active = [(root, (), -target, upper)]
    for site, outgoing in enumerate(routes):
        next_active = []
        for node, prefix, raw, parent_weight in active:
            children_weight = fmpq(0)
            for nxt, digit, err in outgoing.get(node, ()):
                suffix = tape[site + 1].get(nxt)
                if suffix is None:
                    continue
                if site == layer and node != bridge:
                    continue
                word = prefix + (digit,)
                shift = raw + err
                stats["prefix_prices"] += 1
                price = prefix_weight(backend, degree, fit, suffix, word, shift, grade)
                assert price >= 0
                children_weight += price
                if price >= 1:
                    next_active.append((nxt, word, shift, price))
            assert children_weight == parent_weight
        active = next_active
    for _, word, raw, price in active:
        stats["full_words_checked"] += 1
        if raw == 0:
            assert price == 1
            results.add(word)
    return results


def replay(n, prime, root, grade, cap, degree=2):
    weights = tuple(
        (pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, edges, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    stats = Counter()
    backend = ChildMoments(n + 1, 2 * degree)
    prefix = backend.side(edges, layer, stats)
    matrix = fmpq_mat(n, n)
    scalar_upper = fmpq(0)
    charts = []
    for terminal, target in terminal_targets(edges, prime, scale):
        suffix = backend.side(edges, layer, stats, terminal)
        for bridge in sorted(prefix.keys() & suffix.keys()):
            stats["charts"] += 1
            left, right = prefix[bridge], suffix[bridge]
            joint = backend.product(left, backend.shift(right, target))
            fit, chart_matrix = polynomial_fit(joint, degree, list(range(n)))
            matrix += chart_matrix
            upper = trace(chart_matrix) / grade
            scalar_upper += schur_bound(
                score_moments(left, right, target, degree), degree
            )[0, 0]
            charts.append((fit, bridge, terminal, target, upper))

    upper = trace(matrix) / grade
    max_orbits = int((upper / (2 * n)).floor())
    slack = trace(matrix) / (2 * n) - grade * max_orbits
    norm_sums = []
    if 0 <= slack < fmpq(1, 2):
        for lag in range(n // 2):
            moment = sum(
                (-1) ** (j + lag >= n) * matrix[(j + lag) % n, j] for j in range(n)
            ) / (2 * n)
            norm_sums.append(int((moment + fmpq(1, 2)).floor()))

    output = set()
    for fit, bridge, terminal, target, weight in charts:
        output |= weighted_descent(
            backend,
            degree,
            fit,
            edges,
            layer,
            bridge,
            terminal,
            target,
            weight,
            grade,
            stats,
        )
    assert all(energy(word) == grade for word in output)
    assert all(
        sum(a * b for a, b in zip(word, weights)) % prime == 0 for word in output
    )
    assert len(output) % (2 * n) == 0

    # Independent audit runs only after preparing and following the source.
    truth = {
        word for word in SplitBall(prime, weights, grade).fiber(0, grade) if any(word)
    }
    assert output == truth and max_orbits == len(output) // (2 * n)
    for lag, expected in enumerate(norm_sums):
        total = sum(
            sum(
                (-1) ** (j + lag >= n) * word[j] * word[(j + lag) % n] for j in range(n)
            )
            for word in truth
        )
        assert total == 2 * n * expected
    assert scalar_upper >= upper >= len(output)
    print(
        f"p={prime} grade={grade} degree={degree} scale={scale} width={width}: "
        f"mass={float(upper):.9f} scalar={float(scalar_upper):.9f} "
        f"native={len(output)} normalized={float(len(output) / upper):.8f} "
        f"norm-sum={norm_sums} work={dict(stats)}",
        flush=True,
    )


if __name__ == "__main__":
    replay(8, 337, 191, 6, 45)
    replay(16, 641, 160, 4, 100)
