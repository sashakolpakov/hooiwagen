"""Certified integer affine equations from a weighted polynomial upper bound."""

import argparse
from collections import Counter
from math import comb

from affine_residual_carry_search import affine_walk, compile_flag
from congruence_dither_anchors import SplitBall, energy
from flint import fmpq, fmpq_mat
from overflow_difference_jets import (
    ChildMoments,
    block_gram,
    constant_kernel,
    reduce_equations,
)
from overflow_regression_cuts import (
    affine_native_chart,
    chart_path,
    first_overflow,
    terminal_targets,
)


def submatrix(matrix, rows, columns):
    return fmpq_mat([[matrix[i, j] for j in columns] for i in rows])


def nuisance_pivots(gram, size):
    high = list(range(size, gram.nrows()))
    reduced, rank = submatrix(gram, high, high).rref()
    return [
        high[next(j for j in range(len(high)) if reduced[i, j])] for i in range(rank)
    ]


def schur_bound(joint, degree):
    """Upper Gram of the zero-discrepancy fiber after all polynomial fits."""
    size = len(joint[0])
    upper = fmpq_mat(joint[0])
    if not degree:
        return upper
    gram = block_gram(joint, degree)
    selected = nuisance_pivots(gram, size)
    if selected:
        cross = submatrix(gram, range(size), selected)
        upper -= cross * submatrix(gram, selected, selected).inv() * cross.transpose()
    return upper


def rounded_dual_rows(upper):
    n = upper.nrows()
    metric = fmpq_mat(upper.tolist())
    for i in range(n):
        metric[i, i] += fmpq(1, 2 ** (4 * n + 8))
    integral, _ = metric.numer_denom()
    _, change = integral.lll(rep="gram", gram="exact", delta=0.99, transform=True)
    rows = []
    for raw in change.tolist():
        row = fmpq_mat([raw])
        bound = (row * upper * row.transpose())[0, 0]
        assert bound >= 0
        if 0 < bound < 1:
            rows.append(raw)
    return rows


def power_sums(length, degrees):
    values = []
    for k in range(degrees + 1):
        quotient, rem = divmod(
            length ** (k + 1) - sum(comb(k + 1, j) * x for j, x in enumerate(values)),
            k + 1,
        )
        assert not rem
        values.append(quotient)
    return values


def separated_windows():
    """Both raw supports are huge and exact degree-36 cancellation is impossible."""
    n, order = 1 << 24, 36
    raw = power_sums(n, 2 * order)
    shifted = [
        sum(comb(k, j) * (3 * n) ** (k - j) * raw[j] for j in range(k + 1))
        for k in range(2 * order + 1)
    ]
    false = [
        2 * sum((-1) ** j * comb(k, j) * shifted[k - j] * raw[j] for j in range(k + 1))
        for k in range(2 * order + 1)
    ]
    # The chosen coordinate is zero on the valid left window, and ±1 on
    # every far-left key. So its scalar component is orthogonal to the
    # constant component at every jet degree, and sees only false pairs.
    moments = [[[value]] for value in false]
    upper = schur_bound(moments, order)[0, 0]
    assert 0 < upper < 1
    assert constant_kernel(moments, order) == []
    print(
        f"Separated windows: {2 * n - 1} distinct violating differences, cost upper {float(upper):.9g} at degree {order}.",
        flush=True,
    )


def native_replay(n, prime, root, grade, cap, degree):
    weights = tuple(
        (pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, edges, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    graph = [{(a, d): (b, e) for a, b, d, e in arcs} for arcs in edges]
    stats = Counter()
    backend = ChildMoments(n + 1, 2 * degree)
    prefix = backend.side(edges, layer, stats)
    metric = [fmpq(1)] * n
    total = Counter()
    output = set()
    for terminal, target in terminal_targets(edges, prime, scale):
        suffix = backend.side(edges, layer, stats, terminal)
        for bridge in sorted(prefix.keys() & suffix.keys()):
            stats["charts"] += 1
            joint = backend.product(
                prefix[bridge], backend.shift(suffix[bridge], target)
            )
            exact = constant_kernel(joint, degree)
            fresh = rounded_dual_rows(schur_bound(joint, degree))
            combined = reduce_equations(exact + fresh)
            total[len(combined) - len(exact)] += 1
            affine = affine_native_chart(combined, weights, prime)
            if affine is None:
                stats["empty"] += 1
                continue
            origin, basis = affine
            flag = compile_flag(basis, metric)
            for word, _ in affine_walk(flag, origin, metric, grade, stats):
                if energy(word) == grade and chart_path(
                    word, layer, bridge, terminal, target, graph
                ):
                    output.add(word)
    truth = {
        word for word in SplitBall(prime, weights, grade).fiber(0, grade) if any(word)
    }
    assert output == truth and all(energy(word) == grade for word in truth)
    print(
        f"p={prime} scale={scale} width={width} degree={degree} native={len(output)} new ranks={dict(sorted(total.items()))} work={dict(stats)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=2)
    parser.add_argument("--wide-control", action="store_true")
    args = parser.parse_args()
    if args.wide_control:
        separated_windows()
    for fixture in ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100)):
        native_replay(*fixture, args.degree)
