"""Exact occupied-chart cuts from the penalized-foreign moment span."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt, lcm

from congruence_dither_anchors import SplitBall
from exact_svp import ldl
from flint import fmpq, fmpq_mat, fmpz_mat
from folded_anchor_windows import reduce_rows
from overflow_physical_polynomial_source import (
    MarkedMoments,
    physical_dictionary,
    source_gram,
)
from overflow_regression_cuts import first_overflow
from overflow_schur_cuts import nuisance_pivots, submatrix
from targeted_polynomial_prefix import candidate_charts, positive_direction


def fit(moment, n, affine):
    def loss(mark, order):
        return moment(mark, order + 2) - moment(mark, order)

    known = [((i,), 0) for i in range(n)]
    if affine:
        known.append(((), 0))
    nuisance = [
        (mark, 1)
        for mark in physical_dictionary(n, 1)
        if loss(tuple(sorted(mark + mark)), 2)
    ]
    features = known + nuisance
    d = len(known)
    gram = source_gram(loss, features)
    bases = nuisance_pivots(gram, d)
    width = d + len(bases)
    vectors = [[int(i == j) for j in range(width)] for i in range(d)]
    if bases:
        values = -(
            submatrix(gram, list(range(d)), bases) * submatrix(gram, bases, bases).inv()
        )
        for i, row in enumerate(vectors):
            row[d:] = [values[i, j] for j in range(len(bases))]
    chosen = list(range(d)) + bases
    return ([features[i] for i in chosen], fmpq_mat(vectors))


def form(fitted, features, moment):
    return fitted * source_gram(moment, features) * fitted.transpose()


def native_affine_support(matrix, weights, prime, affine):
    denominator = lcm(*(int(v.q) for row in matrix.tolist() for v in row))
    columns = fmpz_mat(
        [[int(v.p * denominator // v.q) for v in row] for row in matrix.tolist()]
    )
    transformed, change = columns.hnf(transform=True)
    rank = transformed.rank()
    assert transformed == change * columns and abs(change.det()) == 1
    basis = [[int(v) for v in row] for row in change.inv().transpose().tolist()[:rank]]
    labels = [sum(a * b for a, b in zip(row, weights)) % prime for row in basis]
    if any(labels):
        pivot = next(i for i, value in enumerate(labels) if value)
        anchor = basis[pivot]
        scale = pow(labels[pivot], -1, prime)
        basis = [
            [prime * a for a in row]
            if i == pivot
            else [a - (value * scale % prime) * b for a, b in zip(row, anchor)]
            for i, (value, row) in enumerate(zip(labels, basis))
        ]
    assert all(sum(a * b for a, b in zip(row, weights)) % prime == 0 for row in basis)
    if not affine:
        return [0] * len(weights), basis
    if not basis:
        return None
    height = fmpz_mat([[row[-1]] for row in basis])
    projected, transform = height.hnf(transform=True)
    if projected[0, 0] != 1:
        return None
    assert all(not projected[i, 0] for i in range(1, len(basis)))
    mapped = [[int(v) for v in row] for row in (transform * fmpz_mat(basis)).tolist()]
    assert mapped[0][-1] == 1 and all(not row[-1] for row in mapped[1:])
    return mapped[0][:-1], [row[:-1] for row in mapped[1:]]


def all_through(base, rows, cap, work):
    if not rows:
        work["physical_nodes"] += 1
        return {tuple(base)} if sum(v * v for v in base) == cap else set()
    rows = reduce_rows(rows, 0.99)
    rank = len(rows)
    g = [[sum(a * b for a, b in zip(u, v)) for v in rows] for u in rows]
    linear = [sum(a * b for a, b in zip(base, row)) for row in rows]
    center = -fmpq_mat(g).inv() * fmpq_mat([[v] for v in linear])
    c = [Fraction(int(center[i, 0].p), int(center[i, 0].q)) for i in range(rank)]
    remaining = Fraction(cap - sum(v * v for v in base)) - sum(
        a * b for a, b in zip(linear, c)
    )
    if remaining < 0:
        return set()
    lower, lengths = ldl(g)
    coordinates = [0] * rank
    answers = set()

    def descend(i, budget):
        work["physical_nodes"] += 1
        if i < 0:
            if not budget:
                answer = tuple(
                    v + sum(k * row[j] for k, row in zip(coordinates, rows))
                    for j, v in enumerate(base)
                )
                assert sum(v * v for v in answer) == cap
                answers.add(answer)
            return
        shift = -c[i] + sum(
            lower[j][i] * (coordinates[j] - c[j]) for j in range(i + 1, rank)
        )
        limit = budget / lengths[i]
        den, num = shift.denominator, shift.numerator
        radius = isqrt(limit.numerator * den**2 // limit.denominator)
        lo = -((radius + num) // den)
        hi = (radius - num) // den
        for value in range(lo, hi + 1):
            coordinates[i] = value
            descend(i - 1, budget - lengths[i] * (value + shift) ** 2)

    descend(rank - 1, remaining)
    return answers


def original_chart(edges, layer, bridge, end, target, word):
    at, score = (0, 0), -target
    for i, digit in enumerate(word):
        if i == layer and at != bridge:
            return False
        steps = [(b, raw) for a, b, d, raw in edges[i] if a == at and d == digit]
        if not steps:
            return False
        assert len(steps) == 1
        at, change = steps[0]
        score += change
    return at == end and score == 0


def multiply(first, second):
    result = defaultdict(fmpq)
    for (mark, order), weight in first.items():
        for (other, power), value in second.items():
            result[tuple(sorted(mark + other)), order + power] += weight * value
    return {key: value for key, value in result.items() if value}


def regularization_bound(fit, features, signed, support, moment):
    """One exact fourth-moment test suffices to certify Q_epsilon <= -signed."""
    e = -signed
    reduced, rank = support.rref()
    if rank == 0 or e.rank() != rank:
        return None
    indices = [
        next(j for j in range(support.ncols()) if reduced[i, j]) for i in range(rank)
    ]
    compressed = submatrix(e, indices, indices)
    vectors = [
        {key: value for key, value in zip(features, row) if value}
        for row in fit.tolist()
    ]
    norm = defaultdict(fmpq)
    for vector in vectors:
        for key, value in multiply(vector, vector).items():
            norm[key] += value
    weight = multiply(norm, {((), 0): 1, ((), 2): -2, ((), 4): 1})
    entries = []
    for i in indices:
        row = []
        for j in indices:
            poly = multiply(multiply(vectors[i], vectors[j]), weight)
            row.append(
                sum(
                    value * moment(mark, order) for (mark, order), value in poly.items()
                )
            )
        entries.append(row)
    squares = fmpq_mat(entries)
    inv_product = compressed.inv() * squares
    epsilon = sum(inv_product[i, i] for i in range(rank))
    assert epsilon > 0
    assert positive_direction(squares - epsilon * compressed) is None
    return epsilon


def run(affine, regularized):
    n, p, omega, grade, cap = 8, 353, 36, 6, 45
    w = tuple((pow(omega, j, p) + p // 2) % p - p // 2 for j in range(n))
    scale, live, raw, _, width = first_overflow(w, p, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    work = Counter()
    edges, bank = candidate_charts(raw, live, p, scale, layer, work)
    backend = MarkedMoments(2, 6)
    left = backend.side(edges, layer, work)
    right = {}
    cuts = []
    seen = set()
    for row in bank:
        _, end, bridge, target = row[:4]
        if end not in right:
            right[end] = backend.side(edges, layer, work, end)
        moment = backend.join(left[bridge], right[end][bridge], layer, target)
        features, fitted = fit(moment, n, affine)

        def guard(m, k, moment=moment):
            return moment(m, k) - moment(m, k + 2)

        def foreign(m, k, moment=moment):
            return moment(m, k + 4) - moment(m, k + 2)

        signed = form(fitted, features, guard)
        if positive_direction(signed) is not None:
            continue
        work["negative_charts"] += 1
        support = form(fitted, features, foreign)
        earlier = form(fitted, features, moment).rank()
        after = support.rank()
        if after >= earlier:
            continue
        new = native_affine_support(support, w, p, affine)
        priced = all_through(*new, grade, work) if new is not None else set()
        got = {
            f for f in priced if original_chart(edges, layer, bridge, end, target, f)
        }
        if regularized and after:
            high = MarkedMoments(4, 8)
            high_left = high.side(edges, layer, work)[bridge]
            high_right = high.side(edges, layer, work, end)[bridge]
            high_moment = high.join(high_left, high_right, layer, target)
            estimate = regularization_bound(
                fitted, features, signed, support, high_moment
            )
            if estimate is not None:
                work["nonpositive_regularized"] += 1
                if got:
                    print(
                        f"populated full-depth response certified nonpositive "
                        f"for epsilon >= {float(estimate):.9f}"
                    )
        cuts.append((end, bridge, target, earlier, after, got))
        seen |= got
    # Independent physical audit starts after all measured cuts and prices.
    truth = {f for f in SplitBall(p, w, grade).fiber(0, grade) if any(f)}
    assert len(truth) == 16 and all(sum(v * v for v in f) == grade for f in truth)
    for end, bridge, target, old, new, got in cuts:
        expected = {
            f for f in truth if original_chart(edges, layer, bridge, end, target, f)
        }
        assert got == expected
        if got:
            print(
                f"chart={(end, bridge, target)} rank {old}->{new}, original={sorted(got)}"
            )
    assert seen
    print(
        f"p={p}, grade={grade}, width={width}, affine={affine}, all strict cuts={len(cuts)}, "
        f"native words from cuts={len(seen)}, independent total={len(truth)}, paid={dict(work)}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--affine", action="store_true")
    parser.add_argument("--regularized", action="store_true")
    args = parser.parse_args()
    run(args.affine, args.regularized)
