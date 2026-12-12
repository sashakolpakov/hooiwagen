"""Read a native word or a simultaneous support cut using raw-power marks."""

import argparse
from collections import Counter
from functools import cache

from congruence_dither_anchors import SplitBall
from flint import fmpq, fmpq_mat
from overflow_physical_polynomial_source import (
    MarkedMoments,
    fit_vector,
    physical_dictionary,
    source_gram,
)
from overflow_regression_cuts import first_overflow
from signed_failed_ellipsoid_cuts import actual_chart
from targeted_polynomial_prefix import (
    candidate_charts,
    compile_marker,
    descend,
    positive_direction,
)


def native_constraints(covariance, size):
    """Restrict the annihilator to the leading block of an actual native word."""
    reduced, rank = covariance.rref()
    width = covariance.ncols()
    pivots = [next(i for i in range(width) if reduced[j, i]) for j in range(rank)]
    rows = []
    for j in range(width):
        if j in pivots:
            continue
        row = [fmpq(int(i == j)) for i in range(size)]
        for i, pivot in enumerate(pivots):
            if pivot >= size:
                break
            row[pivot] = -reduced[i, j]
        rows.append(row)
    if not rows:
        return []
    reduced, rank = fmpq_mat(rows).rref()
    return reduced.tolist()[:rank]


def stack(features, fit, degree):
    input_width = fit.ncols()
    output_width = fit.nrows()
    shifted = [(mark, d + j) for j in range(degree + 1) for mark, d in features]
    block_diagonal = fmpq_mat((degree + 1) * output_width, len(shifted))
    for j in range(degree + 1):
        for row in range(output_width):
            for col in range(input_width):
                block_diagonal[j * output_width + row, j * input_width + col] = fit[
                    row, col
                ]
    return shifted, block_diagonal


def run(n, prime, omega, grade, cap, degree):
    weights = tuple(
        (pow(omega, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, raw, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    work = Counter()
    edges, candidates = candidate_charts(raw, live, prime, scale, layer, work)
    backend = MarkedMoments(2, 6 + 2 * degree)
    left = backend.side(edges, layer, work)
    rights = {}
    found = []
    for _, terminal, bridge, target in candidates:
        if terminal not in rights:
            rights[terminal] = backend.side(edges, layer, work, terminal)
        moment = backend.join(left[bridge], rights[terminal][bridge], layer, target)

        @cache
        def loss(mark, j, moment=moment):
            return moment(mark, j + 2) - moment(mark, j)

        @cache
        def foreign(mark, j, loss=loss):
            return loss(mark, j + 2)

        features, fit, _ = fit_vector(
            loss, n, 1, physical_dictionary(n, 1), grade, work
        )
        base_loss = fit * source_gram(loss, features) * fit.transpose()
        if positive_direction(-base_loss) is not None:
            continue
        work["base_failures"] += 1
        base_support = fit * source_gram(foreign, features) * fit.transpose()
        shifted, expanded = stack(features, fit, degree)
        signed = -(expanded * source_gram(loss, shifted) * expanded.transpose())
        direction = positive_direction(signed)
        if direction is not None:
            work["stack_positive"] += 1
            mass = (direction * signed * direction.transpose())[0, 0]
            marker = compile_marker(shifted, direction * expanded, 1, ((0, 1), (2, -1)))
            word = descend(
                backend,
                edges,
                layer,
                bridge,
                terminal,
                target,
                marker,
                mass,
                work,
                True,
            )
            found.append((terminal, bridge, target, word, [], n - base_support.rank()))
            continue

        support = expanded * source_gram(foreign, shifted) * expanded.transpose()
        constraints = native_constraints(support, n)
        base_codim = n - base_support.rank()
        assert len(constraints) >= base_codim
        if len(constraints) > base_codim:
            work["stack_strict_support"] += 1
            found.append((terminal, bridge, target, None, constraints, base_codim))

    # Independent audit after all chart decisions have been made.
    truth = {
        word for word in SplitBall(prime, weights, grade).fiber(0, grade) if any(word)
    }
    for terminal, bridge, target, word, constraints, base_codim in found:
        native = [
            v for v in truth if actual_chart(edges, layer, bridge, terminal, target, v)
        ]
        if word is not None:
            assert word in native
            print(f"p={prime} chart={(terminal, bridge, target)} new word={word}")
        else:
            for v in native:
                assert all(
                    sum(a * b for a, b in zip(row, v, strict=True)) == 0
                    for row in constraints
                )
            if native:
                work["stack_occupied_strict"] += 1
                print(
                    f"p={prime} chart={(terminal, bridge, target)} codim={base_codim}->{len(constraints)} natives={len(native)}"
                )
    print(
        f"p={prime} width={width} degree={degree} audit={len(truth)} work={dict(work)}",
        flush=True,
    )
    return work


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=1)
    parser.add_argument("--control-337", action="store_true")
    args = parser.parse_args()
    if args.degree < 1:
        parser.error("degree must be positive")
    if args.control_337:
        run(8, 337, 191, 6, 45, args.degree)
    else:
        assert run(8, 353, 36, 6, 45, args.degree)["stack_positive"] >= 2
