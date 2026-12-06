"""Extract exact affine physical cuts from a nonpositive full prefix response."""

import argparse
from collections import Counter

from congruence_dither_anchors import SplitBall
from flint import fmpq, fmpq_mat
from overflow_physical_polynomial_source import (
    MarkedMoments,
    fit_vector,
    physical_dictionary,
    source_gram,
)
from overflow_regression_cuts import first_overflow
from signed_matrix_electrical_control import cached_response, cross, evaluate
from targeted_polynomial_prefix import (
    candidate_charts,
    chart_suffixes,
    positive_direction,
)


def actual_chart(edges, layer, bridge, terminal, target, word):
    state = (0, 0)
    total = -target
    for i, digit in enumerate(word):
        if i == layer and state != bridge:
            return False
        possible = [(b, h) for a, b, d, h in edges[i] if a == state and d == digit]
        if not possible:
            return False
        assert len(possible) == 1
        state, shift = possible[0]
        total += shift
    return state == terminal and total == 0


def run(fix):
    n, p, omega, grade, cap = fix
    w = tuple((pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n))
    scale, live, raw, _, width = first_overflow(w, p, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    work = Counter()
    edges, catalogue = candidate_charts(raw, live, p, scale, layer, work)
    backend = MarkedMoments(2, 4)
    left = backend.side(edges, layer, work)
    rights = {}
    eps = fmpq(1, 2**24)
    output = []
    for row in catalogue:
        _, end, bridge, target = row[:4]
        if end not in rights:
            rights[end] = backend.side(edges, layer, work, end)
        moment = backend.join(left[bridge], rights[end][bridge], layer, target)

        def loss(mark, k, moment=moment):
            return moment(mark, k + 2) - moment(mark, k)

        features, residual, _ = fit_vector(
            loss, n, 1, physical_dictionary(n, 1), grade, work
        )
        unguarded = residual * source_gram(moment, features) * residual.transpose()
        rref, r = unguarded.rref()
        if not r:
            continue
        active = [next(j for j in range(n) if rref[i, j]) for i in range(r)]
        basis = fmpq_mat([residual.tolist()[i] for i in active])
        signed = -(basis * source_gram(loss, features) * basis.transpose()) / grade
        if positive_direction(signed) is not None:
            continue
        plausible = [
            i
            for i in range(r)
            if grade * (eps - signed[i, i]) < 1 and unguarded[active[i], active[i]] >= 1
        ]
        if not plausible:
            continue
        work["attempts"] += 1
        inverse = fmpq_mat(
            [[eps * int(i == j) - signed[i, j] for j in range(r)] for i in range(r)]
        ).inv()
        vectors = [fmpq_mat([co]) for co in basis.tolist()]
        marks = [[cross(a, b, features, grade) for b in vectors] for a in vectors]
        union = {tag: 1 for row in marks for poly in row for tag in poly}
        suffix = chart_suffixes(backend, edges, layer, bridge, end, union, work)
        tape = cached_response(edges, n, layer, bridge, marks, suffix, inverse, work)
        q = evaluate(tape[0][0, 0], (), -target, r)
        if positive_direction(q + signed) is not None:
            work["positive_responses"] += 1
            continue
        cut = [active[i] for i in plausible]
        output.append((end, bridge, target, cut))
        work["new_integer_rows"] += len(cut)
    truth = {x for x in SplitBall(p, w, grade).fiber(0, grade) if any(x)}
    occupied = 0
    for end, bridge, target, cut in output:
        selected = [
            f for f in truth if actual_chart(edges, layer, bridge, end, target, f)
        ]
        assert all(all(f[i] == 0 for i in cut) for f in selected)
        if selected:
            occupied += 1
            print(
                f"nonempty failed-chart cut: {(end, bridge, target)} -> f{cut}=0, "
                f"verified original count {len(selected)}"
            )
    print(
        f"p={p}, width={width}, tested={work['attempts']}, "
        f"response positive={work['positive_responses']}, "
        f"cut charts={len(output)}, occupied={occupied}, work={dict(work)}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, default=0)
    args = parser.parse_args()
    run(
        ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100), (16, 47809, 21588, 8, 500))[
            args.case
        ]
    )
