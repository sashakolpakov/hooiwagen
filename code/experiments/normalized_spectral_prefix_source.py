"""Price actual prefixes with the invariant normalized source metric."""

import argparse
from collections import Counter

from congruence_dither_anchors import SplitBall
from determinant_slack_profile import exact_sqrt, mul_matrix
from flint import fmpq, fmpq_mat
from overflow_difference_jets import ChildMoments, block_gram
from overflow_vector_source import polynomial_fit, suffix_tape, trace
from spectral_chart_priority import InputCharts, priority, real_gram


def prefix_covariance(backend, degree, fit, suffix, prefix, discrepancy):
    moments = backend.shift(suffix, discrepancy)
    for site, digit in enumerate(prefix):
        if digit:
            moments = backend.move(moments, site, digit, 0)
    size = backend.size
    offset = 1 + size
    joint = [
        [row[offset + j * size : offset + (j + 1) * size] for j in range(size)]
        for row in moments
    ]
    return fit * block_gram(joint, degree) * fit.transpose()


def chart_fits(data, upgrades, work):
    marks = []
    for degree in sorted({data.base, data.upgrade}):
        backend = ChildMoments(data.n + 1, 2 * degree)
        prefix = None
        for terminal, target in data.terminals:
            local = [
                (bridge, mark)
                for mark in data.baseline
                for t, s, bridge in [mark]
                if t == terminal
                and s == target
                and (data.upgrade if mark in upgrades else data.base) == degree
            ]
            if not local:
                continue
            if prefix is None:
                prefix = backend.side(data.edges, data.layer, work)
            suffix = backend.side(data.edges, data.layer, work, terminal)
            for bridge, _ in local:
                joint = backend.product(
                    prefix[bridge], backend.shift(suffix[bridge], target)
                )
                fit, matrix = polynomial_fit(joint, degree, list(range(data.n)))
                work["refits"] += 1
                marks.append((backend, degree, fit, bridge, terminal, target, matrix))
    return marks


def lift(data, marks, routes, metric, threshold, counters, weight=None, allowed=None):
    if weight is None:
        weight = lambda covariance: trace(metric * covariance)
    if allowed is None:
        allowed = lambda cost: cost >= threshold
    answer = set()
    for backend, degree, fit, bridge, terminal, target, matrix in marks:
        root_weight = weight(matrix)
        if not allowed(root_weight):
            continue
        tape = suffix_tape(backend, data.edges, bridge, terminal, data.layer, counters)
        active = [((0, 0), (), -target, root_weight)]
        assert (
            weight(prefix_covariance(backend, degree, fit, tape[0][0, 0], (), -target))
            == root_weight
        )
        for i in range(data.n):
            next_active = []
            for start, prefix, old_discrepancy, old_weight in active:
                child_mass = old_weight - old_weight
                for end, digit, error in routes[i].get(start, ()):
                    if end not in tape[i + 1] or (i == data.layer and start != bridge):
                        continue
                    child = prefix + (digit,)
                    discrepancy = old_discrepancy + error
                    counters["prefix_prices"] += 1
                    cost = weight(
                        prefix_covariance(
                            backend, degree, fit, tape[i + 1][end], child, discrepancy
                        )
                    )
                    child_mass += cost
                    if allowed(cost):
                        next_active.append((end, child, discrepancy, cost))
                assert child_mass == old_weight
            active = next_active
        for _, word, discrepancy, cost in active:
            counters["leaf_prices"] += 1
            if discrepancy == 0:
                assert allowed(cost) and sum(x * x for x in word) == data.grade
                assert sum(x * w for x, w in zip(word, data.weights)) % data.p == 0
                answer.add(word)
    return answer


def run(data, upgraded):
    if upgraded:
        selected, path, selection = priority(data, "determinant lazy")
        upper = path[-1]
        assert data.covered(upper)
    else:
        selected, selection, upper = (), {}, data.current
    work = Counter()
    marks = chart_fits(data, set(selected), work)
    total_matrix = sum((row[-1] for row in marks), fmpq_mat(data.n, data.n))
    assert real_gram(total_matrix) == upper
    geometric = exact_sqrt(data.norm_sq(upper)) / data.p
    g = mul_matrix(upper, data.cyclotomic).inv()
    assert trace(g * total_matrix) == 2 * data.n
    # The threshold choice is exact as a rational power test on the determinant.
    # Use a dyadic multiple of 1/4096, measured within 1/4096 of the limit.
    denom, lo, hi = 4096, 0, 4097
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if fmpq(mid, denom) ** (data.n // 2) * geometric <= 1:
            lo = mid
        else:
            hi = mid
    threshold = fmpq(lo, denom)
    assert threshold > 0
    raw = fmpq_mat(
        [[fmpq(int(i == j), data.grade) for j in range(data.n)] for i in range(data.n)]
    )
    routes = []
    for arcs in data.edges:
        route = {}
        for start, end, digit, error in arcs:
            route.setdefault(start, []).append((end, digit, error))
        routes.append(route)
    print(
        f"p={data.p} upgrades={len(selected)} det(W)/p={float(geometric):.8f} "
        f"selection={selection} refit={dict(work)}"
    )
    outputs = []
    for desc, metric, bound in (
        ("raw grade", raw, fmpq(1)),
        ("normalized spectral", g, threshold),
    ):
        counters = Counter()
        result = lift(data, marks, routes, metric, bound, counters)
        outputs.append(result)
        print(
            f"{desc}: total={float(trace(metric * total_matrix)):.8f}, threshold={bound}, "
            f"found={len(result)}, work={dict(counters)}"
        )
    truth = {
        w
        for w in SplitBall(data.p, data.weights, data.grade).fiber(0, data.grade)
        if any(w)
    }
    assert all(output == truth for output in outputs) and len(truth) == 2 * data.n


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=int, nargs="?", default=0)
    parser.add_argument("--baseline", action="store_true")
    args = parser.parse_args()
    cases = [(8, 337, 191, 6, 45, 1, 2), (16, 1153, 194, 4, 100, 2, 3)]
    run(InputCharts(*cases[args.case]), not args.baseline)
