"""Exact per-chart angular weights on a controlled native overflow envelope."""

from collections import Counter

from congruence_dither_anchors import SplitBall
from exact_svp import ldl
from flint import arb, fmpq, fmpq_mat
from normalized_spectral_prefix_source import prefix_covariance
from overflow_difference_jets import ChildMoments, block_gram
from overflow_vector_source import polynomial_fit, suffix_tape, trace
from spectral_chart_priority import InputCharts, real_gram


def column(values):
    return fmpq_mat([[v] for v in values])


def rational_gram(matrix):
    from fractions import Fraction

    return [
        [
            Fraction(int(matrix[i, j].p), int(matrix[i, j].q))
            for j in range(matrix.ncols())
        ]
        for i in range(matrix.nrows())
    ]


def choose_metric(v, comparison, eye):
    base = 2 * eye
    written = column([v[i, 0] for i in range(v.nrows())])
    if (written.transpose() * comparison * written)[0, 0] >= 0:
        return base
    projector = (
        eye - (written * written.transpose()) / (written.transpose() * written)[0, 0]
    )
    scale = 2
    while True:
        candidate = scale * projector
        try:
            ldl(rational_gram(candidate - comparison))
        except ValueError:
            scale *= 2
            continue
        if trace(candidate * v) < trace(base * v):
            return candidate
        return base


def source(data, marks, threshold):
    results = set()
    counters = Counter()
    routes = []
    for arcs in data.edges:
        route = {}
        for a, b, digit, error in arcs:
            route.setdefault(a, []).append((b, digit, error))
        routes.append(route)
    for backend, fit, bridge, terminal, target, covariance, metric in marks:
        root_weight = trace(metric * covariance)
        if root_weight < threshold:
            continue
        suffix = suffix_tape(
            backend, data.edges, bridge, terminal, data.layer, counters
        )
        active = [((0, 0), (), -target, root_weight)]
        for i in range(data.n):
            nxt = []
            for start, prefix, old, full_weight in active:
                total = fmpq(0)
                for end, digit, error in routes[i].get(start, ()):
                    if end not in suffix[i + 1] or (
                        i == data.layer and start != bridge
                    ):
                        continue
                    child = prefix + (digit,)
                    discrepancy = old + error
                    cov = prefix_covariance(
                        backend, 1, fit, suffix[i + 1][end], child, discrepancy
                    )
                    weight = trace(metric * cov)
                    counters["prefix_prices"] += 1
                    total += weight
                    if weight >= threshold:
                        nxt.append((end, child, discrepancy, weight))
                assert total == full_weight
            active = nxt
        for _, word, discrepancy, _ in active:
            counters["leaf_checks"] += 1
            if discrepancy == 0:
                assert sum(x * w for x, w in zip(word, data.weights)) % data.p == 0
                assert sum(x * x for x in word) == data.grade
                results.add(word)
    return results, counters


def run():
    n, p, omega, e, cap = 8, 337, 191, 6, 45
    data = InputCharts(n, p, omega, e, cap)
    eye = fmpq_mat([[int(i == j) for j in range(n)] for i in range(n)])
    comparison = 2 * eye
    comparison[0, 0] = 2 - n
    assert trace(comparison) == n
    assert real_gram(comparison)[0] == fmpq(1, 2)
    assert real_gram(comparison).degree() == 0
    backend = ChildMoments(n + 1, 2)
    work = Counter()
    before = fmpq_mat(n, n)
    after = fmpq_mat(n, n)
    prefix = backend.side(data.edges, data.layer, work)
    total = fmpq(0)
    marks = []
    polluted = 0
    resolved = 0
    for terminal, target in data.terminals:
        suffix = backend.side(data.edges, data.layer, work, terminal)
        for bridge in sorted(prefix.keys() & suffix.keys()):
            joint = backend.product(
                prefix[bridge], backend.shift(suffix[bridge], target)
            )
            fit, base = polynomial_fit(joint, 1, list(range(n)))
            before += base
            if polluted < n and joint[2][-1][-1]:
                u = [0] * n
                u[0] = 2
                if polluted:
                    u[polluted] = 1
                polluted += 1
                for i, value in enumerate(u):
                    fit[i, 2 * n + 1] += (1 << 80) * value
            observed = fit * block_gram(joint, 1) * fit.transpose()
            after += observed
            metric = choose_metric(observed, comparison, eye)
            resolved += int(metric != 2 * eye)
            total += trace(metric * observed)
            marks.append((backend, fit, bridge, terminal, target, observed, metric))
    assert polluted == n and resolved >= n
    # One signed orbit has total comparator weight 2*n*e. At least one of
    # its 2*n words must have actual chosen weight >= e.
    output, source_work = source(data, marks, e)
    truth = {word for word in SplitBall(p, data.weights, e).fiber(0, e) if any(word)}
    assert len(truth) == 2 * n and output and output <= truth
    det = after.det() / p**2
    cyclic = data.norm_sq(real_gram(after)) / p**2
    assert det > 2 ** (100 * n) and cyclic > 2 ** (100 * n)
    assert total < 100 * (2 * n * e)
    print(f"polluted independent directions={polluted}, angular choices={resolved}")
    print(
        f"full determinant log2 ratio per dimension={(arb(det).log() / (n * arb(2).log())).str(10)}"
    )
    print(
        f"cyclic determinant log2 ratio per dimension={(arb(cyclic).log() / (n * arb(2).log())).str(10)}"
    )
    print(
        f"actual metric total={float(total):.8f}, orbit lower={2 * n * e}, "
        f"prefix work={dict(source_work)}, words={len(output)}/{len(truth)}"
    )
    print(
        f"paid paired tape={dict(work)}, baseline full trace={float(trace(before)):.8f}"
    )


if __name__ == "__main__":
    run()
