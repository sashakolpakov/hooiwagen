"""Fit a sparse piecewise correction on a genuinely failed signed chart."""

from collections import Counter
from itertools import combinations, product

from cached_sparse_signed_predictors import SparsePinTape
from congruence_dither_anchors import SplitBall, energy
from flint import fmpq, fmpq_mat
from overflow_physical_polynomial_source import (
    MarkedMoments,
    fit_vector,
    physical_dictionary,
    source_gram,
)
from overflow_regression_cuts import first_overflow
from targeted_polynomial_prefix import (
    candidate_charts,
    compile_marker,
    descend,
    positive_direction,
)


def run():
    n, p, omega, grade, cap = 16, 641, 160, 4, 100
    w = tuple((pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n))
    scale, live, raw, _, width = first_overflow(w, p, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    work = Counter()
    edges, catalogue = candidate_charts(raw, live, p, scale, layer, work)
    _, end, bridge, target = next(
        row[:4] for row in catalogue if row[1:4] == ((4, 1), (2, 64), 0)
    )
    emit = MarkedMoments(2, 4)

    def chart_moment(ne):
        left = emit.side(ne, layer, work).get(bridge)
        right = emit.side(ne, layer, work, end).get(bridge)
        return (
            emit.join(left, right, layer, target)
            if left is not None and right is not None
            else None
        )

    moment = chart_moment(edges)

    def original_loss(mark, k):
        return moment(mark, k + 2) - moment(mark, k)

    features, residual, _ = fit_vector(
        original_loss, n, 1, physical_dictionary(n, 1), grade, work
    )
    signed = (
        -(residual * source_gram(original_loss, features) * residual.transpose())
        / grade
    )
    assert positive_direction(signed) is None

    digits = [sorted({d for _, _, d, _ in arcs}) for arcs in edges]
    old_rows = residual.tolist()
    cache = SparsePinTape(edges, layer, bridge, end, target, work)
    chosen = None
    for count in (1, 2):
        for positions in combinations(range(n), count):
            gain = fmpq_mat(n, n)
            pieces = []
            for pattern in product(*(digits[i] for i in positions)):
                work["pattern_queries"] += 1
                m = cache.moment(positions, pattern)
                if m is None:
                    continue
                q = m((), 4) - m((), 2)
                a = residual * fmpq_mat(
                    [[m(mark, k + 3) - m(mark, k + 1)] for mark, k in features]
                )
                if q:
                    gain += (a * a.transpose()) / (q * grade)
                else:
                    assert not a
                pieces.append((q, a, pattern))
            work["position_sets"] += 1
            direction = positive_direction(signed + gain)
            if direction is not None:
                chosen = positions, pieces, direction
                break
        if chosen is not None:
            break
    assert chosen is not None
    positions, pieces, direction = chosen
    threshold = fmpq(0)
    word = None
    for q, a, pattern in pieces:
        pins = dict(zip(positions, pattern))
        local_edges = [
            [arc for arc in arcs if i not in pins or arc[2] == pins[i]]
            for i, arcs in enumerate(edges)
        ]
        m = chart_moment(local_edges)
        assert m is not None
        symbols = list(features)
        rows = [r.copy() for r in old_rows]
        if ((), 1) not in symbols:
            symbols.append(((), 1))
            for r in rows:
                r.append(fmpq(0))
        at = symbols.index(((), 1))
        if q:
            for i, r in enumerate(rows):
                r[at] -= a[i, 0] / q
        corrected = direction * fmpq_mat(rows)
        mark = compile_marker(symbols, corrected, grade, ((0, 1), (2, -1)))
        value = sum(c * m(b, k) for (b, k), c in mark.items())
        if value <= 0:
            continue
        threshold = value
        word = descend(
            emit, local_edges, layer, bridge, end, target, mark, value, work, True
        )
        break
    assert word is not None and threshold > 0
    truth = {x for x in SplitBall(p, w, grade).fiber(0, grade) if any(x)}
    assert len(truth) == 96 and word in truth and energy(word) == grade
    print(
        f"p={p}, width={width}, sparse positions={positions}, local pattern={pattern}, "
        f"positive signed value={float(threshold):.9g}, word={word}, work={dict(work)}"
    )


if __name__ == "__main__":
    run()
