"""Fit a localized unit-weight mark on the actual overflowing native paths."""

import argparse
from collections import Counter

from congruence_dither_anchors import SplitBall, energy
from flint import fmpq, fmpq_mat
from overflow_difference_jets import ChildMoments, block_gram
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_schur_cuts import submatrix
from overflow_vector_source import polynomial_fit, trace, weighted_descent


def marked_child(backend, edges, layer, order, work, terminal=None):
    """Partition by the first occupied sites in this side's traversal order."""
    states = {
        ((0, 0) if terminal is None else terminal, ()): backend.origin(
            int(terminal is None)
        )
    }
    n = len(edges)
    sites = range(layer) if terminal is None else range(n - 1, layer - 1, -1)
    for site in sites:
        grouped = {}
        for (state, mark), moments in states.items():
            grouped.setdefault(state, []).append((mark, moments))
        nxt = {}
        for source, dest, digit, err in edges[site]:
            start, end, raw = (
                (source, dest, err) if terminal is None else (dest, source, -err)
            )
            for mark, moments in grouped.get(start, ()):
                extended = mark
                if len(mark) < order and digit:
                    extended = mark + ((site, digit),)
                key = end, extended
                moved = backend.move(moments, site, digit, raw)
                work["marked_arc_updates"] += 1
                if key not in nxt:
                    nxt[key] = moved
                else:
                    for total, part in zip(nxt[key], moved):
                        for j, v in enumerate(part):
                            total[j] += v
        states = nxt
    groups = {}
    for (state, mark), moments in states.items():
        groups.setdefault(state, {})[mark] = moments
    return groups


def solve_weighted_mark(covariance, physical):
    """Minimize c^T covariance c on c^T physical=1, exactly over Q."""
    n = len(physical)
    assert any(physical)
    reduced, rank = covariance.rref()
    pivots = [next(j for j in range(n) if reduced[i, j]) for i in range(rank)]
    for free in sorted(set(range(n)) - set(pivots)):
        kernel = [fmpq(int(i == free)) for i in range(n)]
        for i, j in enumerate(pivots):
            kernel[j] = -reduced[i, free]
        reading = sum(a * b for a, b in zip(kernel, physical))
        if reading:
            return [v / reading for v in kernel], fmpq(0)
    local = submatrix(covariance, pivots, pivots)
    values = local.solve(fmpq_mat([[physical[j]] for j in pivots]))
    coeff = [fmpq(0)] * n
    for i, j in enumerate(pivots):
        coeff[j] = values[i, 0]
    reading = sum(a * b for a, b in zip(coeff, physical))
    assert reading > 0
    return [v / reading for v in coeff], 1 / reading


def row_slice(matrix, rows):
    return submatrix(matrix, rows, range(matrix.ncols()))


def choose_model(fit, cov, grade, left_grade, layer, mark):
    n = fit.nrows()
    candidates = [("whole", fit, grade, trace(cov) / grade)]
    if left_grade:
        rows = list(range(layer))
        candidates.append(
            (
                "left",
                row_slice(fit, rows),
                left_grade,
                sum(cov[i, i] for i in rows) / left_grade,
            )
        )
    if grade - left_grade:
        rows = list(range(layer, n))
        candidates.append(
            (
                "right",
                row_slice(fit, rows),
                grade - left_grade,
                sum(cov[i, i] for i in rows) / (grade - left_grade),
            )
        )
    if mark:
        indices, digits = zip(*mark)
        coefficients, weight = solve_weighted_mark(
            submatrix(cov, indices, indices), digits
        )
        model = fmpq_mat([coefficients]) * row_slice(fit, indices)
        candidates.append(("leverage", model, 1, weight))
    return min(candidates, key=lambda row: row[-1])


def restrict_label(edges, layer, side, mark, order, work):
    if side is None or not mark:
        return edges
    sites = range(layer) if side == "left" else range(len(edges) - 1, layer - 1, -1)
    written = dict(mark)
    keep = {}
    for i in sites:
        keep[i] = written.get(i, 0)
        if len(mark) == order and i == mark[-1][0]:
            break
    output = []
    for i, row in enumerate(edges):
        if i in keep:
            work["marker_arc_scans"] += len(row)
            row = [arc for arc in row if arc[2] == keep[i]]
        output.append(row)
    return output


def replay(n, prime, root, grade, cap, degree, order, budget, mode):
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    scale, live, edges, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    work = Counter()
    backend = ChildMoments(n + 1, 2 * degree)
    prefix = backend.side(edges, layer, work)
    prefix_bins = marked_child(backend, edges, layer, order, work) if order else {}
    result = set()
    totals = [fmpq(0)] * 4
    active = []
    right_cache = {}
    for terminal, target in terminal_targets(edges, prime, scale):
        if terminal not in right_cache:
            suffix = backend.side(edges, layer, work, terminal)
            suffix_bins = (
                marked_child(backend, edges, layer, order, work, terminal)
                if order
                else {}
            )
            right_cache[terminal] = suffix, suffix_bins
        suffix, suffix_bins = right_cache[terminal]
        for bridge in sorted(prefix.keys() & suffix.keys()):
            work["charts"] += 1
            L, R = prefix[bridge], backend.shift(suffix[bridge], target)
            full = backend.product(L, R)
            fit, cov = polynomial_fit(full, degree, list(range(n)))
            whole = trace(cov) / grade
            totals[0] += whole
            if whole < 1:
                work["whole_empty_charts"] += 1
                continue
            totals[1] += whole
            base = choose_model(fit, cov, grade, bridge[0], layer, ())
            keep = []
            if base[-1] >= 1:
                keep.append((None, (), *base))
            totals[2] += sum(label[-1] for label in keep)
            if not keep:
                work["block_empty_charts"] += 1
                continue
            menus = [(sum(row[-1] for row in keep), keep)]
            if order:
                for side in ("left", "right"):
                    if mode != "both" and side != mode:
                        continue
                    marked = (
                        prefix_bins.get(bridge, {})
                        if side == "left"
                        else suffix_bins.get(bridge, {})
                    )
                    if len(marked) <= 1:
                        continue
                    options = []
                    total_covariance = fmpq_mat(n, n)
                    for label, rows in marked.items():
                        if side == "left":
                            joint = backend.product(rows, R)
                        else:
                            joint = backend.product(L, backend.shift(rows, target))
                        block = block_gram(joint, degree)
                        local = fit * block * fit.transpose()
                        total_covariance += local
                        candidate = choose_model(
                            fit, local, grade, bridge[0], layer, label
                        )
                        work["bins_priced"] += 1
                        if candidate[-1] >= 1:
                            options.append((side, label, *candidate))
                        else:
                            work["checked_empty_bins"] += 1
                    assert total_covariance == cov
                    menus.append((sum(row[-1] for row in options), options))
            upper, chosen = min(menus, key=lambda row: row[0])
            assert upper <= whole
            totals[3] += upper
            if not chosen:
                work["localized_empty_charts"] += 1
            for side, mark, kind, matrix, denominator, weight in chosen:
                work[f"selected_{kind}"] += 1
                active.append(
                    (bridge, terminal, target, side, mark, matrix, denominator, weight)
                )
    assert totals[3] <= totals[2] <= totals[1] <= totals[0]
    if totals[3] <= budget:
        for bridge, terminal, target, side, mark, model, norm, upper in active:
            restricted = restrict_label(edges, layer, side, mark, order, work)
            result.update(
                weighted_descent(
                    backend,
                    degree,
                    model,
                    restricted,
                    layer,
                    bridge,
                    terminal,
                    target,
                    upper,
                    norm,
                    work,
                )
            )
        reference = {
            word
            for word in SplitBall(prime, weights, grade).fiber(0, grade)
            if any(word)
        }
        assert result == reference and all(energy(word) == grade for word in result)
        assert len(result) <= totals[3]
        outcome = f"verified {len(result)} native words"
    else:
        outcome = "readout capped"
    print(
        prime,
        "scale",
        scale,
        "width",
        width,
        "degree",
        degree,
        "marker order",
        order,
        "masses",
        [float(value) for value in totals],
        outcome,
        dict(work),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=1)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--budget", type=int, default=512)
    parser.add_argument("--mode", choices=("left", "right", "both"), default="both")
    parser.add_argument(
        "--fixture", choices=("small", "337", "641", "medium"), default="small"
    )
    args = parser.parse_args()
    fixtures = {
        "337": ((8, 337, 191, 6, 45),),
        "641": ((16, 641, 160, 4, 100),),
        "small": ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100)),
        "medium": ((16, 47809, 21588, 8, 500),),
    }
    for fixture in fixtures[args.fixture]:
        replay(*fixture, args.degree, args.order, args.budget, args.mode)
