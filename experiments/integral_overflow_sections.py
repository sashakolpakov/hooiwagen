"""Eliminate shared key powers over the integers on an actual overflowing transfer."""

import argparse
from collections import Counter, defaultdict
from math import comb
from random import Random

from affine_residual_carry_search import affine_walk, compile_flag
from congruence_dither_anchors import SplitBall, dot, energy
from flint import fmpq, fmpq_mat, fmpz_mat
from overflow_regression_cuts import (
    affine_native_chart,
    chart_path,
    first_overflow,
    terminal_targets,
)


def hnf_rows(rows):
    return [row for row in fmpz_mat(rows).hnf().tolist() if any(row)] if rows else []


def shifted_powers(values, shift):
    powers = [shift**j for j in range(len(values))]
    return [
        sum(comb(k, j) * powers[k - j] * values[j] for j in range(k + 1))
        for k in range(len(values))
    ]


def side_modules(edges, degree, layer, stats, terminal=None):
    n = len(edges)
    start = (0, 0) if terminal is None else terminal
    states = {start: [[0] * n + [1] + [0] * degree]}
    sites = range(layer) if terminal is None else range(n - 1, layer - 1, -1)
    for site in sites:
        nxt = {}
        for source, dest, digit, err in edges[site]:
            current, target, shift = (
                (source, dest, err) if terminal is None else (dest, source, -err)
            )
            for row in states.get(current, ()):
                physical = row[:n]
                physical[site] += digit * row[n]
                nxt.setdefault(target, []).append(
                    physical + shifted_powers(row[n:], shift)
                )
                stats["row_updates"] += 1
        stats["small_hnfs"] += len(nxt)
        states = {state: hnf_rows(rows) for state, rows in nxt.items()}
    return states


def modular_side(edges, order, layer, stats, terminal=None):
    n = len(edges)
    start = (0, 0) if terminal is None else terminal
    states = {start: {0: [[0] * n + [1]]}}
    sites = range(layer) if terminal is None else range(n - 1, layer - 1, -1)
    for site in sites:
        nxt = {}
        for source, dest, digit, err in edges[site]:
            current, target, shift = (
                (source, dest, err) if terminal is None else (dest, source, -err)
            )
            for key, rows in states.get(current, {}).items():
                bucket = nxt.setdefault(target, {}).setdefault(
                    (key + shift) % order, []
                )
                for row in rows:
                    moved = row.copy()
                    moved[site] += digit * row[-1]
                    bucket.append(moved)
                    stats["panel_row_updates"] += 1
        stats["panel_hnfs"] += sum(map(len, nxt.values()))
        states = {
            state: {key: hnf_rows(rows) for key, rows in bins.items()}
            for state, bins in nxt.items()
        }
    return states


def kernel_rows(rows, columns):
    if not rows:
        return []
    reduced, change = fmpz_mat([[row[i] for i in columns] for row in rows]).hnf(
        transform=True
    )
    moved = (change * fmpz_mat(rows)).tolist()
    return [row for key, row in zip(reduced.tolist(), moved) if not any(key)]


def chart_module(left, right, target, n):
    rows = [row[:n] + [row[n]] + row[n:] for row in left]
    rows.extend(
        row[:n] + [0] + [-x for x in shifted_powers(row[n:], target)] for row in right
    )
    return hnf_rows(
        [row[: n + 1] for row in kernel_rows(rows, range(n + 1, len(rows[0])))]
    )


def sliced_rows(rows):
    height, change = fmpz_mat([[r[-1]] for r in rows]).hnf(transform=True)
    return int(height[0, 0]), (change * fmpz_mat(rows)).tolist()


def matching_panel(left, right, order, target, n):
    points = []
    for key, local in left.items():
        other = right.get((key - target) % order)
        if other is None:
            continue
        left_height, l = sliced_rows(local)
        right_height, r = sliced_rows(other)
        assert left_height == right_height == 1
        points.append([a + b for a, b in zip(l[0][:n], r[0][:n])] + [1])
        points.extend(l[1:] + r[1:])
    return hnf_rows(points)


def intersect(left, right, dims):
    if not left or not right:
        return []
    rows = [row + row for row in left] + [
        [0] * dims + [-x for x in row] for row in right
    ]
    return hnf_rows([row[:dims] for row in kernel_rows(rows, range(dims, 2 * dims))])


def native_affine(rows, weights, prime):
    syndromes = [int(dot(row, weights)) % prime for row in rows]
    if any(syndromes):
        i = next(j for j, s in enumerate(syndromes) if s)
        pivot = rows[i]
        inverse = pow(syndromes[i], -1, prime)
        rows = [
            [prime * x for x in row]
            if k == i
            else [
                a - int(syndromes[k] * inverse % prime) * b for a, b in zip(row, pivot)
            ]
            for k, row in enumerate(rows)
        ]
    n = len(weights)
    if not rows:
        return None
    height, transformed = sliced_rows(rows)
    if height != 1:
        return None
    origin = tuple(int(x) for x in transformed[0][:n])
    directions = hnf_rows([row[:n] for row in transformed[1:]])
    return origin, (fmpq_mat(directions) if directions else fmpq_mat(0, n))


def rational_equations(rows, dims):
    if not rows:
        return [[int(i == j) for i in range(dims)] for j in range(dims)]
    reduced, rank = fmpq_mat(rows).rref()
    pivots = [next(j for j in range(dims) if reduced[i, j]) for i in range(rank)]
    equations = []
    for free in sorted(set(range(dims)) - set(pivots)):
        row = [fmpq(0)] * dims
        row[free] = fmpq(1)
        for i, j in enumerate(pivots):
            row[j] = -reduced[i, free]
        equations.append(row)
    return equations


def index(first, second):
    assert first.nrows() == second.nrows()
    if not first.nrows():
        return 1
    reduced, rank = second.rref()
    cols = [
        next(j for j in range(second.ncols()) if reduced[i, j]) for i in range(rank)
    ]
    a, b = [
        abs(fmpq_mat([[m[i, j] for j in cols] for i in range(rank)]).det())
        for m in (first, second)
    ]
    ratio = a / b
    assert ratio.q == 1
    return int(ratio)


def verify_panel_hulls():
    rng = Random(641)
    for _ in range(100):
        mod = rng.randrange(2, 8)
        target = rng.randrange(-20, 21)
        left = [(rng.randrange(-10, 11), rng.randrange(-2, 3)) for _ in range(10)]
        right = [(rng.randrange(-10, 11), rng.randrange(-2, 3)) for _ in range(10)]
        l, r = defaultdict(list), defaultdict(list)
        for s, x in left:
            l[s % mod].append([x, 0, 1])
        for s, y in right:
            r[s % mod].append([0, y, 1])
        expected = hnf_rows(
            [
                [x, y, 1]
                for s, x in left
                for t, y in right
                if (s - t - target) % mod == 0
            ]
        )
        actual = matching_panel(
            {k: hnf_rows(a) for k, a in l.items()},
            {k: hnf_rows(a) for k, a in r.items()},
            mod,
            target,
            2,
        )
        assert actual == expected
    print("100 modular matching hulls checked against explicit product pairs.")


def replay(n, prime, root, grade, cap, degree, panels):
    cn = prime // 2
    weights = tuple((pow(root, i, prime) + cn) % prime - cn for i in range(n))
    scale, live, edges, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    graph = [{(a, d): (b, e) for a, b, d, e in arcs} for arcs in edges]
    stats, rationals, geometric = Counter(), Counter(), Counter()
    prefix = side_modules(edges, degree, layer, stats)
    prefix_panels = [modular_side(edges, m, layer, stats) for m in panels]
    metrics = [fmpq(1)] * n
    recovered = set()
    indices = Counter()
    panel_indices = Counter()
    for terminal, target in terminal_targets(edges, prime, scale):
        suffix = side_modules(edges, degree, layer, stats, terminal)
        suffix_panels = [modular_side(edges, m, layer, stats, terminal) for m in panels]
        for bridge in prefix.keys() & suffix.keys():
            stats["charts"] += 1
            rows = chart_module(prefix[bridge], suffix[bridge], target, n)
            integral = native_affine(rows, weights, prime)
            rational = affine_native_chart(
                rational_equations(rows, n + 1), weights, prime
            )
            if rational is None:
                assert integral is None
                stats["rational_empty"] += 1
                continue
            if integral is None:
                stats["new_empty"] += 1
            else:
                indices[index(integral[1], rational[1])] += 1
            flag = compile_flag(rational[1], metrics)
            for word, _ in affine_walk(flag, rational[0], metrics, grade, rationals):
                rationals["points"] += 1
            if integral is None:
                continue
            section = integral
            if panels:
                for m, l, r in zip(panels, prefix_panels, suffix_panels):
                    local = matching_panel(l[bridge], r[bridge], m, target, n)
                    rows = intersect(rows, local, n + 1)
                    stats["panel_intersections"] += 1
                    if not rows:
                        break
                section = native_affine(rows, weights, prime)
                if section is None:
                    stats["panel_empty"] += 1
                    continue
                if section[1].nrows() != integral[1].nrows():
                    stats["panel_rank_drop"] += 1
                else:
                    panel_indices[index(section[1], integral[1])] += 1
            flag = compile_flag(section[1], metrics)
            for word, _ in affine_walk(flag, section[0], metrics, grade, geometric):
                geometric["points"] += 1
                if energy(word) == grade and chart_path(
                    word, layer, bridge, terminal, target, graph
                ):
                    recovered.add(word)
    truth = {
        word for word in SplitBall(prime, weights, grade).fiber(0, grade) if any(word)
    }
    assert recovered == truth and all(energy(word) == grade for word in truth)
    print(
        f"p={prime}, grade={grade}, scale={scale}, overflow width={width}, degree={degree}, minima={len(truth)}"
    )
    print(
        "module preparation",
        dict(stats),
        "finite indices",
        dict(sorted(indices.items())),
        "panel indices",
        dict(sorted(panel_indices.items())),
    )
    print(
        "rational visits",
        dict(rationals),
        "integral visits",
        dict(geometric),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=2)
    parser.add_argument("--panels", type=int, nargs="*", default=[])
    args = parser.parse_args()
    if args.degree < 0 or any(m < 2 for m in args.panels):
        parser.error("use a nonnegative degree and moduli at least two")
    verify_panel_hulls()
    for fixture in ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100)):
        replay(*fixture, args.degree, args.panels)
