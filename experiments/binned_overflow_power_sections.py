"""Apply integral common-key powers separately inside each matching bin."""

import argparse
from collections import Counter, defaultdict

from affine_residual_carry_search import affine_walk, compile_flag
from congruence_dither_anchors import SplitBall, energy
from flint import fmpq
from integral_overflow_sections import (
    chart_module,
    hnf_rows,
    intersect,
    matching_panel,
    modular_side,
    native_affine,
    shifted_powers,
    side_modules,
)
from overflow_regression_cuts import chart_path, first_overflow, terminal_targets


def binned_side(edges, degree, modulus, layer, stats, terminal=None):
    n = len(edges)
    start = (0, 0) if terminal is None else terminal
    states = {start: {0: [[0] * n + [1] + [0] * degree]}}
    sites = range(layer) if terminal is None else range(n - 1, layer - 1, -1)
    for site in sites:
        nxt = defaultdict(lambda: defaultdict(list))
        for source, dest, digit, err in edges[site]:
            current, target, shift = (
                (source, dest, err) if terminal is None else (dest, source, -err)
            )
            for residue, rows in states.get(current, {}).items():
                quotient, new_residue = divmod(residue + shift, modulus)
                bucket = nxt[target][new_residue]
                for row in rows:
                    physical = row[:n]
                    physical[site] += digit * row[n]
                    bucket.append(physical + shifted_powers(row[n:], quotient))
                    stats["binned_row_updates"] += 1
        stats["binned_hnfs"] += sum(map(len, nxt.values()))
        states = {
            state: {key: hnf_rows(rows) for key, rows in bins.items()}
            for state, bins in nxt.items()
        }
    return states


def binned_section(left, right, target, modulus, n):
    rows = []
    for key, local in left.items():
        other_key = (key - target) % modulus
        other = right.get(other_key)
        if other is not None:
            shift, residue = divmod(other_key + target, modulus)
            assert residue == key
            rows.extend(chart_module(local, other, shift, n))
    return hnf_rows(rows)


def replay(n, prime, root, grade, cap, degree, moduli):
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    scale, live, edges, _, _ = first_overflow(weights, prime, grade, cap)
    # The chart uses the same input-only bridge on both continuations.
    layer = max(range(1, n), key=lambda i: len(live[i]))
    routes = [
        {(source, digit): (target, err) for source, target, digit, err in row}
        for row in edges
    ]
    cost = Counter()
    stats = [Counter(), Counter()]
    outputs = [set(), set()]
    left = side_modules(edges, degree, layer, cost)
    left_bins = [binned_side(edges, degree, m, layer, cost) for m in moduli]
    left_modular = [modular_side(edges, m, layer, cost) for m in moduli]
    terminals = terminal_targets(edges, prime, scale)
    for terminal, target in terminals:
        right = side_modules(edges, degree, layer, cost, terminal)
        right_bins = [
            binned_side(edges, degree, m, layer, cost, terminal) for m in moduli
        ]
        right_modular = [modular_side(edges, m, layer, cost, terminal) for m in moduli]
        for bridge in sorted(left.keys() & right.keys()):
            cost["charts"] += 1
            coarse = chart_module(left[bridge], right[bridge], target, n)
            separate, coupled = coarse, coarse
            for k, m in enumerate(moduli):
                separate = intersect(
                    separate,
                    matching_panel(
                        left_modular[k][bridge], right_modular[k][bridge], m, target, n
                    ),
                    n + 1,
                )
                coupled = intersect(
                    coupled,
                    binned_section(
                        left_bins[k][bridge], right_bins[k][bridge], target, m, n
                    ),
                    n + 1,
                )
            assert intersect(separate, coupled, n + 1) == coupled
            cost["strict_sections"] += separate != coupled
            for count, section, output in zip(stats, (separate, coupled), outputs):
                affine = native_affine(section, weights, prime)
                if affine is None:
                    count["empty"] += 1
                    continue
                origin, directions = affine
                metrics = [fmpq(1)] * n
                flag = compile_flag(directions, metrics)
                for word, _edits in affine_walk(flag, origin, metrics, grade, count):
                    count["points"] += 1
                    if energy(word) == grade and chart_path(
                        word, layer, bridge, terminal, target, routes
                    ):
                        output.add(word)
    exact = {
        word for word in SplitBall(prime, weights, grade).fiber(0, grade) if any(word)
    }
    assert outputs[0] == outputs[1] == exact
    print(prime, "degree", degree, "panel", moduli, "shell", len(exact), dict(cost))
    print("Independent", dict(stats[0]), "same-bin", dict(stats[1]), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=2)
    parser.add_argument("--moduli", type=int, nargs="+", default=[7])
    args = parser.parse_args()
    for fixture in ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100)):
        replay(*fixture, args.degree, args.moduli)
