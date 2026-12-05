"""Certify joint affine readings from separate raw-key moments on an overflow."""

import argparse
from collections import Counter, defaultdict
from math import comb

from affine_residual_carry_search import affine_walk, compile_flag
from conditional_section_carry_cut import section_basis
from congruence_dither_anchors import SplitBall, dot, energy
from flint import fmpq, fmpq_mat
from native_coarse_interval import digit_steps, live_pass, successors


def first_overflow(weights, prime, grade, cap):
    scale, live = 1, None
    while scale < 4 * min(grade, len(weights)) * prime:
        steps = digit_steps(weights, prime, grade, scale)
        live, generated = live_pass(steps, prime, 0, 1, grade, scale, live, True)
        width = max(map(len, live))
        if width > cap:
            edges = [
                [
                    (source, dest, digit, error)
                    for source in sorted(live[site])
                    for digit, error, dest in successors(source, row, grade, scale)
                    if dest in live[site + 1]
                ]
                for site, row in enumerate(steps)
            ]
            return scale, live, edges, generated, width
        if not live[0]:
            break
        scale *= 2
    raise ValueError("No nonsingleton overflow at this state cap")


def translated(row, shift):
    powers = [shift**k for k in range(len(row))]
    return [
        sum(comb(k, j) * powers[k - j] * row[j] for j in range(k + 1))
        for k in range(len(row))
    ]


def augment(record, shift, site, digit):
    moved = [translated(row, shift) for row in record]
    moved[1 + 2 * site] = [digit * t for t in moved[0]]
    moved[2 + 2 * site] = [digit * digit * t for t in moved[0]]
    return moved


def add_state(states, key, contribution):
    if key not in states:
        states[key] = contribution
        return
    for dst, src in zip(states[key], contribution):
        for i, v in enumerate(src):
            dst[i] += v


def side_moments(edges, order, layer, terminal=None, covariance=False, stats=None):
    n = len(edges)
    base = [[0] * (2 * order + 1) for _ in range(1 + 2 * n)]
    base[0][0] = 1
    matrices = {(0, 0) if terminal is None else terminal: [[0] * n for _ in range(n)]}
    states = {(0, 0) if terminal is None else terminal: base}
    sites = range(layer) if terminal is None else range(n - 1, layer - 1, -1)
    for site in sites:
        nxt = {}
        next_matrices = {}
        for source, dest, digit, error in edges[site]:
            if terminal is None:
                current, neighbor, shift = source, dest, error
            else:
                current, neighbor, shift = dest, source, -error
            if current in states:
                if stats is not None:
                    stats["moment_arc_updates"] += 1
                moved = augment(states[current], shift, site, digit)
                add_state(nxt, neighbor, moved)
                if covariance:
                    gram = [row.copy() for row in matrices[current]]
                    for j in range(n):
                        value = digit * states[current][1 + 2 * j][0]
                        gram[site][j] = gram[j][site] = value
                    gram[site][site] = digit * digit * states[current][0][0]
                    add_state(next_matrices, neighbor, gram)
        states = nxt
        matrices = next_matrices
    return (states, matrices) if covariance else states


def common_fit(left, right, i, j, sign, degree):
    terms = degree + 1
    lhs = [
        [left[0][a + b] + right[0][a + b] for b in range(terms)] + [-right[0][a]]
        for a in range(terms)
    ]
    lhs.append([-right[0][a] for a in range(terms)] + [right[0][0]])
    left_first, left_second = left[1 + 2 * i : 3 + 2 * i]
    right_first, right_second = right[1 + 2 * j : 3 + 2 * j]
    rhs = [left_first[a] - sign * right_first[a] for a in range(terms)]
    rhs.append(sign * right_first[0])
    augmented = fmpq_mat([row + [y] for row, y in zip(lhs, rhs)])
    reduced, rank = augmented.rref()
    fit = [fmpq(0) for _ in rhs]
    for r in range(rank):
        pivot = next(k for k in range(len(rhs)) if reduced[r, k])
        fit[pivot] = reduced[r, len(rhs)]
    residual = left_second[0] + right_second[0] - dot(fit, rhs)
    assert residual >= 0
    return fit[:-1], fit[-1], residual


def varied(state, position):
    count = state[0][0]
    linear, squared = state[1 + 2 * position][0], state[2 + 2 * position][0]
    return count * squared > linear * linear


def terminal_targets(edges, prime, scale):
    ranges = {(0, 0): (0, 0)}
    for layer in edges:
        nxt = {}
        for source, dest, _, error in layer:
            low, high = ranges[source]
            low, high = low + error, high + error
            if dest in nxt:
                old_low, old_high = nxt[dest]
                low, high = min(low, old_low), max(high, old_high)
            nxt[dest] = low, high
        ranges = nxt
    for state, (low, high) in sorted(ranges.items()):
        _, tick = state
        divisor = prime * scale
        lo = -(-(low + prime * tick) // divisor)
        hi = (high + prime * tick) // divisor
        for carry in range(lo, hi + 1):
            yield state, prime * (scale * carry - tick)


def evaluate(coefficients, value):
    answer = fmpq(0)
    for coefficient in reversed(coefficients):
        answer = answer * value + coefficient
    return answer


def side_records(edges, layer, bridge, terminal=None):
    """Exhaustive audit for this bounded fixture, after the regression is fixed."""
    states = {(0, 0) if terminal is None else bridge: [((), 0)]}
    sites = range(layer) if terminal is None else range(layer, len(edges))
    work = 0
    for site in sites:
        nxt = defaultdict(list)
        for source, dest, digit, error in edges[site]:
            for word, score in states.get(source, ()):
                nxt[dest].append((word + (digit,), score + error))
                work += 1
        states = nxt
    return states.get(bridge if terminal is None else terminal, ()), work


def ranked_cuts(edges, live, prime, scale, degree, bridge_layer=None):
    layer = (
        bridge_layer
        if bridge_layer is not None
        else max(range(1, len(edges)), key=lambda i: len(live[i]))
    )
    prefix = side_moments(edges, degree, layer)
    catalogue = []
    fitted = 0
    for terminal, target in terminal_targets(edges, prime, scale):
        suffix = side_moments(edges, degree, layer, terminal)
        for bridge in sorted(prefix.keys() & suffix.keys()):
            left = prefix[bridge]
            right = [translated(row, target) for row in suffix[bridge]]
            for i in range(layer):
                if not varied(left, i):
                    continue
                for j in range(layer, len(edges)):
                    if not varied(right, j):
                        continue
                    for sign in (1, -1):
                        fitted += 1
                        coefficients, intercept, residual = common_fit(
                            left, right, i, j, sign, degree
                        )
                        catalogue.append(
                            (
                                residual,
                                -left[0][0] * right[0][0],
                                bridge,
                                terminal,
                                target,
                                i,
                                j,
                                sign,
                                coefficients,
                                intercept,
                            )
                        )
    catalogue.sort(key=lambda row: row[:8])
    return layer, catalogue, fitted


def exact_joint_equations(left, right, left_cov, right_cov, degree):
    n = len(left_cov)
    groups = degree + 1
    size = n + groups + 1
    matrix = [[0] * size for _ in range(size)]
    for i in range(n):
        for j in range(n):
            matrix[i][j] = left_cov[i][j] + right_cov[i][j]
        for a in range(groups):
            value = right[1 + 2 * i][a] - left[1 + 2 * i][a]
            matrix[i][n + a] = matrix[n + a][i] = value
        value = -right[1 + 2 * i][0]
        matrix[i][-1] = matrix[-1][i] = value
    for a in range(groups):
        for b in range(groups):
            matrix[n + a][n + b] = left[0][a + b] + right[0][a + b]
        matrix[n + a][-1] = matrix[-1][n + a] = -right[0][a]
    matrix[-1][-1] = right[0][0]
    echelon, rank = fmpq_mat(matrix).rref()
    pivots = [next(j for j in range(size) if echelon[i, j]) for i in range(rank)]
    projections = []
    for free in set(range(size)).difference(pivots):
        vector = [fmpq(0)] * size
        vector[free] = 1
        for i, j in enumerate(pivots):
            vector[j] = -echelon[i, free]
        row = vector[:n] + [-vector[-1]]
        if any(row):
            projections.append(row)
    if not projections:
        return []
    equations, count = fmpq_mat(projections).rref()
    return equations.tolist()[:count]


def affine_native_chart(equations, weights, prime):
    space = section_basis(equations, weights + (0,), prime)
    if not space.nrows():
        return None
    scalar = fmpq_mat([[row[-1]] for row in space.tolist()])
    integer, denominator = scalar.numer_denom()
    assert denominator == 1
    image, transform = integer.hnf(transform=True)
    if image[0, 0] != 1:
        return None
    rows = (fmpq_mat(transform) * space).tolist()
    assert rows[0][-1] == 1 and not any(row[-1] for row in rows[1:])
    origin = tuple(int(x) for x in rows[0][:-1])
    basis = (
        fmpq_mat([row[:-1] for row in rows[1:]])
        if len(rows) > 1
        else fmpq_mat(0, len(weights))
    )
    return origin, basis


def chart_path(word, layer, bridge, terminal, target, graph):
    state = (0, 0)
    error = 0
    for i, digit in enumerate(word):
        transition = graph[i].get((state, digit))
        if transition is None:
            return False
        state, addend = transition
        error += addend
        if i + 1 == layer and state != bridge:
            return False
    return state == terminal and error == target


def all_charts(n, prime, root, grade, cap, degree):
    weights = tuple(
        (pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, edges, generated, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    transition = [
        {(source, digit): (dest, error) for source, dest, digit, error in row}
        for row in edges
    ]
    stats = Counter(
        rounded_edges=sum(map(len, edges)),
        rounded_states=sum(map(len, live)),
    )
    prefix, prefix_cov = side_moments(
        edges, degree, layer, covariance=True, stats=stats
    )
    metrics = [fmpq(1)] * n
    recovered = set()
    rank_drop = Counter()
    dimensions = Counter()
    for terminal, target in terminal_targets(edges, prime, scale):
        suffix, suffix_cov = side_moments(edges, degree, layer, terminal, True, stats)
        for bridge in prefix.keys() & suffix.keys():
            stats["charts"] += 1
            left = prefix[bridge]
            right = [translated(row, target) for row in suffix[bridge]]
            old = exact_joint_equations(
                left, right, prefix_cov[bridge], suffix_cov[bridge], 0
            )
            rows = exact_joint_equations(
                left, right, prefix_cov[bridge], suffix_cov[bridge], degree
            )
            rank_drop[len(rows) - len(old)] += 1
            affine = affine_native_chart(rows, weights, prime)
            if affine is None:
                stats["affine_empty"] += 1
                continue
            origin, basis = affine
            dimensions[basis.nrows()] += 1
            flag = compile_flag(basis, metrics)
            for word, _ in affine_walk(flag, origin, metrics, grade, stats):
                stats["points_through_cap"] += 1
                if energy(word) == grade and chart_path(
                    word, layer, bridge, terminal, target, transition
                ):
                    recovered.add(word)
    truth = {
        word for word in SplitBall(prime, weights, grade).fiber(0, grade) if any(word)
    }
    assert all(energy(word) == grade for word in truth)
    assert recovered == truth
    print(
        "Complete overflow",
        prime,
        "width",
        width,
        "generated",
        generated,
        "layer",
        layer,
        "degree",
        degree,
        "whole native shell",
        len(recovered),
        "rank gains",
        dict(sorted(rank_drop.items())),
        "native dimensions",
        dict(sorted(dimensions.items())),
        "cost",
        dict(stats),
        flush=True,
    )


def inspect(n, prime, root, grade, cap, degree, bridge_layer=None):
    weights = tuple(
        (pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, edges, generated, width = first_overflow(weights, prime, grade, cap)
    layer, cuts, fitted = ranked_cuts(edges, live, prime, scale, degree, bridge_layer)
    print(
        "Input",
        n,
        prime,
        grade,
        "cap",
        cap,
        "scale",
        scale,
        "width",
        width,
        "generated",
        generated,
    )
    print("Bridge layer", layer, "field regressions", fitted)
    audit_work = 0
    for tested, row in enumerate(cuts, 1):
        residual, _, bridge, terminal, target, i, j, sign, h, intercept = row
        if residual >= 1:
            break
        left, lw = side_records(edges, layer, bridge)
        right, rw = side_records(edges, layer, bridge, terminal)
        audit_work += lw + rw
        right_groups = defaultdict(list)
        for word, score in right:
            right_groups[target - score].append(word)
        pairs = [x + y for x, score in left for y in right_groups.get(score, ())]
        if not pairs:
            continue
        closest = int((intercept + fmpq(1, 2)).floor())
        # Directly verify cost and every promised nonexceptional pair.
        actual_residual = sum(
            (x[i] - evaluate(h, score)) ** 2 for x, score in left
        ) + sum(
            (sign * y[j - layer] + evaluate(h, target - score) - intercept) ** 2
            for y, score in right
        )
        assert residual == actual_residual
        assert all(
            energy(word) == grade and dot(word, weights) % prime == 0 for word in pairs
        )
        exceptions = sum(
            (x[i] - evaluate(h, score)) ** 2 >= fmpq(1, 16) for x, score in left
        ) + sum(
            (sign * y[j - layer] + evaluate(h, target - score) - intercept) ** 2
            >= fmpq(1, 16)
            for y, score in right
        )
        assert exceptions <= 16 * residual
        eliminated = sum(
            x[i] + sign * y[j - layer] != closest for x, _ in left for y, _ in right
        )
        wrong = sum(word[i] + sign * word[j] != closest for word in pairs)
        print("Cut", i, sign, j, "=", closest, "raw intercept", intercept)
        print(
            "residual",
            residual,
            "partial exceptions",
            exceptions,
            "both sides",
            len(left),
            len(right),
            "real joins",
            len(pairs),
            "cuts miss",
            wrong,
            "foreign Cartesian eliminations",
            eliminated - wrong,
            "attempts",
            tested,
            "audit work",
            audit_work,
            flush=True,
        )
        if not wrong and eliminated:
            return
    print("No occupied low-residual cut", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layer", type=int)
    parser.add_argument("--degree", type=int, default=1)
    parser.add_argument("--all-charts", action="store_true")
    args = parser.parse_args()
    for fixture in ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100)):
        if args.all_charts:
            all_charts(*fixture, args.degree)
        else:
            inspect(*fixture, args.degree, args.layer)
