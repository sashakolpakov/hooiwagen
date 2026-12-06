"""Scratch certified relative Gram on one reached rounded-overflow chart."""

from collections import Counter
from math import comb, isqrt

from flint import arb, ctx, fmpq, fmpq_mat
from overflow_difference_jets import ChildMoments, constant_kernel, reduce_equations
from overflow_regression_cuts import (
    affine_native_chart,
    first_overflow,
    side_records,
    terminal_targets,
)
from overflow_schur_cuts import rounded_dual_rows, schur_bound, submatrix


def cone(edges, initial, terminal):
    # Compute real attained minima/maxima, then retain the endpoint cone.
    first = {initial: (0, 0)}
    normalized = []
    for site, layer in edges:
        next_values, arcs = {}, []
        for src, dest, digit, shift in layer:
            if src not in first:
                continue
            lo, hi = first[src]
            lo, hi = lo + shift, hi + shift
            elo, ehi = next_values.get(dest, (lo, hi))
            next_values[dest] = min(lo, elo), max(hi, ehi)
            arcs.append((src, dest, digit, shift))
        normalized.append((site, arcs, first, next_values))
        first = next_values
    bounds = first[terminal]
    live = {terminal}
    path = []
    for site, arcs, lo, hi in reversed(normalized):
        arcs = [
            (u, v, digit, shift + lo[u][0] - hi[v][0])
            for u, v, digit, shift in arcs
            if v in live
        ]
        assert all(shift >= 0 for _, _, _, shift in arcs)
        live = {u for u, _, _, _ in arcs}
        path.append((site, arcs))
    assert initial in live
    return list(reversed(path)), bounds


def weighted(backend, path, initial, terminal, t, ones, counts):
    states = {initial: backend.origin(ones)}
    constants = {}
    for site, edges in path:
        step = {}
        for src, dst, digit, shift in edges:
            if src not in states:
                continue
            counts["weighted_arc_visits"] += 1
            if shift not in constants:
                constants[shift] = (-t * shift).exp() if t is not None else 1
            moved = backend.move(states[src], site, digit, shift)
            if dst not in step:
                step[dst] = [[k * constants[shift] for k in row] for row in moved]
            else:
                for dest, row in zip(step[dst], moved):
                    for j, k in enumerate(row):
                        if k:
                            dest[j] += k * constants[shift]
        states = step
    return states[terminal]


def shifted_joint(backend, L, R, shift):
    results = backend.product(L, R)
    size = len(results[0])
    return [
        [
            [
                sum(
                    comb(k, j) * shift ** (k - j) * results[j][i][h]
                    for j in range(k + 1)
                )
                for h in range(size)
            ]
            for i in range(size)
        ]
        for k in range(len(results))
    ]


def guard_approximation(lo, hi, maximum, mesh, eps):
    assert lo < 0 < hi and mesh > 0
    low_t, high_t = (lo * mesh).exp(), (hi * mesh).exp()
    assert high_t > 2
    for k in (1, 2):
        strip = 2 * (arb(2) ** fmpq(k, 2)) / ((arb.pi() ** 2 / (2 * mesh)).exp() - 1)
        lower = mesh * (maximum * low_t) ** k / (1 - (-k * mesh).exp())
        upper = 2**k * (-high_t / 2).exp()
        assert strip + lower + upper < eps


def pricing(n, p, root, cap, width):
    weights = tuple((pow(root, i, p) + p // 2) % p - p // 2 for i in range(n))
    scale, layers, edges, _, _ = first_overflow(weights, p, cap, width)
    middle = max(range(1, n), key=lambda i: len(layers[i]))
    assert scale == 128
    bridge, terminal, target = (1, 0), (4, 0), 0
    assert (terminal, target) in set(terminal_targets(edges, p, scale))
    L = (0, 0)
    left, (s0, s1) = cone([(i, edges[i]) for i in range(middle)], L, bridge)
    right, (t0, t1) = cone(
        [
            (i, [(v, u, d, -e) for u, v, d, e in edges[i]])
            for i in reversed(range(middle, n))
        ],
        terminal,
        bridge,
    )
    t0 += target
    t1 += target
    shift = s0 - t0
    offset = 1 + abs(shift)
    maximum = offset + s1 - s0 + t1 - t0
    stats = Counter()
    H = ChildMoments(n + 1, 2)
    ls = weighted(H, left, L, bridge, None, 1, stats)
    rs = weighted(H, right, terminal, bridge, None, 0, stats)
    raw = shifted_joint(H, ls, rs, shift)
    left_count, right_count = ls[0][0], rs[0][0]
    eps = fmpq(1, 2**60)
    mesh = arb(fmpq(1, 10))
    low, high = -620, 50
    guard_approximation(low, high, maximum, mesh, arb(eps))
    size = n + 1
    total = [[[arb(0) for _ in range(size)] for _ in range(size)] for _ in (1, 2)]
    for j in range(low, high + 1):
        time = (j * mesh).exp()
        exp_a = (-time * offset).exp()
        one = weighted(H, left, L, bridge, time, 1, stats)
        two = weighted(H, right, terminal, bridge, time, 0, stats)
        mixed = shifted_joint(H, one, two, shift)
        for k in (1, 2):
            scale = mesh * exp_a * time**k
            for i, row in enumerate(mixed[k]):
                for m, value in enumerate(row):
                    if value:
                        total[k - 1][i][m] += scale * value
    assert max(x.rad() for matrix in total for row in matrix for x in row) < arb(
        fmpq(1, 2**100)
    )
    approx = [raw[0]] + [[[x.mid().fmpq() for x in row] for row in M] for M in total]
    accuracy = eps * left_count * right_count * cap + fmpq(1, 2**100)
    G = fmpq_mat(
        [
            [approx[i // size + j // size][i % size][j % size] for j in range(2 * size)]
            for i in range(2 * size)
        ]
    )
    for i in range(2 * size):
        G[i, i] += 4 * size * accuracy
    first = list(range(size))
    second = list(range(size, 2 * size))
    B = submatrix(G, first, second)
    certified = (
        submatrix(G, first, first)
        - B * submatrix(G, second, second).inv() * B.transpose()
    )
    previous = reduce_equations(
        constant_kernel(raw, 1) + rounded_dual_rows(schur_bound(raw, 1))
    )
    rows = rounded_dual_rows(certified)
    together = reduce_equations(previous + rows)
    assert len(together) > len(previous)
    assert affine_native_chart(together, weights, p) is None
    a = [0] * size
    a[12], a[-1] = -1, 1
    assert len(reduce_equations(previous + [a])) > len(previous)
    bound_value = sum(
        x * y * certified[i, j] for i, x in enumerate(a) for j, y in enumerate(a)
    )
    assert 0 < bound_value < fmpq(1, 10**4)

    # Small direct audit strictly after the separate priced transfer.
    X, _ = side_records(edges, middle, bridge)
    Y, _ = side_records(edges, middle, bridge, terminal)
    direct = [[[0] * size for _ in range(size)] for _ in range(3)]
    for x, s in X:
        for y, err in Y:
            t = target - err
            assert s != t
            denom = offset + s - s0 + t - t0
            z = x + y + (1,)
            v = fmpq(s - t, denom)
            for k in range(3):
                for i in range(size):
                    for j in range(size):
                        direct[k][i][j] += v**k * z[i] * z[j]
    for k in range(3):
        assert all(
            abs(x - y) <= accuracy
            for U, V in zip(direct[k], approx[k])
            for x, y in zip(U, V)
        )
    print(
        "gauge priced with", stats["weighted_arc_visits"], "weighted arcs", flush=True
    )
    print(
        "native chart ranks",
        len(previous),
        len(together),
        "audited pairs",
        len(X) * len(Y),
        "upper",
        float(bound_value),
        "certified empty",
        flush=True,
    )


def huge_relative_separation(levels):
    intervals = [(3**j, 2 * 3**j) for j in range(levels + 1)]
    left = [intervals[2 * j] for j in range(levels // 2 + 1)]
    right = [intervals[2 * j + 1] for j in range((levels + 1) // 2)]
    for a, b in left:
        for c, d in right:
            gap = max(a - d, c - b)
            assert gap > 0
            if a > c:
                assert a - d >= fmpq(1 + a + d, 6)
            else:
                assert c - b >= fmpq(1 + c + b, 6)
    end = 0
    for j in range(1, levels + 1):
        a, b = intervals[j]
        c, d = intervals[j - 1]
        assert a - d <= end + 1
        end = b - c
    assert end == 5 * 3 ** (levels - 1)
    N = (1 + 4 * sum(b - a + 1 for a, b in left)) * (
        1 + 2 * sum(b - a + 1 for a, b in right)
    )
    bound = fmpq(N)
    ratio = fmpq(35, 36) ** 2
    degree = 0
    while bound > fmpq(1, 2**40):
        bound *= ratio
        degree += 2
    old_degree = isqrt(end // 16)
    assert degree < old_degree
    print(
        f"{levels} levels: raw Schur cannot cut through degree {old_degree:,}; "
        f"relative degree {degree:,} certifies upper <2^-40 over {N:,} Cartesian records.",
        flush=True,
    )


if __name__ == "__main__":
    ctx.prec = 220
    pricing(16, 641, 160, 4, 100)
    huge_relative_separation(32)
