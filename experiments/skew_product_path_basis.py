"""Try finite-field path representatives from native LLL skew-product seeds.

The degree-16 default was selected by scanning split primes and roots for a
strict improvement over the native FLINT .99-LLL basis. Its cap is the best
row energy minus one. Each round independently divides the two factors by 1
or a dyadic binomial.
Linear compression preserves the feature span. Physical word recovery is a
nonlinear readout, so its success is checked on the retained paths themselves.
"""

from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt, prod

from flint import fmpq_mat, fmpz_mat
from folded_anchor_windows import native_basis, reduce_rows
from skew_product_windows import (
    automorphism,
    ball,
    energy,
    evaluate,
    leading_digit,
    multiply,
    root_cycles,
    systematic,
)


def features(units, p):
    """Successive unit ratios and one alternating product per Galois cycle."""
    ratios = []
    defects = []
    for row in units:
        ratios.extend(
            row[(i + 1) % len(row)] * pow(a, -1, p) % p for i, a in enumerate(row)
        )
        defects.append(prod(row[::2]) * pow(prod(row[1::2]), -1, p) % p)
    return (1, *ratios, *defects)


def diagonal(x, y, p):
    return tuple(a * b % p for a, b in zip(x, y))


def keep_independent(row, basis, p):
    v = list(row)
    for j in sorted(basis):
        c = v[j]
        if c:
            v = [(x - c * y) % p for x, y in zip(v, basis[j])]
    pivot = next((i for i, x in enumerate(v) if x), None)
    if pivot is None:
        return False
    inv = pow(v[pivot], -1, p)
    basis[pivot] = [x * inv % p for x in v]
    return True


def menu(n, p, cycles):
    """Use 1, then 1 +/- X^j for every j between 1 and n/2."""
    one = (1,) + (0,) * (n - 1)
    binomials = [one]
    for j in range(1, n // 2 + 1):
        for sign in (1, -1):
            h = list(one)
            h[j] = sign
            binomials.append(tuple(h))
    actions = []
    for twist in (False, True):
        layer = []
        for h in binomials:
            if twist:
                h = automorphism(h, 5)
            units = [[pow(evaluate(h, r, p), -1, p) for r in cycle] for cycle in cycles]
            layer.append(features(units, p))
        actions.append(layer)
    return binomials, actions


def representatives(seed_features, actions, p, rounds, stats):
    reps = [(seed_features, ())]
    for stage in range(2 * rounds):
        layer = actions[stage % 2]
        basis = {}
        nxt = []
        # The matched denominator pair is tried first on the second half.
        for index in range(len(layer)):
            for row, path in reps:
                j = (index + path[-1]) % len(layer) if stage % 2 else index
                v = diagonal(row, layer[j], p)
                stats["extensions"] += 1
                if keep_independent(v, basis, p):
                    nxt.append((v, path + (j,)))
        reps = nxt
        stats["peak_rank"] = max(stats["peak_rank"], len(reps))
    return reps


def readout(key, vals, cycles, p, B, pivots, stats=None):
    if key[-2:] != (1, 1):
        return []
    if stats is not None:
        stats["unit_cycle_passes"] += 1
        stats["pivot_tuples"] += len(pivots)
    n = sum(map(len, cycles))
    m = n // 2
    rows = []
    for cyc, values, ratios in zip(cycles, vals, (key[1 : 1 + m], key[1 + m : 1 + n])):
        for side in (0, 1):
            v = 0
            u = 1
            part = []
            for i in range(side, m, 2):
                part.append((cyc[i], v, u))
                v += values[(i + 1) % m] - values[i]
                u = u * ratios[i] % p
            assert v == 0 and u == 1
            low = min(t for _, t, _ in part)
            rows.append(
                [
                    sum(a * pow(r, -j, p) for r, t, a in part if t == low)
                    * pow(n, -1, p)
                    % p
                    for j in range(n)
                ]
            )
    columns = list(zip(*systematic(rows, p)))
    hits = []
    for a in pivots:
        f = tuple(
            (sum(x * y for x, y in zip(a, col)) + p // 2) % p - p // 2
            for col in columns
        )
        if 0 < energy(f) <= B and evaluate(f, cycles[0][0], p) == 0:
            hits.append(f)
    return hits


def solve(n, p, omega, B, rounds=2, delta=0.75):
    assert (
        n >= 8 and n & (n - 1) == 0 and pow(omega, n, p) == p - 1 and p > 2 * isqrt(B)
    )
    cycles = root_cycles(n, p, omega, 5)
    bins, actions = menu(n, p, cycles)
    anchors = reduce_rows(native_basis(n, p, omega), delta)
    pivots = [a for a, _ in ball(4, B)]
    stats = Counter()
    stats["LLL_min"] = min(map(energy, anchors))
    stats["bare_profiles_hit"] = 0
    hits = []
    for index, a in enumerate(anchors):
        if energy(a) <= B:
            continue
        z = multiply(a, automorphism(a, 5))
        data = [[leading_digit(z, r, p) for r in c] for c in cycles]
        vals = [[v for v, _ in row] for row in data]
        start = features([[u for _, u in row] for row in data], p)
        stats["anchors"] += 1
        stats["bare_pivot_tuples"] += len(pivots)
        if readout(start, vals, cycles, p, B, pivots):
            stats["bare_profiles_hit"] += 1
        reps = representatives(start, actions, p, rounds, stats)
        stats["literal_paths"] += len(bins) ** (2 * rounds)
        stats["final_representatives"] += len(reps)
        for key, path in reps:
            decoded = readout(key, vals, cycles, p, B, pivots, stats)
            if not decoded:
                continue
            denom = (1,) + (0,) * (n - 1)
            for i, j in enumerate(path):
                denom = multiply(denom, automorphism(bins[j], 5) if i % 2 else bins[j])
            for f in decoded:
                equals = multiply(denom, multiply(f, automorphism(f, 5))) == z
                hits.append((index, energy(a), path, f, equals))
    return hits, stats


def direct_ball(n, p, omega, cap):
    """Exact independent signed coefficient ball join, run after path selection."""
    half = n // 2
    rows = list(ball(half, cap))
    right = defaultdict(list)
    for tail, cost in rows:
        key = (-pow(omega, half, p) * evaluate(tail, omega, p)) % p
        right[key].append((tail, cost))
    out = set()
    for head, cost in rows:
        for tail, tail_cost in right[evaluate(head, omega, p)]:
            if 0 < cost + tail_cost <= cap:
                out.add(head + tail)
    return out


def replay():
    n, p, omega, delta = 16, 99713, 43978, 0.99
    anchors = reduce_rows(native_basis(n, p, omega), delta)
    cap = min(map(energy, anchors)) - 1
    hits, stats = solve(n, p, omega, cap, rounds=2, delta=delta)
    recovered = {row[3] for row in hits}
    direct = direct_ball(n, p, omega, cap)
    assert recovered and recovered <= direct
    optimum = min(map(energy, direct))
    winners = {word for word in recovered if energy(word) == optimum}
    reference_winners = sum(energy(word) == optimum for word in direct)
    by_cost = Counter((energy(f), equal) for _, _, _, f, equal in hits)
    assert optimum == 8 and cap == 9 and stats["bare_profiles_hit"] == 0
    assert len(winners) == 16 and by_cost[(optimum, False)] > 0
    print("native input", (n, p, omega), "LLL minimum row", cap + 1, "search cap", cap)
    print("path search", dict(sorted(stats.items())))
    print(
        "verified hits by energy and exact product equality",
        dict(sorted(by_cost.items())),
    )
    print(
        "recovered minima",
        len(winners),
        "of",
        reference_winners,
        "through the independent join",
    )
    print(
        "first minimum with unequal product",
        next(hit for hit in hits if energy(hit[3]) == optimum and not hit[4]),
    )


def nonintegral_replay():
    n, p, omega = 8, 97, 8
    anchors = reduce_rows(native_basis(n, p, omega), 0.99)
    cap = min(map(energy, anchors))
    hits, stats = solve(n, p, omega, cap, rounds=1, delta=0.99)
    reference = direct_ball(n, p, omega, cap)
    assert reference and min(map(energy, reference)) == cap == 4
    assert hits and stats["bare_profiles_hit"] == 0
    for index, _, path, word, equal in hits:
        # Index 2 is 1-X. An odd coefficient sum is a unit at (1-zeta).
        # The numerator a*sigma(a) is a dyadic unit and the denominator
        # (1-zeta)(1-zeta^5) is not. This path cannot be any integral product.
        assert path == (2, 2) and sum(anchors[index]) % 2 and not equal
        assert word in reference
    print("nonintegral-path input", (n, p, omega), "bare LLL already reaches", cap)
    print(
        "nonminimum seeds",
        stats["anchors"],
        "verified minimum/path hits",
        len(hits),
        "exact integral products",
        0,
    )


def integer_kernel_rows(equations, width):
    """Rational nullspace basis returned as integral row vectors."""
    matrix = fmpz_mat(equations) if equations else fmpz_mat(0, width)
    kernel, rank = matrix.nullspace()
    return [[int(kernel[i, j]) for i in range(width)] for j in range(rank)]


def eval_blocks(x, powers, p):
    return tuple(
        sum(a * w for a, w in zip(x[i : i + 4], powers)) % p
        for i in range(0, len(x), 4)
    )


def in_basis(row, basis, p):
    rem = list(row)
    for j in sorted(basis):
        c = rem[j]
        rem = [(x - c * y) % p for x, y in zip(rem, basis[j])]
    return not any(rem)


def block_span_lifts(space, p, omega, B, local_ball, stats):
    """Build all local E-spans, then optimize their joint rational pullback."""
    r = len(space)
    m = len(space[0])
    n = 4 * m
    k = r + 1
    assert k <= m and p > B ** (2 * k)
    equations = []
    for J in combinations(range(m), k):
        basis = {}
        for row in space:
            keep_independent([row[j] for j in J], basis, p)
        rows = []
        for x, residue in local_ball:
            if not in_basis(residue, basis, p):
                continue
            v = list(x)
            for _ in range(4):
                rows.append(v)
                v = [a for j in range(0, 4 * k, 4) for a in [-v[j + 3], *v[j : j + 3]]]
        local = integer_kernel_rows(rows, 4 * k)
        assert len(local) >= 4
        for eq in local:
            physical = [0] * n
            for i, j in enumerate(J):
                for s in range(4):
                    physical[j + s * m] = eq[4 * i + s]
            equations.append(physical)
        stats["local_tests"] += len(local_ball)
    global_rows = integer_kernel_rows(equations, n)
    assert len(global_rows) <= 4 * r
    if not global_rows:
        return set()
    basis, rank = fmpq_mat(global_rows).rref()
    nums, den = basis.numer_denom()
    columns = [[int(nums[i, j]) for i in range(rank)] for j in range(n)]
    den = int(den)
    hits = set()
    for v, _ in ball(rank, B):
        nums = [sum(a * b for a, b in zip(v, col)) for col in columns]
        if any(a % den for a in nums):
            continue
        f = tuple(a // den for a in nums)
        if 0 < energy(f) <= B and evaluate(f, omega, p) == 0:
            hits.add(f)
    stats["max_physical_dimension"] = max(stats["max_physical_dimension"], rank)
    return hits


def one_block_replay():
    """Each layer permits a matched reciprocal of 1+t X^2 in both product arms."""
    n, p, omega = 16, 4993, 469
    m = n // 4
    anchors = reduce_rows(native_basis(n, p, omega), 0.99)
    B = min(map(energy, anchors))
    assert B == 4 and p > B**6
    cycle = root_cycles(n, p, omega, 5)[0]
    roots = cycle[1::2]
    xi = pow(roots[0], m, p)
    assert all(pow(r, m, p) == xi for r in roots)
    # p^2 > B^(n/2), so a native word in this ball has no zero on these roots.
    assert p**2 > B ** (n // 2)
    actions = []
    for t in range(1, 9):
        assert all(
            (1 + t * r * r) % p for cyc in root_cycles(n, p, omega, 5) for r in cyc
        )
        actions.append([pow(1 + t * r * r, -1, p) for r in roots])
    powers = [pow(xi, i, p) for i in range(4)]
    local_ball = [(x, eval_blocks(x, powers, p)) for x, c in ball(12, B) if c]
    inv_m = pow(m, -1, p)
    stats = Counter()
    found = set()
    details = []
    for index, a in enumerate(anchors):
        if energy(a) <= B:
            continue
        start = [evaluate(a, r, p) for r in roots]
        if 0 in start:
            continue
        values = [start]
        # Only subspaces are propagated; no path or physical word travels with a row.
        for action in actions:
            basis = {}
            for row in values:
                keep_independent(row, basis, p)
                keep_independent(diagonal(row, action, p), basis, p)
            values = list(basis.values())
            stats["max_value_rank"] = max(stats["max_value_rank"], len(values))
        assert len(values) == 2
        space = [
            [
                inv_m * sum(v * pow(root, -j, p) for v, root in zip(row, roots)) % p
                for j in range(m)
            ]
            for row in values
        ]
        hit = block_span_lifts(space, p, omega, B, local_ball, stats)
        found.update(hit)
        stats["seeds"] += 1
        if hit:
            details.append((index, energy(a), len(hit)))
    reference = direct_ball(n, p, omega, B)
    assert found and found <= reference and min(map(energy, reference)) == B

    # Independent ablation, after selection. Enumerate literal projective readings,
    # and compare with all exact short native words, including unreturned ones.
    def projective(v):
        inv = pow(v[0], -1, p)
        return tuple(inv * x % p for x in v)

    correct = {projective([evaluate(f, r, p) for r in roots]) for f in reference}
    total_literal = 0
    for a in anchors:
        if energy(a) <= B:
            continue
        states = {projective([evaluate(a, r, p) for r in roots])}
        for action in actions:
            states |= {projective(diagonal(v, action, p)) for v in states}
        assert len(states) == 2 ** len(actions) and states.isdisjoint(correct)
        total_literal += len(states)
    print(
        "one-block post-selection check",
        total_literal,
        "literal profiles; zero exact matches",
    )
    print(
        "one-block input",
        (n, p, omega),
        "incumbent",
        B,
        "matched-binomial layers",
        len(actions),
    )
    print(
        "one-block local search",
        dict(stats),
        "successful (seed,energy,word count)",
        details,
        "verified minima",
        len(found),
        "of",
        len(reference),
    )


if __name__ == "__main__":
    replay()
    nonintegral_replay()
    one_block_replay()
