"""Homogeneous two-reading blocks for the native carrier flag.

Run python3 experiments/native_centered_blocks.py. Each reduction keeps a
single primitive line or a saturated plane through zero. All block fibers are integral images
of the original congruence. No target, cap or off-center branch is used.
"""

import json
from collections import Counter
from itertools import product
from math import gcd, lcm

from deterministic_gram_lll import lll_basis
from exact_svp import enumerate_minimum, matmul, matrix_vector, transpose
from native_binary_row_slicing import precompute_residuals
from native_centered_gauss import order_menu, reading_basis
from native_full_lane_join import energy, kernel_incumbent
from native_interval_inverse import dot, nearest_integer
from native_interval_progressions import centered, inverse_numerators


def linear_combination(weights, vectors):
    return tuple(dot(weights, column) for column in zip(*vectors))


def shortest_line(basis):
    gram = tuple(tuple(dot(a, b) for b in basis) for a in basis)
    scale = lcm(*(x.denominator for row in gram for x in row))
    integer_gram = tuple(tuple(int(x * scale) for x in row) for row in gram)
    change = lll_basis(integer_gram)
    reduced = matmul(transpose(change), matmul(integer_gram, change))
    dimension = len(basis)
    # With 3/4-LLL each GS square is at least ||b1||^2/2^(dimension-1).
    # Below ||b1||^2 this gives at most 2^dimension+1 candidates per level.
    node_limit = (2**dimension + 2) ** (dimension + 1)
    minimum, reduced_minima, nodes = enumerate_minimum(
        reduced, reduced[0][0], node_limit=node_limit
    )
    directions = [matrix_vector(change, v) for v in reduced_minima]
    # Physical lexicographic ties are independent of the LLL implementation.
    coeffs, word = min(
        ((v, linear_combination(v, basis)) for v in directions),
        key=lambda pair: pair[1],
    )
    assert energy(word) * scale == minimum and gcd(*coeffs) == 1
    return word, coeffs, nodes


def bezout(a, b):
    x, y, u, v = 1, 0, 0, 1
    while b:
        q, rem = divmod(a, b)
        a, b = b, rem
        x, u = u, x - q * u
        y, v = v, y - q * v
    return (a, x, y) if a >= 0 else (-a, -x, -y)


def complete_primitive(u):
    # Left row operations send u to (1,0,0). Inversion completes u to a basis.
    transform = [[int(i == j) for j in range(3)] for i in range(3)]
    v = list(u)
    for i in (1, 2):
        a, b = v[0], v[i]
        if not b:
            continue
        g, x, y = bezout(a, b)
        left, right = transform[0], transform[i]
        transform[0] = [x * z + y * t for z, t in zip(left, right)]
        transform[i] = [(-b * z + a * t) // g for z, t in zip(left, right)]
        v[0], v[i] = g, 0
    if v[0] == -1:
        transform[0] = [-x for x in transform[0]]
    den, inv = inverse_numerators(transform)
    assert den == 1 and tuple(inv[j][0] for j in range(3)) == u
    return transpose(inv)


def shortest_plane(basis):
    first, u, nodes = shortest_line(basis)
    _, a, b = complete_primitive(u)
    roots = [linear_combination(c, basis) for c in (a, b)]
    length = energy(first)
    reduced_gram = tuple(
        tuple(dot(x, y) - dot(x, first) * dot(y, first) / length for y in roots)
        for x in roots
    )
    den = lcm(*(x.denominator for row in reduced_gram for x in row))
    change = transpose(lll_basis(tuple(tuple(int(x * den) for x in row) for row in reduced_gram)))
    lifts = [linear_combination(c, (a, b)) for c in change]
    candidates = []
    for j, k in product((-1, 0, 1), repeat=2):
        if j == k == 0:
            continue
        # A shortest projection lifts with squared length <= 4 lambda_proj^2 / 3.
        # The binary reduced GS lengths are >= lambda_proj^2 / 2. All possible
        # quotient candidates under that cap have |k|<=1 and |j|<=1.
        c = linear_combination((j, k), lifts)
        physical = linear_combination(c, basis)
        t = -dot(first, physical) / length
        nearest = nearest_integer(t)
        values = (nearest, nearest - 1) if 2 * (nearest - t) == 1 else (nearest,)
        for shift in values:
            v = tuple(z + shift * w for z, w in zip(c, u))
            word = linear_combination(v, basis)
            candidates.append((energy(word), word, v))
    _, second, v = min(candidates)
    # Primitive quotient coordinates (j,k) imply integral saturation.
    minors = [u[i] * v[j] - u[j] * v[i] for i in range(3) for j in range(i)]
    assert gcd(*minors) == 1
    return [first, second], [u, v], nodes, len(candidates)


def blocked_word(weights, schedule, p, order, initial_additions, keep_plane=False):
    rows = precompute_residuals([schedule[i] for i in order])
    _, multiplier, normal, _ = rows[0]
    basis = [normal if multiplier else tuple(p * a for a in normal)]
    tags = [pow(multiplier, -1, p)] if multiplier else None
    next_cut = initial_additions
    stats = Counter()
    for j, (row, multiplier, normal, _) in enumerate(rows[1:], start=1):
        first_observed = tags is None and multiplier != 0
        modulus = 1 if first_observed else p
        extended = []
        for k, v in enumerate(basis):
            value = 0 if tags is None else centered(multiplier * tags[k], p)
            correction = value - dot(row, v)
            extended.append(tuple(a + correction * b for a, b in zip(v, normal)))
        extended.append(tuple(modulus * b for b in normal))
        if first_observed:
            tags = [0] * len(basis) + [pow(multiplier, -1, p)]
        elif tags is not None:
            tags = tags + [0]
        basis = extended

        if keep_plane and j < len(rows) - 1:
            if len(basis) == 3:
                basis, retained, nodes, candidates = shortest_plane(basis)
                if tags is not None:
                    tags = [dot(v, tags) % p for v in retained]
                stats["plane_selections"] += 1
                stats["sphere_nodes"] += nodes
                stats["nearest_quotient_lifts"] += candidates
        elif j == next_cut or j == len(rows) - 1:
            stats[f"dimension_{len(basis)}"] += 1
            shortest, coeffs, nodes = shortest_line(basis)
            stats["sphere_nodes"] += nodes
            if tags is not None:
                tags = [dot(coeffs, tags) % p]
            basis = [shortest]
            next_cut = j + 2

    assert len(basis) == 1 and all(x.denominator == 1 for x in basis[0])
    word = tuple(int(x) for x in basis[0])
    assert any(word) and dot(word, weights) % p == 0
    content = gcd(*word)
    assert content == 1 or (content == p and dot([x // p for x in word], weights) % p)
    return word, stats


def replay(n, p, omega):
    weights, schedule = reading_basis(n, p, omega)
    best = None
    table = []
    for initial, keep_plane in ((2, False), (1, False), (2, True)):
        hist = Counter()
        work = Counter()
        for name, order in order_menu(n):
            word, counts = blocked_word(weights, schedule, p, order, initial, keep_plane)
            q = energy(word)
            hist[q] += 1
            work.update(counts)
            if best is None or q < best["energy"]:
                best = {"first_additions": initial, "keep_plane": keep_plane, "order": name, "energy": q, "word": word}
        table.append({"first_additions": initial, "keep_plane": keep_plane, "energies": dict(sorted(hist.items())), **work})
    return {"n": n, "p": p, "omega": omega, "best": best, "trials": table,
            "ordinary_gram_lll": energy(kernel_incumbent(p, weights))}


if __name__ == "__main__":
    print(json.dumps([replay(8, 3217, 279), replay(16, 1153, 194)], indent=2))
