"""Exact relative carry collisions and a deterministic conductor cut at n=8.

Requires python-flint. All scale choices and child prices precede the
independent enumeration of native shells used to audit the result.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import isqrt

from flint import fmpz_mat
from folded_anchor_windows import (
    energy,
    evaluate,
    first_in_ball,
    integer_rows,
    reduce_rows,
)


def center(x, p):
    return (x + p // 2) % p - p // 2


@lru_cache(None)
def dedekind(a, b):
    """Classical sawtooth sum on units, by Euclidean reciprocity."""
    if b == 1:
        return Fraction(0)
    a %= b
    reciprocity = Fraction(a * a + b * b + 1, 12 * a * b) - Fraction(1, 4)
    return reciprocity - dedekind(b % a, a)


def covariance(n, p, omega):
    inverse_two = pow(2, -1, p)

    def entry(v):
        numerator = (
            2 * dedekind(v, p)
            - dedekind(2 * v % p, p)
            - dedekind(v * inverse_two % p, p)
        )
        return numerator / (p - 1)

    return [[entry(pow(omega, j - i, p)) for j in range(n)] for i in range(n)]


def relative_rows(scale, n, d, p, omega):
    return [
        [center(scale * pow(omega, i + j * (n // d), p), p) for i in range(n)]
        for j in range(d)
    ]


def tent_denominators(d, cap):
    counts = [1] + [0] * (cap - 1)
    for _ in range(d):
        out = [0] * cap
        for grade, ways in enumerate(counts):
            radius = isqrt(cap - 1 - grade)
            for z in range(-radius, radius + 1):
                out[grade + z * z] += ways
        counts = out
    return [sum(counts[j] * (k - j) ** 2 for j in range(k)) for k in range(cap + 1)]


def positive_definite(matrix):
    n = matrix.nrows()
    return all(
        fmpz_mat([[matrix[i, j] for j in range(k)] for i in range(k)]).det() > 0
        for k in range(1, n + 1)
    )


def variance_bound(total, denominator, cap):
    """Strict upper certificate on cap times the maximal covariance eigenvalue."""
    n = total.nrows()
    scale = 256
    lo = 0
    hi = 1 + cap * scale * int(sum(total[i, i] for i in range(n))) // denominator
    ident = fmpz_mat([[int(i == j) for i in range(n)] for j in range(n)])
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if positive_definite(mid * denominator * ident - scale * cap * total):
            hi = mid
        else:
            lo = mid
    assert positive_definite(hi * denominator * ident - scale * cap * total)
    return Fraction(hi, scale)


def tent_bound(variance, denominators):
    return max(
        ((k - variance) ** 2 / denominator, k)
        for k, denominator in enumerate(denominators)
        if k > variance
    )


def child_basis(rows_s, rows_t):
    matrix = fmpz_mat(
        [[x - y for x, y in zip(a, b)] for a, b in zip(rows_s, rows_t)]
    ).transpose()
    hnf, change = matrix.hnf(transform=True)
    d = matrix.ncols()
    n = matrix.nrows()
    assert hnf == change * matrix and hnf.rank() == d and abs(change.det()) == 1
    kernel = fmpz_mat(integer_rows(change)[d:]).hnf()
    assert kernel * matrix == fmpz_mat(n - d, d)
    return tuple(tuple(row) for row in integer_rows(kernel))


def physical_shell(dimension, grade):
    if dimension == 0:
        if grade == 0:
            yield ()
        return
    radius = isqrt(grade)
    for x in range(-radius, radius + 1):
        for rest in physical_shell(dimension - 1, grade - x * x):
            yield (x, *rest)


def price_pairs(rows, pairs, cap, omega, p):
    seen = set()
    winner = None
    best_pair = None
    limit = cap
    nodes = 0
    for s, t in pairs:
        key = child_basis(rows[s], rows[t])
        if key in seen:
            continue
        seen.add(key)
        assert all(evaluate(row, omega, p) == 0 for row in key)
        basis = reduce_rows([list(row) for row in key], 0.99)
        while limit > 0:
            found, visited = first_in_ball(basis, limit)
            nodes += visited
            if found is None:
                break
            assert evaluate(found, omega, p) == 0 and 0 < energy(found) <= limit
            winner = tuple(found)
            best_pair = s, t
            limit = energy(found) - 1
    assert winner is not None
    print(
        "pairs, distinct rank-four children, exact enumeration nodes",
        len(pairs),
        len(seen),
        nodes,
    )
    print("true optimum, scale pair, witness", energy(winner), best_pair, winner)

    return winner


def trace_greedy_menu(n, d, p, omega, cap):
    # Scales differing by a lower-field rotation have identical Gram matrices.
    # At each step minimize tr((G+M)^2) exactly and break ties by the scale.
    families = {}
    for seed in range(1, 4 * n + 1):
        group = tuple(
            sorted({seed * pow(omega, j * (n // d), p) % p for j in range(2 * d)})
        )
        if group not in families:
            matrix = fmpz_mat(relative_rows(seed, n, d, p, omega))
            families[group] = matrix.transpose() * matrix
    used = dict.fromkeys(families, 0)
    denom = tent_denominators(d, 32)
    total = fmpz_mat(n, n)
    scales = []
    while any(used[g] < len(g) for g in families):

        def objective(g, current=total):
            squared = (current + families[g]) ** 2
            return sum(squared[i, i] for i in range(n)), g[used[g]]

        best = min((g for g in families if used[g] < len(g)), key=objective)
        scales.append(best[used[best]])
        total += families[best]
        used[best] += 1
        v = variance_bound(total, len(scales) * p * p, cap)
        prob, k = tent_bound(v, denom)
        if prob * len(scales) > 1:
            print(
                "input seeds, distinct scale types, available scales, selected menu",
                4 * n,
                len(families),
                sum(map(len, families)),
                scales,
            )
            print("selected menu certificate: variance, K, probability", v, k, prob)
            return scales
    raise AssertionError("greedy scale menu did not certify coverage")


def two_orbit_menu(rows, n, d, p, omega, cap, average_orientations=False):
    lower_rotations = [pow(omega, j * (n // d), p) for j in range(2 * d)]
    representatives = sorted(
        {min(s * r % p for r in lower_rotations) for s in range(1, 4 * n + 1)}
    )
    grams = {}
    orientations = n // d if average_orientations else 1
    for s in representatives:
        gram = fmpz_mat(n, n)
        for j in range(orientations):
            matrix = fmpz_mat(rows[s * pow(omega, j, p) % p])
            gram += matrix.transpose() * matrix
        grams[s] = gram
    identity = fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])
    for trial, (s, t) in enumerate(combinations(representatives, 2), 1):
        total = grams[s] + grams[t]
        if positive_definite(3 * orientations * p * p * identity - cap * total):
            v = variance_bound(total, 2 * orientations * p * p, cap)
            print(
                "orbit representatives, pair tests, first successful pair, variance",
                len(representatives),
                trial,
                (s, t),
                v,
            )
            return [(0, s), (0, t)] + [(s, t * r % p) for r in lower_rotations]
    raise AssertionError("two-orbit packing did not certify coverage")


def averaged_native_orbit():
    n, d, p, omega, cap = 8, 4, 97, 8, 4
    rows = {s: relative_rows(s, n, d, p, omega) for s in range(p)}
    pairs = two_orbit_menu(rows, n, d, p, omega, cap, average_orientations=True)
    s, t = pairs[0][1], pairs[1][1]
    assert (s, t) == (1, 10)
    matrices = [fmpz_mat(rows[a]) for a in (s, t)]
    direct = sum((a.transpose() * a for a in matrices), fmpz_mat(n, n))
    identity = fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])
    assert not positive_definite(3 * p * p * identity - cap * direct)
    assert variance_bound(direct, 2 * p * p, cap) == Fraction(151, 64)
    winner = price_pairs(rows, pairs, cap, omega, p)

    def covered(x):
        column = fmpz_mat([[v] for v in x])
        return any(
            fmpz_mat(rows[a]) * column == fmpz_mat(rows[b]) * column for a, b in pairs
        )

    minima = [
        x
        for grade in range(1, cap + 1)
        for x in physical_shell(n, grade)
        if evaluate(x, omega, p) == 0
    ]
    assert (
        len(minima) == 16 and winner in minima and all(energy(x) == cap for x in minima)
    )
    missed = [x for x in minima if not covered(x)]
    assert len(missed) == 8
    assert all(covered((-x[-1], *x[:-1])) for x in missed)
    sample = (-1, 0, -1, 0, 0, -1, -1, 0)
    assert sample in missed
    sample_column = fmpz_mat([[c] for c in sample])
    sample_signatures = [
        tuple(int(z) for z in matrix * sample_column) for matrix in matrices
    ]
    assert sample_signatures == [(p, 0, 0, p), (0, 0, -p, 0)]
    rotated_column = fmpz_mat([[c] for c in (-sample[-1], *sample[:-1])])
    assert matrices[0] * rotated_column == fmpz_mat(d, 1)
    print(
        "p=97 minima, original orientations missed, recovered by one rotation",
        len(minima),
        len(missed),
        len(missed),
    )


def degree_sixteen_prefix():
    n, d, p, omega, cap = 16, 8, 1153, 194, 4
    total = fmpz_mat(n, n)
    den = tent_denominators(d, 24)
    for s in range(1, p):
        matrix = fmpz_mat(relative_rows(s, n, d, p, omega))
        total += matrix.transpose() * matrix
        if s % 64 == 0:
            v = variance_bound(total, s * p * p, cap)
            prob, k = tent_bound(v, den)
            if s * prob > 1:
                print(
                    "degree-16 first edge only: scales, variance, K, probability",
                    s,
                    v,
                    k,
                    prob,
                )
                return
    raise AssertionError("degree-sixteen prefix did not pass")


def run():
    n, d, p, omega, cap = 8, 4, 337, 191, 6
    assert pow(omega, n, p) == p - 1
    rows = {s: relative_rows(s, n, d, p, omega) for s in range(1, p)}
    cov = covariance(n, p, omega)
    ambient = fmpz_mat([r[0] for r in rows.values()])
    direct = ambient.transpose() * ambient
    assert all(
        cov[i][j] == Fraction(int(direct[i, j]), (p - 1) * p * p)
        for i in range(n)
        for j in range(n)
    )
    for r in rows.values():
        assert all(
            r[j]
            == [
                r[0][(i + j * (n // d)) % n]
                * (-1 if (i + j * (n // d)) // n % 2 else 1)
                for i in range(n)
            ]
            for j in range(d)
        )

    denominators = tent_denominators(d, 32)
    full_v = variance_bound(d * direct, (p - 1) * p * p, cap)
    full_prob, full_k = tent_bound(full_v, denominators)
    print(
        "full family variance bound, tent K, collision lower bound",
        full_v,
        full_k,
        full_prob,
    )
    print(
        "distinct ordered scales, success lower bound",
        ((p - 1) * full_prob - 1) / (p - 2),
    )
    total = fmpz_mat(n, n)
    for size in range(1, p):
        m = fmpz_mat(rows[size])
        total += m.transpose() * m
        if size % 8:
            continue
        v = variance_bound(total, size * p * p, cap)
        prob, k = tent_bound(v, denominators)
        if prob * size > 1:
            break
    else:
        raise AssertionError("no all-word menu")
    print(
        "first certified prefix on grid of eight scales, variance bound, tent K, probability",
        size,
        v,
        k,
        prob,
    )
    winner = price_pairs(rows, list(combinations(range(1, size + 1), 2)), cap, omega, p)
    small = trace_greedy_menu(n, d, p, omega, cap)
    second_winner = price_pairs(rows, list(combinations(small, 2)), cap, omega, p)

    ray_pairs = two_orbit_menu(rows, n, d, p, omega, cap)
    rows[0] = relative_rows(0, n, d, p, omega)
    orbit_winner = price_pairs(rows, ray_pairs, cap, omega, p)

    # Independent physical audit uses no carry kernel or Gram bound.
    minima = [
        word
        for grade in range(1, energy(winner) + 1)
        for word in physical_shell(n, grade)
        if evaluate(word, omega, p) == 0
    ]
    assert (
        len(minima) == 16
        and winner in minima
        and second_winner in minima
        and orbit_winner in minima
        and all(energy(x) == 6 for x in minima)
    )

    def signature(s, x):
        values = [sum(a * b for a, b in zip(row, x)) for row in rows[s]]
        assert all(val % p == 0 for val in values)
        return tuple(val // p for val in values)

    orbit_scales = [pow(omega, j, p) for j in range(2 * n)]
    assert all(len({signature(s, x) for s in orbit_scales}) == 2 * n for x in minima)
    hit_range = []
    for x in minima:
        multiplicities = Counter(signature(s, x) for s in range(1, size + 1))
        hit_range.append(sum(m * (m - 1) // 2 for m in multiplicities.values()))
    print(
        "rotational signatures per minimum, colliding prefix pairs per minimum",
        2 * n,
        (min(hit_range), max(hit_range)),
    )


if __name__ == "__main__":
    run()
    averaged_native_orbit()
    degree_sixteen_prefix()
