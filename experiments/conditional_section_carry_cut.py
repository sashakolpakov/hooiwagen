"""Replay exact rational carrier tightening after a native section cut."""

from collections import Counter
from fractions import Fraction
from itertools import combinations

import numpy as np
from conductor_profile_dual_cut import (
    affordable_fiber,
    cut_profile,
    grade_profiles,
    lane_words,
    native_carries,
    rational_rows,
)
from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from flint import fmpq, fmpq_mat
from scipy.optimize import linprog


def rational(value):
    return Fraction(int(value.p), int(value.q))


def section_basis(equations, powers, prime):
    size = len(powers)
    count = len(equations)
    if equations:
        equations, _ = fmpq_mat(equations).numer_denom()
        echelon, change = equations.transpose().hnf(transform=True)
        rows = [
            tuple(map(int, row))
            for image, row in zip(echelon.tolist(), change.tolist())
            if not any(image)
        ]
    else:
        rows = [tuple(int(i == j) for i in range(size)) for j in range(size)]
    values = [dot(row, powers) % prime for row in rows]
    pivot = next((i for i, value in enumerate(values) if value), None)
    if pivot is not None:
        base = rows[pivot]
        inv = pow(values[pivot], -1, prime)
        rows = [
            tuple(
                prime * value if j == pivot else value - (values[j] * inv % prime) * b
                for value, b in zip(row, base)
            )
            for j, row in enumerate(rows)
        ]
    assert len(rows) == size - count
    assert all(dot(row, powers) % prime == 0 for row in rows)
    return fmpq_mat(rows)


def reduced_forms(basis, grades, degree):
    metrics = [fmpq(1, e) for e in grades for _ in range(degree)]
    weighted = fmpq_mat(
        [[x * w for x, w in zip(row, metrics)] for row in basis.tolist()]
    )
    dual_gram = (weighted * basis.transpose()).inv()
    ambient = dual_gram * weighted
    assert ambient * basis.transpose() == fmpq_mat(
        [[int(i == j) for i in range(basis.nrows())] for j in range(basis.nrows())]
    )
    gram, _ = dual_gram.numer_denom()
    reduced, change = gram.lll(rep="gram", gram="exact", delta=0.99, transform=True)
    assert reduced == change * gram * change.transpose()
    rows = [tuple(row) for row in (change * ambient).tolist()]
    extra = [
        tuple(a + sign * b for a, b in zip(v, w))
        for v, w in combinations(rows[: min(4, len(rows))], 2)
        for sign in (-1, 1)
    ]
    return rows + extra


def integral_extrema(row, grades, degree):
    numer, denominator = fmpq_mat([row]).numer_denom()
    return native_carries(
        [int(x) for x in numer.tolist()[0]], grades, int(denominator), degree
    )


def multiplication_rows(lane_equations, cutoff):
    columns = []
    right_sides = []
    for index, (words, columns_local) in enumerate(lane_equations):
        for word in words:
            columns.append(
                tuple(float(dot(row, word)) for row in columns_local)
                + tuple(-float(index == j) for j in range(len(lane_equations)))
            )
        right_sides.extend(-float(dot(cutoff[index], word)) for word in words)
    return np.asarray(columns), np.asarray(right_sides)


def extension(row, equations, grades, degree):
    """Numerical proposal only. Recheck any returned reading in exact arithmetic."""
    data = [
        (
            lane_words(degree, grade),
            [eq[j * degree : (j + 1) * degree] for eq in equations],
        )
        for j, grade in enumerate(grades)
    ]
    objective = [0.0] * len(equations) + [1.0] * len(grades)
    constraints, rhs = multiplication_rows(
        data, [row[j * degree : (j + 1) * degree] for j in range(len(grades))]
    )
    result = linprog(
        objective, A_ub=constraints, b_ub=rhs, bounds=(None, None), method="highs"
    )
    if not result.success or result.fun >= 1:
        return None
    multipliers = [
        Fraction(float(t)).limit_denominator(10**6) for t in result.x[: len(equations)]
    ]
    multipliers = [fmpq(t.numerator, t.denominator) for t in multipliers]
    return tuple(
        x + dot(multipliers, column) for x, column in zip(row, zip(*equations))
    )


def shrink(section, grades, degree, powers, prime, stats, optimise=False):
    size = len(powers)
    while len(section) < size - 4 and section:
        basis = section_basis(section, powers, prime)
        candidates = reduced_forms(basis, grades, degree)
        new = []
        for row in candidates:
            stats["comparisons"] += 1
            limits = integral_extrema(row, grades, degree)
            if limits is None:
                return None
            if limits == (0, 0):
                new.append(row)
                stats["direct_zero"] += 1
                continue
            if optimise:
                stats["lp"] += 1
                candidate = extension(row, section, grades, degree)
                if candidate is not None and integral_extrema(
                    candidate, grades, degree
                ) == (0, 0):
                    new.append(row)
                    stats["conditional_zero"] += 1
        if not new:
            break
        enlarged = rational_rows(section + new, size)
        assert len(enlarged) > len(section)
        stats["renewal"] += 1
        section = enlarged
    return section


def run(n=16, prime=47809, root=21588, lanes=4):
    weights = tuple(pow(root, i, prime) for i in range(n))
    cap = min(map(energy, native_rows(prime, weights))) - 1
    degree = n // lanes
    baseline_stats, direct_stats, conditional_stats = Counter(), Counter(), Counter()
    sets = [set(), set()]
    ranks = [Counter(), Counter()]
    comparisons = Counter()
    for profile in grade_profiles(lanes, cap):
        active = tuple(j for j, grade in enumerate(profile) if grade)
        if not active:
            continue
        sites = tuple(j + k * lanes for j in active for k in range(degree))
        powers = [weights[i] for i in sites]
        grades = [profile[j] for j in active]
        section = cut_profile(
            powers, prime, grades, degree, baseline_stats, signed=True
        )
        if section is None:
            continue
        initial = len(powers) - len(section)
        direct = shrink(section, grades, degree, powers, prime, direct_stats)
        conditional = shrink(
            section, grades, degree, powers, prime, conditional_stats, optimise=True
        )
        d_rank = len(powers) - len(direct) if direct is not None else 0
        c_rank = len(powers) - len(conditional) if conditional is not None else 0
        comparisons[initial, d_rank, c_rank] += 1
        for i, (residual, counts) in enumerate(
            ((direct, direct_stats), (conditional, conditional_stats))
        ):
            if residual is None:
                continue
            for local in affordable_fiber(
                residual, grades, degree, powers, prime, counts
            ):
                full = [0] * n
                for site, value in zip(sites, local):
                    full[site] = value
                ranks[i][initial, len(powers) - len(residual)] += 1
                for _ in range(degree):
                    sets[i].add(tuple(full))
                    full = [-z for z in full[-lanes:]] + full[:-lanes]
    truth = {word for word in SplitBall(prime, weights, cap).fiber(0, cap) if any(word)}
    assert (
        len(truth) == 32
        and min(map(energy, truth)) == 8
        and sets[0] == sets[1] == truth
    )
    print("Direct", dict(direct_stats), "winning", dict(ranks[0]), flush=True)
    print("Conditional", dict(conditional_stats), "winning", dict(ranks[1]), flush=True)
    print("Ranks initial/direct/conditional", sorted(comparisons.items()), flush=True)


if __name__ == "__main__":
    run()
