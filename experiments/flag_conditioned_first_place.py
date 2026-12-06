#!/usr/bin/env python3
"""Exact uniform-flag conditioning on the actual mod-π first place of a native ideal."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from random import Random

import numpy as np
from flint import fmpz_mat


def rank_columns(columns, dimension):
    pivots = {}
    for col in columns:
        value = [int(v) % 3 for v in col]
        for i in range(dimension):
            if not value[i]:
                continue
            if i in pivots:
                z = value[i]
                value = [(a - z * b) % 3 for a, b in zip(value, pivots[i])]
            else:
                z = pow(value[i], -1, 3)
                pivots[i] = [(a * z) % 3 for a in value]
                break
    return len(pivots)


def first_place(vector):
    # In the intrinsic F9 quartet, t^2 = 1-t and π=1+t+t^3 vanishes.
    width = len(vector) // 4
    out = [[] for _ in range(width)]
    powers = ((1, 0), (0, 1), (1, -1), (-1, -1))
    for idx in range(width):
        out[idx] = [sum(int(vector[idx + width * j]) * powers[j][c]
                        for j in range(4)) % 3 for c in range(2)]
    return np.asarray(out, dtype=np.int64).flatten()


def basis(n, p, omega):
    h = [pow(omega, j, p) for j in range(n)]
    inside = np.zeros((n // 2, n), dtype=np.int64)
    outside = np.zeros_like(inside)
    inside[0, 0] = p
    for j in range(1, n // 2):
        inside[j, 2 * j] = 1
        inside[j, 0] = -h[2 * j]
    for j in range(n // 2):
        outside[j, 2 * j + 1] = 1
        outside[j, 0] = -h[2 * j + 1]
    reduced = fmpz_mat(inside.tolist()).lll()
    inside = np.array(reduced.tolist(), dtype=np.int64)
    # Reduce odd coset representatives; the integer shifts preserve the basis.
    for i, row in enumerate(outside):
        coeff = np.linalg.lstsq(inside.T, row, rcond=None)[0]
        outside[i] -= np.rint(coeff).astype(np.int64) @ inside
    for row in np.vstack((inside, outside)):
        assert int(row @ np.array(h)) % p == 0
    return inside, outside


def affine_solutions(columns, target):
    # Select pivots and eliminate over F3. Each setting of free symbols has one lift.
    mat = np.array(columns, dtype=np.int64).T.copy() % 3
    rhs = np.asarray(target, dtype=np.int64).copy() % 3
    dim, length = mat.shape
    pivot = []
    for j in range(length):
        i = len(pivot)
        if i == dim:
            break
        swaps = np.flatnonzero(mat[i:, j])
        if not len(swaps):
            continue
        k = i + int(swaps[0])
        mat[[i, k]], rhs[[i, k]] = mat[[k, i]], rhs[[k, i]]
        unit = pow(int(mat[i, j]), -1, 3)
        mat[i] = unit * mat[i] % 3
        rhs[i] = unit * rhs[i] % 3
        for k in range(dim):
            if k != i:
                factor = int(mat[k, j])
                mat[k] = (mat[k] - factor * mat[i]) % 3
                rhs[k] = (rhs[k] - factor * rhs[i]) % 3
        pivot.append(j)
    assert len(pivot) == dim
    free = [j for j in range(length) if j not in pivot]
    for digits in product(range(3), repeat=len(free)):
        sol = np.zeros(length, dtype=np.int64)
        sol[free] = digits
        sol[pivot] = (rhs - mat[:, free] @ sol[free]) % 3
        yield tuple(int(z) for z in sol)


def verify():
    n, p, omega, b = 32, 5953, 2840, 2
    inside, outside = basis(n, p, omega)
    reservoir, residues = [], []
    for row in inside:
        key = first_place(row)
        if rank_columns(residues + [key], n // 2) > len(residues):
            reservoir.append(row)
            residues.append(key)
    length = len(reservoir)
    assert length == n // 4
    exterior = outside[:2]
    generators = np.vstack((reservoir, exterior))
    rr = Random(20261204)
    transform = np.asarray([[rr.randrange(3) for _ in range(n // 2)] for _ in range(b)])
    cols = np.array([transform @ first_place(row) % 3 for row in generators])
    rhs_space = list(product(range(3), repeat=b))
    tally = Counter()
    hgood = Counter()
    posterior_good = Counter()
    by_outer = Counter()
    costs = {}
    flags = []
    total = 4 ** length * 4
    # Direct original law, after summing out its hidden local flags.
    words = 0
    native_checks = 0
    weight_vector = np.array([pow(omega, i, p) for i in range(n)])
    signs = list(product((-1, 1), repeat=2))
    for code in product(range(3), repeat=length):
        inside_coeff = tuple(0 if z == 0 else (1 if z == 1 else -1) for z in code)
        multiplicity = 2 ** code.count(0)
        initial = np.asarray(inside_coeff) @ generators[:length]
        for out in signs:
            x = initial + np.array(out) @ exterior
            key = tuple(int(z) for z in transform @ first_place(x) % 3)
            linear_key = tuple(int(z) for z in np.asarray(inside_coeff + out) @ cols % 3)
            assert key == linear_key and int(x @ weight_vector) % p == 0
            native_checks += 1
            tally[key] += multiplicity
            by_outer[key, out] += multiplicity
            cost = int(x @ x)
            costs[key, out] = min(costs.get((key, out), cost), cost)
            words += 1
    for bits in product((False, True), repeat=length):
        active = [j for j, present in enumerate(bits) if present]
        rk = rank_columns([cols[j] for j in active], b)
        flags.append((3 ** len(active), rk))
        if rk != b:
            continue
        for out in signs:
            shift = np.array(out) @ cols[length:]
            for key in rhs_space:
                rhs = (np.array(key) - shift) % 3
                for sol in affine_solutions([cols[j] for j in active], rhs):
                    digits = [0] * length
                    for j, a in zip(active, sol):
                        digits[j] = a
                    assert tuple(int(z) for z in (np.array(digits) @ cols[:length] + shift) % 3) == key
                    hgood[key, out] += 1
                    posterior_good[key, tuple(digits), out] += 1
    bad = Fraction(sum(w for w, r in flags if r < b), 4 ** length)
    defect = Fraction(sum(w * (3 ** (b - r) - 1) for w, r in flags), 4 ** length)
    by_used = {0: 0}
    for chosen in combinations(range(length), b):
        if rank_columns([cols[j] for j in chosen], b) != b:
            continue
        used = sum(1 << j for j in chosen)
        for mask, size in list(by_used.items()):
            if not mask & used:
                joined = mask | used
                by_used[joined] = max(by_used.get(joined, 0), size + 1)
    bases = max(by_used.values())
    holder = (1 + 2 * Fraction(1, 4) ** bases) ** b - 1
    assert defect <= holder
    cap = max(int(v @ v) for out in signs for v in [np.array(out) @ exterior])
    hidden_dist = Fraction()
    tv_out = Fraction()
    nontrivial_costs = {}
    comparisons = 0
    for key in rhs_space:
        good = sum(hgood[key, out] for out in signs)
        assert Fraction(good * 3 ** b, total) == 1 - bad
        assert len({hgood[key, out] for out in signs}) == 1
        postbad = 1 - Fraction(good, tally[key])
        hidden_dist = max(hidden_dist, postbad)
        assert postbad <= (defect + bad) / (1 + defect)
        # Overlap after local posterior inversions: each supported physical record
        # contributes good_flags(x) / sqrt(good_total * true_total).
        restored = sum(v for (ky, coeff, out), v in posterior_good.items() if ky == key)
        assert Fraction(restored ** 2, good * tally[key]) == 1 - postbad
        distance = sum(abs(Fraction(by_outer[key, out], tally[key]) - Fraction(1, 4))
                       for out in signs) / 2
        tv_out = max(tv_out, distance)
        for bound in range(1, cap + 1):
            feasible = [out for out in signs if costs[key, out] <= bound]
            true = sum(Fraction(by_outer[key, out], tally[key]) for out in feasible)
            baseline = Fraction(len(feasible), 4)
            assert abs(true - baseline) <= distance <= postbad
            if 0 < baseline < 1 and true != baseline:
                nontrivial_costs.setdefault(bound, (key, baseline, true))
            comparisons += 1
    assert nontrivial_costs
    for (_, digits, _), count in posterior_good.items():
        assert count <= 2 ** digits.count(0)
    assert sum(tally.values()) == total
    # A separate small all-hash check enumerates the entire 2x4 matrix ensemble.
    small_length = 4
    rank_weights = Counter()
    for tuple_cols in product(rhs_space, repeat=small_length):
        for mask in range(1 << small_length):
            selected = [tuple_cols[j] for j in range(small_length) if mask >> j & 1]
            rank_weights[rank_columns(selected, b), len(selected)] += 1
    mean_defect = Fraction(sum(num * 3 ** size * (3 ** (b - rank) - 1)
                               for (rank, size), num in rank_weights.items()),
                           3 ** (b * small_length) * 4 ** small_length)
    assert mean_defect == Fraction(3 ** b - 1, 2 ** small_length)
    print("native n,p,omega", n, p, omega, "trit rank, reservoir", b, length)
    print("physical words / original native checks", words, native_checks,
          "flag-decorated paths", total, "affine good solutions",
          sum(hgood.values()), "masks", len(flags))
    print("all syndrome physical counts (with flag multiplicities)", [tally[c] for c in rhs_space])
    print("unconditional failed flag rank, defect", bad, defect,
          "all-cell discarded posterior bound", (defect + bad) / (1 + defect))
    print("disjoint bases, fixed-hash Holder defect bound", bases, holder)
    print("maximum discarded true posterior / lower bound on worst squared overlap",
          hidden_dist, 1 - hidden_dist, "outside TV maximum", tv_out)
    report_cap = min(nontrivial_costs)
    print("inside reprice caps 1 through", cap, "comparisons", comparisons,
          "first nontrivial base vs true case", report_cap, nontrivial_costs[report_cap])
    print("independent exhaustive 2x4 matrix-mask checks", 3 ** (b * small_length) * 2 ** small_length,
          "mean defect", mean_defect)


if __name__ == "__main__":
    verify()
