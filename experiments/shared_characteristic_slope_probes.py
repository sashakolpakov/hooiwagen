"""Exact named-bin diagnostics for shared same-characteristic probes."""

from itertools import product
from math import isqrt, prod

import numpy as np
from congruence_dither_anchors import dot, energy, native_rows
from flint import fmpz_mod_ctx, fmpz_mod_mat
from native_support_sphere import sphere
from saturated_binomial_slope_menus import exact_cube, slopes


def centered_row(weights, prime, scale):
    return tuple((scale * w + prime // 2) % prime - prime // 2 for w in weights)


def source_rows(weights, prime, free, fields, rank):
    rows = []
    scales = []
    for scale in range(1, 4097):
        row = centered_row(weights, prime, scale)
        candidate = [[r[j] for j in free] for r in [*rows, row]]
        if all(fmpz_mod_mat(candidate, fmpz_mod_ctx(ell)).rank() == len(rows) + 1 for ell in fields):
            rows.append(row)
            scales.append(scale)
            if len(rows) == rank:
                return tuple(rows), tuple(scales)
    raise AssertionError("raw bank did not reach the intended rank")


def row_section(rows, free, ell):
    context = fmpz_mod_ctx(ell)
    pivots = []
    for j in free:
        candidate = [[r[i] for i in [*pivots, j]] for r in rows]
        if fmpz_mod_mat(candidate, context).rank() == len(pivots) + 1:
            pivots.append(j)
            if len(pivots) == len(rows):
                break
    assert len(pivots) == len(rows)
    fixed = [j for j in free if j not in pivots]
    square = fmpz_mod_mat([[row[j] for j in pivots] for row in rows], context)
    inverse = np.array([[int(v) for v in row] for row in square.inv().tolist()], dtype=np.int64)
    return pivots, fixed, inverse


def finite_check(n, prime, omega, word):
    weights = [pow(omega, j, prime) for j in range(n)]
    cap = energy(word)
    assert dot(weights, word) % prime == 0
    assert sphere(native_rows(prime, weights), cap - 1, 100_000) == (None, 77, False)
    free = tuple(j for j, v in enumerate(word) if j and abs(v) == 1)
    cube = exact_cube(word, free)

    # An aligned raw row can really be selective at the same characteristic.
    ell = 97
    alpha = next(a for a in range(2, ell) if pow(a, n, ell) == ell - 1)
    aligned_row = np.array([pow(alpha, j, ell) for j in range(n)], dtype=np.int64)
    aligned_value = int(aligned_row @ np.array(word) % ell)
    assert aligned_value
    aligned = (cube @ aligned_row) % ell == aligned_value
    aligned_menu = set(np.unique(slopes(cube, ell, alpha)[aligned])) - {-1}
    assert aligned_menu and 0 not in aligned_menu
    assert 0 in set(np.unique(slopes(cube, ell, alpha)))

    # All rows below come from the input native weight sequence, not an auxiliary field row.
    fields = (97, 193)
    rank = 10
    rows, scales = source_rows(weights, prime, free, fields, rank)
    targets = np.array([dot(row, word) for row in rows], dtype=np.int64)
    assert all(value % prime == 0 for value in targets)
    raw_ranges = [2 * (isqrt(cap * energy(row)) // prime) + 1 for row in rows]
    raw = np.array(rows, dtype=np.int64)
    pinned = np.array(word, dtype=np.int64)
    pinned[list(free)] = 0
    target = targets - raw @ pinned

    total_corrections = 0
    all_menu_sizes = []
    matched = []
    for ell in fields:
        alpha = next(a for a in range(2, ell) if pow(a, n, ell) == ell - 1)
        pivots, exceptions, inverse = row_section(rows, free, ell)
        pivot_lifts = []
        residues = []
        for eps in product((-1, 1), repeat=len(exceptions)):
            lift = (inverse @ (target % ell - raw[:, exceptions] % ell @ np.array(eps))) % ell
            record = pinned.copy()
            record[pivots] = lift
            record[exceptions] = eps
            residues.append(record)
            # The exact decoder checks pivot signs before any field evaluation.
            if all(x in (1, ell - 1) for x in lift):
                record = record.copy()
                record[pivots] = np.where(lift == 1, 1, -1)
                pivot_lifts.append(tuple(map(int, record)))
        total_corrections += len(residues)
        attained = np.all(cube @ raw.T % ell == targets % ell, axis=1)
        assert set(pivot_lifts) == set(map(tuple, cube[attained])) == {word}
        matched.append(len(pivot_lifts))
        for j in range(n):
            beta = pow(alpha, 2 * j + 1, ell)
            possible = set(np.unique(slopes(np.array(residues), ell, beta))) - {-1}
            truth = set(np.unique(slopes(cube[attained], ell, beta))) - {-1}
            assert truth <= possible
            all_menu_sizes.append(len(possible))

    print(f"aligned raw bin {int(np.sum(aligned))}/{len(cube)}, menu {len(aligned_menu)} of 98, excludes zero")
    print(f"native centered scales={scales}, exact raw carry box size={prod(raw_ranges)}")
    print(f"common native rows rank={rank} on {len(free)} free signs, corrections={total_corrections}")
    print(f"{len(all_menu_sizes)} slope overmenus size {min(all_menu_sizes)}..{max(all_menu_sizes)}, exact matches={matched}")


if __name__ == "__main__":
    finite_check(
        16, 1339595329, 883076943,
        (1, -1, -1, 1, 1, -1, -1, 1, -1, 1, 0, -1, -1, -1, -1, -1),
    )
