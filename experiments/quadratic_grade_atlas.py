"""Decompose the mod-four grade gate into an exact-affine atlas."""

import argparse
from collections import Counter
from fractions import Fraction
from random import Random

from affine_residual_carry_search import (
    cap_four_audit,
    compile_flag,
    grade_parity,
    integral_interval,
    nearest_order,
    physical_at_profile,
)
from conditional_section_carry_cut import section_basis
from conductor_profile_dual_cut import cut_profile, grade_profiles
from congruence_dither_anchors import SplitBall, energy, native_rows
from exact_svp import ldl
from flint import fmpq, fmpq_mat, fmpz_mat
from polar_subspace_search import complement, radical, restrict_form, value
from quadratic_carry_readout import (
    affine_space,
    carry_form,
    lift,
    polar_reduce,
    support,
)


def affine_atlas(dimension, forms):
    """Emit disjoint flats, each spanned by the true modular points it contains."""

    def visit(origin, frame, forms):
        live, linear = polar_reduce(forms)
        if linear:
            space = affine_space(len(frame), linear)
            if space is not None:
                offset, directions = space
                yield from descend(origin, frame, live, offset, directions)
            return
        if not live:
            yield origin, frame, True
            return
        minimum = len(frame) + 1
        for mask in range(1, 1 << len(live)):
            combination = set()
            for j in support(mask):
                combination ^= live[j]
            kernel = radical(combination, len(frame))
            rank = len(frame) - len(kernel)
            if rank < minimum:
                minimum, chosen = rank, kernel
        if minimum >= 2 * len(live) + 2:
            yield origin, frame, False
            return
        extra = complement(chosen, len(frame))
        for bits in range(1 << len(extra)):
            yield from descend(origin, frame, live, lift(0, extra, bits), chosen)

    def descend(origin, frame, forms, offset, directions):
        yield from visit(
            lift(origin, frame, offset),
            [lift(0, frame, row) for row in directions],
            [restrict_form(form, offset, directions) for form in forms],
        )

    return visit(0, [1 << j for j in range(dimension)], forms)


def canonical_flat(offset, directions):
    pivots = {}
    for candidate in directions:
        row = candidate
        for pivot in sorted(pivots, reverse=True):
            if row >> pivot & 1:
                row ^= pivots[pivot]
        if row:
            pivot = row.bit_length() - 1
            for old, direction in list(pivots.items()):
                if direction >> pivot & 1:
                    pivots[old] = direction ^ row
            pivots[pivot] = row
    for pivot, row in pivots.items():
        if offset >> pivot & 1:
            offset ^= row
    return offset, tuple(row for _, row in sorted(pivots.items()))


def coalesce_parallel(cells):
    """Union disjoint parallel binary flats without adding new points."""
    pending = {}
    for offset, frame, exact in cells:
        offset, directions = canonical_flat(offset, frame)
        while directions in pending:
            previous, was_exact = pending.pop(directions)
            assert previous != offset
            offset, directions = canonical_flat(
                offset, (*directions, previous ^ offset)
            )
            exact = exact and was_exact
        pending[directions] = offset, exact
    return [
        (offset, directions, exact) for directions, (offset, exact) in pending.items()
    ]


def mask(row):
    return sum((int(x) % 2) << j for j, x in enumerate(row))


def grade_forms(origin, basis, grades, degree):
    base = mask(origin)
    directions = [mask(row) for row in basis.tolist()]
    size = len(origin)
    return [
        carry_form(
            [int(j // degree == lane) for j in range(size)],
            grade,
            base,
            directions,
        )
        for lane, grade in enumerate(grades)
    ]


def integral_flat(origin, basis, offset, directions):
    dimension = basis.nrows()
    if not dimension:
        return origin, basis
    bit_rows = [[(row >> j) & 1 for j in range(dimension)] for row in directions]
    doubled_identity = [
        [2 * (j == i) for j in range(dimension)] for i in range(dimension)
    ]
    hnf = fmpz_mat(bit_rows + doubled_identity).hnf().tolist()[:dimension]
    new_basis = fmpq_mat(hnf) * basis
    shift = (
        fmpq_mat([[(offset >> j) & 1 for j in range(dimension)]]) * basis
    ).tolist()[0]
    return tuple(x + int(y) for x, y in zip(origin, shift)), new_basis


def projection_data(origin, basis, metrics):
    weighted = fmpq_mat(
        [[x * w for x, w in zip(row, metrics)] for row in basis.tolist()]
    )
    inverse = (weighted * basis.transpose()).inv()
    center = -inverse * weighted * fmpq_mat([[x] for x in origin])
    displacement = center.transpose() * basis
    lower = sum(
        (x + y) ** 2 * w for x, y, w in zip(origin, displacement.tolist()[0], metrics)
    )
    return inverse, center, lower


def projected_possible(cell, data, cap, stats, budget=250):
    offset, frame, _ = cell
    inverse, center, lower = data
    if lower > cap:
        return False
    dimension = inverse.nrows()
    rows = affine_space(dimension, [(row, 0) for row in frame])[1]
    if not rows:
        return True
    readings = fmpq_mat([[(row >> j) & 1 for j in range(dimension)] for row in rows])
    target_residues = [(row & offset).bit_count() % 2 for row in rows]
    target = tuple(
        (x[0] - b) / 2 for x, b in zip((readings * center).tolist(), target_residues)
    )
    metric = (4 * (readings * inverse * readings.transpose()).inv()).tolist()
    triangle, diagonal = ldl(
        [[Fraction(int(v.p), int(v.q)) for v in row] for row in metric]
    )
    triangle = [[fmpq(x.numerator, x.denominator) for x in row] for row in triangle]
    diagonal = [fmpq(x.numerator, x.denominator) for x in diagonal]
    readings_at = [0] * len(rows)
    nodes = 0

    def visit(i, slack):
        nonlocal nodes
        nodes += 1
        if nodes > budget:
            return None
        if i < 0:
            return True
        choice = target[i] - sum(
            triangle[j][i] * (readings_at[j] - target[j])
            for j in range(i + 1, len(rows))
        )
        low, high = integral_interval(choice, slack / diagonal[i])
        if low > high:
            return False
        for reading, _ in nearest_order(choice, low, high):
            readings_at[i] = reading
            found = visit(i - 1, slack - diagonal[i] * (reading - choice) ** 2)
            if found is not False:
                return found
        return False

    verdict = visit(len(rows) - 1, cap - lower)
    stats["cvp_nodes"] += nodes
    stats["cvp_unresolved"] += verdict is None
    return verdict


def validate_decomposition():
    rng = Random(527)
    cases = 0
    for dimension in range(1, 11):
        for _ in range(28):
            terms = [j for j in range(1 << dimension) if j.bit_count() <= 2]
            forms = [
                {term for term in terms if rng.randrange(5) == 0}
                for _ in range(rng.randint(0, 4))
            ]
            truth = {
                x for x in range(1 << dimension) if all(not value(f, x) for f in forms)
            }
            covered = set()
            pure = list(affine_atlas(dimension, forms))
            merged = coalesce_parallel(pure)
            assert sum(1 << len(frame) for _, frame, _ in pure) == sum(
                1 << len(frame) for _, frame, _ in merged
            )
            for offset, directions, exact in merged:
                cell = {
                    lift(offset, directions, y) for y in range(1 << len(directions))
                }
                assert not covered & cell
                assert truth & cell
                if exact:
                    assert cell <= truth
                first = next(iter(cell & truth))
                by_high_bit = {}
                for point in cell & truth:
                    row = first ^ point
                    while row:
                        h = row.bit_length()
                        if h not in by_high_bit:
                            by_high_bit[h] = row
                            break
                        row ^= by_high_bit[h]
                assert len(by_high_bit) == len(directions)
                covered.update(cell)
            assert truth <= covered
            cases += 1
    print("Validated affine atlas decomposition on", cases, "small systems", flush=True)


def keep_rotations(output, word, sites, n, degree, lanes):
    physical = [0] * n
    for j, x in zip(sites, word):
        physical[j] = x
    for _ in range(degree):
        output.add(tuple(physical))
        physical = [-z for z in physical[-lanes:]] + physical[:-lanes]


def replay(n, prime, root, lanes):
    weights = tuple(pow(root, j, prime) for j in range(n))
    cap = min(map(energy, native_rows(prime, weights))) - 1
    degree = n // lanes
    source, summary, baseline, separate, grouped = (Counter() for _ in range(5))
    outputs = [set(), set(), set()]
    for profile in grade_profiles(lanes, cap):
        active = [j for j, grade in enumerate(profile) if grade]
        if not active:
            continue
        grades = [profile[j] for j in active]
        sites = [j + k * lanes for j in active for k in range(degree)]
        powers = [weights[j] for j in sites]
        section = cut_profile(powers, prime, grades, degree, source, signed=True)
        if section is None:
            continue
        parity = grade_parity(section_basis(section, powers, prime), grades, degree)
        if parity is None:
            summary["parity_empty"] += 1
            continue
        origin, basis = parity
        dimension = basis.nrows()
        cells = list(
            affine_atlas(dimension, grade_forms(origin, basis, grades, degree))
        )
        coalesced = coalesce_parallel(cells)
        baseline_region = 1 << dimension
        atlas_region = sum(1 << len(directions) for _, directions, _ in cells)
        assert atlas_region <= baseline_region
        assert atlas_region == sum(1 << len(frame) for _, frame, _ in coalesced)
        summary["sections"] += 1
        summary["empty"] += not cells
        summary["smaller"] += atlas_region < baseline_region
        summary["exact"] += sum(exact for _, _, exact in cells)
        summary["stalled"] += sum(not exact for _, _, exact in cells)
        summary["baseline_volume"] += baseline_region
        summary["atlas_volume"] += atlas_region
        summary["coalesced"] += len(coalesced)
        metrics = [fmpq(1, grade) for grade in grades for _ in range(degree)]
        identity = (0, [1 << j for j in range(dimension)], True)
        geometry = projection_data(origin, basis, metrics) if dimension else None
        for i, (catalogue, stats) in enumerate(
            (([identity], baseline), (cells, separate), (coalesced, grouped))
        ):
            flag_cache = {}
            for cell in catalogue:
                if (
                    i == 2
                    and geometry is not None
                    and projected_possible(cell, geometry, len(grades), stats) is False
                ):
                    stats["cvp_rejected"] += 1
                    continue
                offset, directions, _ = cell
                translation, row_basis = integral_flat(
                    origin, basis, offset, directions
                )
                key = tuple(tuple(row) for row in row_basis.tolist())
                stats["origins"] += 1
                if key in flag_cache:
                    flag = flag_cache[key]
                else:
                    stats["flags"] += 1
                    flag = compile_flag(row_basis, metrics)
                    flag_cache[key] = flag
                for word, _ in physical_at_profile(
                    flag, translation, grades, degree, powers, prime, stats
                ):
                    keep_rotations(outputs[i], word, sites, n, degree, lanes)

    if n == 64:
        assert cap == 4
        truth = cap_four_audit(weights, prime)
    else:
        truth = {
            word for word in SplitBall(prime, weights, cap).fiber(0, cap) if any(word)
        }
    assert all(output == truth for output in outputs)
    print("Native", n, prime, root, "cap", cap, "truth", Counter(map(energy, truth)))
    print("Atlas", dict(summary))
    print("Baseline", dict(baseline))
    print("Atlas cells with direction reuse", dict(separate))
    print("Coalesced atlas", dict(grouped), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    validate_decomposition()
    replay(16, 47809, 21588, 4)
