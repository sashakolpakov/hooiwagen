"""Acquire attained stride spans without a numerical multiplier loop."""

from collections import Counter
from itertools import product
from math import lcm, prod
from random import Random

import z3
from congruence_dither_anchors import SplitBall, dot, energy
from flint import fmpz, fmpz_mat
from isometric_intersection_fold import native_basis
from midpoint_rounding_concentration import signed_rotations
from permutation_phase_sweep import centered, sweep
from permutation_wrap_gap import (
    allowed_rounding,
    groups_of,
    guide_profiles,
    multiplicity,
    permutations,
)
from sympy import Matrix


def integral_annihilator(rows, dimension):
    equations = (
        Matrix(rows).nullspace() if rows else Matrix.zeros(0, dimension).nullspace()
    )
    answer = []
    for v in equations:
        den = lcm(*(int(x.q) for x in v))
        answer.append(tuple(int(x * den) for x in v))
    return answer


def working_lattice(labels, p, active_rows):
    n = len(labels)
    invert = pow(labels[0], -1, p)
    lattice = [tuple(w * invert % p for w in labels)]
    lattice += [tuple(p if i == j else 0 for j in range(n)) for i in range(1, n)]
    constraints = integral_annihilator(active_rows, n)
    if constraints:
        images = fmpz_mat([[dot(a, x) for a in constraints] for x in lattice])
        reduced, change = images.hnf(transform=True)
        lifted = change * fmpz_mat(lattice)
        lattice = [
            tuple(map(int, x))
            for image, x in zip(reduced.tolist(), lifted.tolist())
            if not any(image)
        ]
    assert len(lattice) == len(active_rows)
    return [tuple(map(int, r)) for r in fmpz_mat(lattice).lll(gram="exact").tolist()]


def attained_span(labels, p, height):
    """All rows returned are physically realized centered multiplier lifts."""
    current = []
    work = Counter()
    for i in range(1, len(labels) + 1):
        ambient = [(*a, 0) for a in current] + [(0,) * (i - 1) + (1,)]
        lattice = working_lattice(labels[:i], p, ambient)
        work["max dimension"] = max(work["max dimension"], len(lattice))
        parameters = [z3.Int(f"u{j}") for j in range(len(lattice))]
        values = [sum(a * z for a, z in zip(col, parameters)) for col in zip(*lattice)]
        solver = z3.SolverFor("QF_LIA")
        solver.add(*[z3.And(x >= -height, x <= height) for x in values])
        matrix = Matrix(lattice)
        _, pivots = matrix.rref()
        inverse = matrix[:, list(pivots)].inv()
        for j, parameter in enumerate(parameters):
            bound = int(height * sum(abs(x) for x in inverse[:, j]))
            solver.add(parameter >= -bound, parameter <= bound)
        current = []
        while len(current) < len(lattice):
            tests = integral_annihilator(current, i)
            solver.push()
            solver.add(
                z3.Or(
                    *[sum(a * x for a, x in zip(form, values)) != 0 for form in tests]
                )
            )
            result = solver.check()
            work["IP calls"] += 1
            if result == z3.unsat:
                solver.pop()
                break
            assert result == z3.sat
            model = solver.model()
            point = tuple(model.eval(x).as_long() for x in values)
            solver.pop()
            stride = point[0] * pow(labels[0], -1, p) % p
            assert stride and point == tuple(
                centered(stride * label, p) for label in labels[:i]
            )
            current.append(point)
        work["prefix ranks"] = (*work.get("prefix ranks", ()), len(current))
        if not current:
            break
    return current, work


def row_budget(labels, groups, profile, key, p, stride):
    lifted = [0] * len(labels)
    for sites, values in zip(groups, profile):
        key -= labels[sites[0]] * sum(values)
        for i in sites:
            lifted[i] = centered(stride * (labels[i] - labels[sites[0]]), p)
    lower = upper = 0
    for sites, values in zip(groups, profile):
        ordered = sorted(lifted[i] for i in sites)
        lower += dot(ordered, values[::-1])
        upper += dot(ordered, values)
    wraps = tuple(range(lower + (stride * key - lower) % p, upper + 1, p))
    return lifted, wraps


def words_from_single_row(lifted, groups, profile, targets):
    """Group score transfer with all true physical assignments at the named scores."""
    tables = []
    for sites, values in zip(groups, profile):
        bins = {}
        for word in permutations(values):
            score = sum(lifted[i] * v for i, v in zip(sites, word))
            bins.setdefault(score, []).append(word)
        tables.append(bins)
    candidates = set()
    for before_last in product(*(tuple(t.items()) for t in tables[:-1])):
        earlier = sum(score for score, _ in before_last)
        for b in targets:
            for z in product(
                *(bucket for _, bucket in before_last), tables[-1].get(b - earlier, ())
            ):
                word = [0] * len(lifted)
                for sites, vals in zip(groups, z):
                    for i, v in zip(sites, vals):
                        word[i] = v
                candidates.add(tuple(word))
    return candidates, sum(map(len, tables))


def replay_dense_profile():
    n, p, root = 16, 47809, 3069
    powers = tuple(pow(root, i, p) for i in range(n))
    rows = fmpz_mat(native_basis(n, p, root)).lll(delta=0.75, eta=0.51, gram="exact")
    rows = [tuple(map(int, a)) for a in rows.tolist()]
    upper = min(map(energy, rows))
    guides = sorted({min(signed_rotations(a)) for a in rows if energy(a) <= upper + 1})
    guide = guides[5]
    group_data = groups_of(guide)
    groups = tuple(tuple(sites) for _, sites in group_data)
    profile = guide_profiles(guide, group_data, upper // 2, upper - 1)[77]
    signs = tuple(1 if x >= 0 else -1 for x in guide)
    labels = tuple(x * e % p for x, e in zip(powers, signs))
    differences = tuple(
        (labels[i] - labels[sites[0]]) % p
        for sites, values in zip(groups, profile)
        if values[0] != values[-1]
        for i in sites[1:]
    )
    assert len(differences) == 13 and prod(multiplicity(v) for v in profile) == 15120
    low_height = p // 16
    empty, failed = attained_span(differences, p, low_height)
    assert not empty
    length = 1 + (2 * p + low_height) // (low_height + 1) + 1
    assert (2 * p) // (length - 1) <= low_height
    print(
        f"Dense p={p}: no zero-crossing stride of length {length} or more; {dict(failed)}"
    )

    # The larger box is set from the prime alone. The diagnostic profile is written.
    height = p // 4
    rows, work = attained_span(differences, p, height)
    assert rows
    inverse = pow(differences[0], -1, p)
    strides = sorted({abs(centered(a[0] * inverse, p)) for a in rows})
    readings = [row_budget(labels, groups, profile, 0, p, d) for d in strides]
    weights, targets = min(readings, key=lambda reading: len(reading[1]))
    assert len(targets) == 2
    normalized, keys = words_from_single_row(weights, groups, profile, targets)
    found = {tuple(x * e for x, e in zip(z, signs)) for z in normalized}
    assert all(dot(f, powers) % p == 0 and energy(f) == upper - 1 for f in found)
    assert all(allowed_rounding(guide, f, upper // 2) is not None for f in found)
    full = set(SplitBall(p, powers, upper - 1).fiber(0, upper - 1)) - {(0,) * n}
    expected = {
        f
        for f in full
        if tuple(tuple(sorted(f[i] * signs[i] for i in sites)) for sites in groups)
        == profile
    }
    assert len(full) == 32 and {energy(f) for f in full} == {8}
    assert len(found) == 2 and found == expected
    print(
        f"Dense attained rank {len(rows)} at height {height}; {dict(work)}; "
        f"exact lifts {targets}, {keys} per-group score states, two native outcomes"
    )


def replay_large_height():
    n, a = 16, 44
    p = a**n + 1
    assert fmpz(p).is_prime()
    labels = tuple(pow(a, i, p) for i in range(n))
    differences = (a - 1, a * a - 1)
    rows, work = attained_span(differences, p, a**4)
    assert len(rows) == 1
    r0, r1 = rows[0]
    assert r1 == (a + 1) * r0
    stride = r0 * pow(a - 1, -1, p) % p
    assert stride
    groups = (tuple(range(3)), tuple(range(3, n)))
    profile = ((-1, 0, a), (0,) * (n - 3))
    weights, targets = row_budget(labels, groups, profile, 0, p, stride)
    assert len(targets) == 1
    words, keys = words_from_single_row(weights, groups, profile, targets)
    assert words == {(a, -1) + (0,) * (n - 2), (0, a, -1) + (0,) * (n - 3)}
    assert all(energy(f) == a * a + 1 and dot(f, labels) % p == 0 for f in words)
    print(
        f"Constructed large-height p={p}: {dict(work)}, stride {centered(stride, p)}, "
        f"score {targets}, {keys} keys"
    )
    (primitive,) = working_lattice(differences, p, rows)
    pivot = primitive[0] * pow(differences[0], -1, p) % p
    limit = 2 * p // max(map(abs, primitive))
    runs = Counter()
    answers = {}
    cache = {}
    for sign in (1, -1):
        step = sign * pivot % p
        answers.update(
            sweep(
                p,
                labels,
                (1,) * n,
                groups,
                profile,
                0,
                step,
                step,
                limit,
                1,
                cache,
                runs,
            )
        )
    assert answers.keys() == words
    print(f"Whole learned span: {2 * limit} nonzero signed parameters, {dict(runs)}")


def replay_small_differential():
    rng = Random(5873)
    for _ in range(30):
        p = rng.choice((17, 29, 41, 59))
        labels = [rng.randrange(1, p) for _ in range(rng.randrange(1, 8))]
        height = rng.randrange(p // 2 + 1)
        rows, _ = attained_span(labels, p, height)
        brute = [tuple(centered(d * w, p) for w in labels) for d in range(1, p)]
        brute = [v for v in brute if max(map(abs, v)) <= height]
        assert all(v in brute for v in rows)
        assert Matrix(rows).rank() == Matrix(brute).rank()
    print("30 exhaustive small-box rank comparisons passed")


if __name__ == "__main__":
    replay_small_differential()
    replay_large_height()
    replay_dense_profile()
