"""Exact lane-grade congruence tests on affine parity images."""

import argparse
from collections import Counter
from random import Random

from affine_residual_carry_search import (
    cap_four_audit,
    compile_flag,
    grade_parity,
    physical_at_profile,
    projection_guards,
)
from conditional_section_carry_cut import section_basis
from conductor_profile_dual_cut import cut_profile, grade_profiles
from congruence_dither_anchors import SplitBall, energy, native_rows
from flint import fmpq, fmpq_mat
from quadratic_carry_readout import affine_space, support


def bits(word):
    return sum((int(x) & 1) << i for i, x in enumerate(word))


def parity(mask):
    return mask.bit_count() & 1


def reduce_vector(mask, pivots):
    for row in pivots:
        if mask & (1 << (row.bit_length() - 1)):
            mask ^= row
    return mask


def binary_basis(rows):
    span = []
    for row in rows:
        residue = reduce_vector(row, span)
        if residue:
            span.append(residue)
            span.sort(reverse=True)
    return span


def quad(word, blocks):
    return sum((word & block).bit_count() >> 1 for block in blocks) & 1


def symplectic_pairs(frame, selected, blocks):
    """All frame rows have even bit weight in each lane."""

    def pair_mask(row):
        assert not any(parity(row & block) for block in blocks)
        return row & selected

    todo, pairs, radical = list(frame), [], []
    while todo:
        a = todo.pop()
        ap = pair_mask(a)
        j = next((j for j, b in enumerate(todo) if parity(ap & b)), None)
        if j is None:
            radical.append((ap, quad(a, blocks)))
            continue
        b = todo.pop(j)
        bp = pair_mask(b)
        pairs.append(((ap, quad(a, blocks)), (bp, quad(b, blocks))))
        todo = [
            v ^ (a if parity(v & bp) else 0) ^ (b if parity(v & ap) else 0)
            for v in todo
        ]
    return tuple(pairs), tuple(radical)


class ModFourGrade:
    def __init__(self, frame, grades, degree):
        self.pivots = tuple(binary_basis(frame))
        self.rank = len(self.pivots)
        self.terms = []
        self.memo = {}
        masks = [((1 << degree) - 1) << (j * degree) for j in range(len(grades))]
        target = bits(e // 2 for e in grades)
        self.divisor = 1 << len(grades)
        self.base = 1 << self.rank
        self.errors = 0
        for selector in range(1, self.divisor):
            blocks = tuple(masks[j] for j in support(selector))
            pairs, radical = symplectic_pairs(self.pivots, sum(blocks), blocks)
            magnitude = 1 << (self.rank - len(pairs))
            self.errors += magnitude
            self.terms.append(
                (blocks, parity(selector & target), pairs, radical, magnitude)
            )
        self.min_polar_rank = min(2 * len(pairs) for _, _, pairs, _, _ in self.terms)

    def count(self, origin):
        origin = reduce_vector(origin, self.pivots)
        if origin in self.memo:
            return self.memo[origin]
        total = self.base
        for blocks, constant, pairs, radical, magnitude in self.terms:
            if any(parity(mask & origin) ^ value for mask, value in radical):
                continue
            sign = constant ^ quad(origin, blocks)
            for (left, a), (right, b) in pairs:
                sign ^= (parity(left & origin) ^ a) * (parity(right & origin) ^ b)
            total += -magnitude if sign else magnitude
        assert total >= 0 and total % self.divisor == 0
        self.memo[origin] = total // self.divisor
        return self.memo[origin]

    def __contains__(self, origin):
        return self.count(bits(origin)) != 0


def joint_guards(lifts, grades, degree, stats):
    frame = []
    guards = [[] for _ in range(len(lifts) + 1)]
    sites = tuple(range(len(grades) * degree))
    for i in reversed(range(len(lifts) + 1)):
        if i < len(lifts):
            reduced = reduce_vector(bits(lifts[i]), frame)
            if not reduced:
                # M_i and M_(i+1) have the same parity image. Move the single
                # check to the earlier depth, where the affine coset is unchanged.
                guards[i], guards[i + 1] = guards[i + 1], []
                continue
            frame = binary_basis([*frame, reduced])
        stats["compiled_parity_spaces"] += 1
        gate = ModFourGrade(frame, grades, degree)
        stats["compiled_gauss_terms"] += len(gate.terms)
        if gate.errors < gate.base:
            stats["universal_nonempty_spaces"] += 1
            continue
        guards[i].append((sites, (), gate, None, None))
    return guards


def pin(ancestor, frame, normal, target):
    split = next((j for j, row in enumerate(frame) if parity(row & normal)), None)
    if split is None:
        return None
    row = frame[split]
    if parity(ancestor & normal) != target:
        ancestor ^= row
    return ancestor, [
        other ^ (row if parity(other & normal) else 0)
        for j, other in enumerate(frame)
        if j != split
    ]


def first_good(origin, frame, count):
    frame = list(frame)
    while frame:
        next_bit = frame.pop()
        if not count(origin, frame):
            origin ^= next_bit
    return origin


def learn_hull(origin, gate, grades, degree, count_at_root, stats):
    """Return additional binary linear equations valid on the whole gate."""
    assert 0 < count_at_root
    size = len(grades) * degree
    frame = gate.pivots
    if not frame or 2 * count_at_root > gate.base or 2 * gate.errors < gate.base:
        return []

    def count(ancestor, directions):
        stats["hull_counts"] += 1
        return ModFourGrade(directions, grades, degree).count(ancestor)

    first = first_good(origin, frame, count)
    differences = []
    while len(differences) < len(frame):
        perpendicular = affine_space(size, [(d, 0) for d in differences])
        assert perpendicular is not None
        normals = perpendicular[1]
        zeros = []
        for normal in normals:
            branch = pin(origin, frame, normal, parity(first & normal) ^ 1)
            if branch is None:
                continue
            if count(*branch):
                second = first_good(*branch, count)
                new_row = reduce_vector(second ^ first, differences)
                assert new_row
                differences = sorted([*differences, new_row], reverse=True)
                break
            zeros.append((normal, parity(first & normal)))
        else:
            assert len(zeros) >= len(frame) - len(differences)
            return zeros
    return []


def impose_equations(origin, basis, equations):
    rows = [tuple(map(int, row)) for row in basis.tolist()]
    old_rank = len(rows)
    for normal, target in equations:
        coefficients = [parity(bits(row) & normal) for row in rows]
        adjustment = target ^ parity(bits(origin) & normal)
        if not any(coefficients):
            assert adjustment == 0
            continue
        i = coefficients.index(1)
        pivot = rows[i]
        origin = tuple(x + adjustment * y for x, y in zip(origin, pivot))
        rows = [
            tuple(2 * x for x in row)
            if k == i
            else tuple(x - coefficients[k] * y for x, y in zip(row, pivot))
            for k, row in enumerate(rows)
        ]
    assert len(rows) == old_rank and rows
    return origin, fmpq_mat(rows)


def random_gauss_audit(trials=500):
    rng = Random(47)
    for _ in range(trials):
        lanes, degree = rng.randint(1, 3), rng.randint(1, 5)
        size = lanes * degree
        masks = [((1 << degree) - 1) << (j * degree) for j in range(lanes)]
        grades = [rng.randint(0, 2 * degree) for _ in range(lanes)]
        equations = [(mask, grade & 1) for mask, grade in zip(masks, grades)]
        affine = affine_space(size, equations)
        assert affine is not None
        origin, directions = affine
        frame = rng.sample(directions, rng.randint(0, min(9, len(directions))))
        for row in directions:
            if rng.randrange(2):
                origin ^= row
        model = ModFourGrade(frame, grades, degree)
        words = [origin]
        for row in frame:
            words.extend([w ^ row for w in words])
        hits = [
            w
            for w in words
            if all(
                (w & mask).bit_count() % 4 == grade % 4
                for mask, grade in zip(masks, grades)
            )
        ]
        assert model.count(origin) == len(hits)
        if model.errors < model.base:
            assert hits
        if hits and frame:
            equations = learn_hull(origin, model, grades, degree, len(hits), Counter())
            assert all(parity(w & mask) == rhs for w in hits for mask, rhs in equations)
            reduced = [
                w
                for w in words
                if all(parity(w & mask) == rhs for mask, rhs in equations)
            ]
            assert len(reduced) == 1 << len(binary_basis(w ^ hits[0] for w in hits))
    print(f"{trials} exact small affine Gauss counts verified")


def run_case(n, prime, root, lanes, degree, expected, hull=False, projection=0):
    weights = tuple(pow(root, i, prime) for i in range(n))
    cap = min(map(energy, native_rows(prime, weights))) - 1
    source, stats, residue = Counter(), Counter(), Counter()
    native = set()
    for profile in grade_profiles(lanes, cap):
        active = [j for j, e in enumerate(profile) if e]
        if not active:
            continue
        sites = [j + lanes * k for j in active for k in range(degree)]
        powers = [weights[i] for i in sites]
        local = [profile[j] for j in active]
        equations = cut_profile(powers, prime, local, degree, source, signed=n <= 16)
        if equations is None:
            continue
        basis = section_basis(equations, powers, prime)
        conditioned = grade_parity(basis, local, degree)
        if conditioned is None:
            stats["parity_empty"] += 1
            continue
        origin, basis = conditioned
        root_gate = ModFourGrade(map(bits, basis.tolist()), local, degree)
        count = root_gate.count(bits(origin))
        stats["root_classes_before"] += 1 << root_gate.rank
        stats["root_classes_after"] += count
        if not count:
            stats["mod_four_empty"] += 1
            continue
        if hull:
            equations = learn_hull(
                bits(origin), root_gate, local, degree, count, residue
            )
            if equations:
                origin, basis = impose_equations(origin, basis, equations)
                new_rank = len(binary_basis(map(bits, basis.tolist())))
                assert new_rank < root_gate.rank
                residue["strict_hulls"] += 1
                residue["hull_parity_codim"] += root_gate.rank - new_rank
        flag = compile_flag(basis, [fmpq(1, e) for e in local for _ in range(degree)])
        quadratic = joint_guards(flag[0], local, degree, residue)
        guards = quadratic
        if projection:
            quotients = projection_guards(
                flag[0], local, degree, stats, use_pairs=projection == 2
            )
            guards = [q + s for q, s in zip(quotients, quadratic)]
        for word, _ in physical_at_profile(
            flag, origin, local, degree, powers, prime, stats, guards
        ):
            physical = [0] * n
            for i, x in zip(sites, word):
                physical[i] = x
            for _ in range(degree):
                native.add(tuple(physical))
                physical = [-z for z in physical[-lanes:]] + physical[:-lanes]
        residue["queried_parity_cosets"] += sum(
            len(entry[0][2].memo) for entry in quadratic if entry
        )
    reference = (
        cap_four_audit(weights, prime)
        if n == 64
        else {
            word for word in SplitBall(prime, weights, cap).fiber(0, cap) if any(word)
        }
    )
    assert len(reference) == expected and native == reference
    print(
        f"n={n}, prime={prime}, grade cap={cap}, proved all {len(reference)} native words"
    )
    print("Affine walks", dict(stats))
    print("Gauss gate work", dict(residue))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree-64", action="store_true")
    parser.add_argument("--hull", action="store_true")
    parser.add_argument("--projection", type=int, choices=(0, 1, 2), default=0)
    args = parser.parse_args()
    random_gauss_audit()
    if args.degree_64:
        run_case(64, 67073, 1266, 8, 8, 128, hull=args.hull, projection=args.projection)
    else:
        run_case(16, 47809, 21588, 4, 4, 32, hull=args.hull, projection=args.projection)
