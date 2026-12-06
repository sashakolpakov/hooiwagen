"""Price affine residuals using a reusable flag of short integral dual rows."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import isqrt

from affine_prechild_progressions import compile_prechild, prechild_values
from conditional_modular_score_cut import gated_shrink
from conditional_section_carry_cut import section_basis, shrink
from conductor_profile_dual_cut import cut_profile, grade_profiles
from congruence_dither_anchors import SplitBall, ball, dot, energy, native_rows
from flint import arb, fmpq, fmpq_mat, fmpz_mat


def integral_interval(center, radius_square):
    """All integers k with (k - center)^2 <= radius_square."""
    numerator, denominator = int(center.p), int(center.q)
    radius = isqrt(int(radius_square.p) * denominator**2 // int(radius_square.q))
    return -((radius - numerator) // denominator), (numerator + radius) // denominator


def nearest_order(center, low, high):
    nearest = min(high, max(low, int((center + fmpq(1, 2)).floor())))
    yield nearest, 0
    for offset in range(1, max(nearest - low, high - nearest) + 1):
        if nearest - offset >= low:
            yield nearest - offset, offset
        if nearest + offset <= high:
            yield nearest + offset, offset


def compile_flag(basis, metrics):
    lifts, readings, lengths = [], [], []
    while (rank := basis.nrows()) > 0:
        weighted = fmpq_mat(
            [[x * w for x, w in zip(row, metrics)] for row in basis.tolist()]
        )
        inverse = (weighted * basis.transpose()).inv()
        integral, denominator = inverse.numer_denom()
        reduced, change = integral.lll(
            rep="gram", gram="exact", delta=0.99, transform=True
        )
        reading = tuple((change * inverse * weighted).tolist()[0])
        changed_basis = (fmpq_mat(change).inv().transpose() * basis).tolist()
        lift = tuple(map(int, changed_basis[0]))
        assert all(v == int(v) for row in changed_basis for v in row)
        lifts.append(lift)
        readings.append(reading)
        lengths.append(fmpq(reduced[0, 0], denominator))
        if rank == 1:
            break
        integer, denominator = fmpq_mat(changed_basis[1:]).numer_denom()
        assert denominator == 1
        basis = fmpq_mat(integer.hnf())
    rank = len(readings)
    link = tuple(tuple(dot(row, lift) for lift in lifts) for row in readings)
    assert all(link[i][i] == 1 and not any(link[i][i + 1 :]) for i in range(rank))
    return lifts, readings, lengths, link


def real_minimum(flag, origin, metrics):
    _, readings, lengths, _ = flag
    offsets = [dot(row, origin) for row in readings]
    return sum(x * x * w for x, w in zip(origin, metrics)) - sum(
        (o * o / length for o, length in zip(offsets, lengths)), fmpq(0)
    )


def theta_ceiling(lengths, slack):
    if slack < 0:
        return 0
    if not lengths:
        return 1
    upper = []
    for power in range(-4, 5):
        s = fmpq(2) ** power
        count = arb(len(lengths) + 1) * arb(s * slack).exp()
        for length in lengths:
            t = arb(s / length)
            integral = 1 + (arb.pi() / t).sqrt()
            decay = (-t).exp()
            geometric = 1 + 2 * decay / (1 - decay)
            bound = min(integral.upper(), geometric.upper())
            count *= bound
        upper.append(int(count.upper().ceil().unique_fmpz()))
    return min(upper)


@cache
def small_grade_words(size, grade, limit):
    counts = [[1] + [0] * grade]
    for _ in range(size):
        last = counts[-1]
        counts.append(
            [
                min(
                    limit + 1,
                    sum(last[e - s * s] for s in range(-isqrt(e), isqrt(e) + 1)),
                )
                for e in range(grade + 1)
            ]
        )
    if counts[-1][grade] > limit:
        return None

    def finish(left, e):
        if not left:
            yield ()
            return
        for s in range(-isqrt(e), isqrt(e) + 1):
            if counts[left - 1][e - s * s]:
                yield from ((s, *tail) for tail in finish(left - 1, e - s * s))

    return tuple(finish(size, grade))


def quotient_remainder(word, pivots):
    remainder = list(word)
    for j, row in pivots:
        k = remainder[j] // row[j]
        if k:
            for i in range(j, len(row)):
                remainder[i] -= k * row[i]
    return tuple(remainder)


def projection_guards(
    lifts, grades, degree, stats, use_pairs=False, limit=4096, singles=True
):
    rank = len(lifts)
    guards = [[] for _ in range(rank + 1)]
    sections = [small_grade_words(degree, e, limit) for e in grades]
    active = [i for i, words in enumerate(sections) if words is not None]
    groups = [(i,) for i in active] if singles else []
    if use_pairs:
        groups.extend(
            (i, j)
            for i, j in combinations(active, 2)
            if len(sections[i]) * len(sections[j]) <= limit
        )
    for group in groups:
        sites = tuple(j * degree + k for j in group for k in range(degree))
        projected = tuple(tuple(row[j] for j in sites) for row in lifts)
        lattices = [()] * (rank + 1)
        for i in reversed(range(rank)):
            lattice = fmpz_mat([projected[i], *lattices[i + 1]]).hnf().tolist()
            lattices[i] = tuple(tuple(map(int, row)) for row in lattice if any(row))
            stats["projection_hnfs"] += 1
        for i, basis in enumerate(lattices):
            if i and basis == lattices[i - 1]:
                continue
            pivots = tuple(
                (next(k for k, x in enumerate(row) if x), row) for row in basis
            )
            if len(pivots) == len(sites) and all(row[j] == 1 for j, row in pivots):
                continue
            first, *other = group
            if not other:
                images = {quotient_remainder(word, pivots) for word in sections[first]}
                stats["projection_entries"] += len(images)
                guards[i].append((sites, pivots, images, None, None))
                continue
            zeros = (0,) * degree
            left = {
                quotient_remainder(word + zeros, pivots) for word in sections[first]
            }
            right = {
                quotient_remainder(zeros + word, pivots) for word in sections[other[0]]
            }
            if len(left) > len(right):
                left, right = right, left
            stats["projection_entries"] += len(left) + len(right)
            guards[i].append((sites, pivots, left, right, {}))
    return guards


def projected_membership(target, pivots, left, right, memo, stats):
    if right is None:
        return target in left
    if target not in memo:
        good = False
        for partial in left:
            stats["pair_lookup_steps"] += 1
            if (
                quotient_remainder(
                    tuple(x - y for x, y in zip(target, partial)), pivots
                )
                in right
            ):
                good = True
                break
        memo[target] = good
        stats["pair_memo_entries"] += 1
    return memo[target]


def affine_walk(
    flag,
    origin,
    metrics,
    cap,
    stats,
    edit_limit=None,
    guards=None,
    prechild=None,
    forward=None,
):
    lifts, readings, lengths, link = flag
    rank = len(lifts)
    offsets = [dot(row, origin) for row in readings]
    initial = real_minimum(flag, origin, metrics)
    assert initial >= 0
    coordinates = []
    shifted = []

    def point(sites):
        return tuple(
            origin[j] + sum(k * row[j] for k, row in zip(coordinates, lifts))
            for j in sites
        )

    def visit(depth, lower, edits):
        stats["nodes"] += 1
        if guards:
            for sites, pivots, left, right, memo in guards[depth]:
                physical = point(sites)
                stats["projection_queries"] += 1
                target = quotient_remainder(physical, pivots)
                if not projected_membership(target, pivots, left, right, memo, stats):
                    stats["projection_rejections"] += 1
                    return
        if depth == rank:
            word = (
                tuple(
                    sum(k * x for k, x in zip(coordinates, column)) + a
                    for a, column in zip(origin, zip(*lifts))
                )
                if rank
                else origin
            )
            assert sum(x * x * w for x, w in zip(word, metrics)) == lower
            yield word, edits
            return
        offset = offsets[depth] + dot(link[depth], coordinates)
        length = lengths[depth]
        low, high = integral_interval(-offset, (cap - lower) * length)
        if low > high:
            stats["empty_intervals"] += 1
            return
        gates = prechild[depth] if prechild is not None else ()
        gate = forward[depth] if forward is not None else None
        if gates or gate is not None:
            closest = min(high, max(low, int((-offset + fmpq(1, 2)).floor())))
            if edit_limit is not None:
                left, right = (
                    closest - (edit_limit - edits),
                    closest + (edit_limit - edits),
                )
                if low < left or high > right:
                    stats["truncated"] += 1
                low, high = max(low, left), min(high, right)
            values = (
                gate.values(
                    point,
                    shifted,
                    offset,
                    cap - lower,
                    low,
                    high,
                    closest,
                    gates,
                    stats,
                )
                if gate is not None
                else prechild_values(gates, point, low, high, closest, stats)
            )
            choices = ((k, abs(k - closest)) for k in values)
        else:
            choices = nearest_order(-offset, low, high)
        for reading, edit in choices:
            if edit_limit is not None and edits + edit > edit_limit:
                stats["truncated"] += 1
                break
            increment = (reading + offset) ** 2 / length
            coordinates.append(reading)
            if forward is not None:
                shifted.append(reading + offset)
            yield from visit(depth + 1, lower + increment, edits + edit)
            if forward is not None:
                shifted.pop()
            coordinates.pop()

    if initial <= cap:
        yield from visit(0, initial, 0)


def allowed_edits(lengths, cap):
    """One sound integral bound from the cost of every non-nearest choice."""
    return int((4 * cap * max(lengths, default=fmpq(0))).floor())


def grade_parity(basis, grades, degree):
    """Intersect the affine section with the necessary lane-sum parities."""
    rows = [tuple(map(int, row)) for row in basis.tolist()]
    origin = (0,) * (len(grades) * degree)
    for j, e in enumerate(grades):
        lane = slice(j * degree, (j + 1) * degree)
        residues = [sum(row[lane]) % 2 for row in rows]
        remaining = (e - sum(origin[lane])) % 2
        if not any(residues):
            if remaining:
                return None
            continue
        i = residues.index(1)
        pivot = rows[i]
        origin = tuple(x + remaining * y for x, y in zip(origin, pivot))
        rows = [
            tuple(2 * x for x in row)
            if k == i
            else tuple(x - residues[k] * y for x, y in zip(row, pivot))
            for k, row in enumerate(rows)
        ]
    matrix = fmpq_mat(rows) if rows else fmpq_mat(0, len(origin))
    return origin, matrix


def physical_at_profile(
    flag,
    origin,
    local_grades,
    degree,
    powers,
    prime,
    stats,
    guards=None,
    prechild=None,
    forward=None,
):
    metrics = [fmpq(1, e) for e in local_grades for _ in range(degree)]
    cap = len(local_grades)
    max_edits = allowed_edits(flag[2], cap)
    branch_options = {"prechild": prechild} if prechild is not None else {}
    if forward is not None:
        branch_options["forward"] = forward
    for word, edits in affine_walk(
        flag, origin, metrics, cap, stats, guards=guards, **branch_options
    ):
        assert edits <= max_edits and dot(word, powers) % prime == 0
        stats["leaves"] += 1
        if any(
            energy(word[j * degree : (j + 1) * degree]) != e
            for j, e in enumerate(local_grades)
        ):
            continue
        yield word, edits


def cap_four_audit(weights, prime):
    # Through four, each native nonzero word is a sum of two disjoint
    # signed-unit words of grade at most two. The remaining ±2 monomials
    # have nonzero native evaluation.
    split = defaultdict(list)
    for _, word in ball(len(weights), 2):
        split[dot(word, weights) % prime].append(word)
    return {
        tuple(x + y for x, y in zip(a, b))
        for r, left in split.items()
        for a in left
        for b in split.get(-r % prime, ())
        if (any(a) or any(b)) and all(not (x and y) for x, y in zip(a, b))
    }


def run(
    n=16,
    prime=47809,
    root=21588,
    lanes=4,
    parity=False,
    gated=False,
    theta_audit=False,
    signed=True,
    projection=0,
    prechild=False,
    forward_factory=None,
):
    weights = tuple(pow(root, i, prime) for i in range(n))
    degree = n // lanes
    cap = min(map(energy, native_rows(prime, weights))) - 1
    source_stats, walk_stats, gate_stats = Counter(), Counter(), Counter()
    verified = set()
    winners = []
    max_winning_edits = 0
    for profile in grade_profiles(lanes, cap):
        active = [j for j, e in enumerate(profile) if e]
        if not active:
            continue
        sites = [j + lanes * k for j in active for k in range(degree)]
        powers = [weights[i] for i in sites]
        local = [profile[j] for j in active]
        equations = cut_profile(
            powers, prime, local, degree, source_stats, signed=signed
        )
        if equations is None:
            continue
        if gated:
            equations = shrink(
                equations, local, degree, powers, prime, source_stats, optimise=True
            )
            if equations is None:
                continue
            equations = gated_shrink(
                equations, local, degree, powers, prime, gate_stats
            )
            if equations is None:
                continue
        basis = section_basis(equations, powers, prime)
        origin = (0,) * len(powers)
        if parity:
            section = grade_parity(basis, local, degree)
            if section is None:
                walk_stats["parity_empty"] += 1
                continue
            origin, basis = section
            if any(origin):
                walk_stats["translated_flags"] += 1
        metrics = [fmpq(1, e) for e in local for _ in range(degree)]
        flag = compile_flag(basis, metrics)
        guards = None
        if projection and not prechild:
            guards = projection_guards(
                flag[0], local, degree, walk_stats, use_pairs=projection == 2
            )
        elif projection == 2:
            guards = projection_guards(
                flag[0], local, degree, walk_stats, use_pairs=True, singles=False
            )
        next_values = (
            compile_prechild(
                flag[0],
                [small_grade_words(degree, e, 4096) for e in local],
                degree,
                walk_stats,
            )
            if prechild
            else None
        )
        walk_stats["compiled_flags"] += 1
        before = walk_stats["nodes"]
        forward_options = (
            {
                "forward": forward_factory(
                    flag, origin, metrics, local, degree, walk_stats
                )
            }
            if forward_factory is not None
            else {}
        )
        words = list(
            physical_at_profile(
                flag,
                origin,
                local,
                degree,
                powers,
                prime,
                walk_stats,
                guards,
                next_values,
                **forward_options,
            )
        )
        if theta_audit:
            ceiling = theta_ceiling(
                flag[2], len(local) - real_minimum(flag, origin, metrics)
            )
            assert walk_stats["nodes"] - before <= ceiling
            walk_stats["theta_nodes_upper"] += ceiling
        if words:
            word_max = max(e for _, e in words)
            max_winning_edits = max(max_winning_edits, word_max)
            winners.append(
                (
                    profile,
                    basis.nrows(),
                    len(words),
                    word_max,
                    allowed_edits(flag[2], len(local)),
                )
            )
        for word, _ in words:
            physical = [0] * n
            for i, x in zip(sites, word):
                physical[i] = x
            for _ in range(degree):
                verified.add(tuple(physical))
                physical = [-z for z in physical[-lanes:]] + physical[:-lanes]
    if n == 64:
        assert cap == 4
        reference = cap_four_audit(weights, prime)
        expected_grade, expected_size = 4, 128
    else:
        reference = {
            word for word in SplitBall(prime, weights, cap).fiber(0, cap) if any(word)
        }
        expected_grade, expected_size = 8, 32
    assert (
        verified == reference
        and len(reference) == expected_size
        and min(map(energy, reference)) == expected_grade
    )
    print("Source:", dict(source_stats), flush=True)
    if gated:
        print("Fixed mod-53 gates:", dict(gate_stats), flush=True)
    print("Affine walks:", dict(walk_stats), flush=True)
    print(
        "Winning profiles/ranks/representatives/observed and certified edits:",
        winners,
        flush=True,
    )
    print(
        f"Verified all {len(reference)} minimum words. Max observed winning edits {max_winning_edits}.",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parity", action="store_true")
    parser.add_argument("--gated", action="store_true")
    parser.add_argument("--theta-audit", action="store_true")
    parser.add_argument("--degree-64", action="store_true")
    parser.add_argument("--projection", type=int, choices=(0, 1, 2), default=0)
    parser.add_argument("--prechild", action="store_true")
    args = parser.parse_args()
    if args.degree_64:
        run(
            64,
            67073,
            1266,
            8,
            parity=args.parity,
            gated=args.gated,
            theta_audit=args.theta_audit,
            signed=False,
            projection=args.projection,
            prechild=args.prechild,
        )
    else:
        run(
            parity=args.parity,
            gated=args.gated,
            theta_audit=args.theta_audit,
            projection=args.projection,
            prechild=args.prechild,
        )
