"""Price permutation gap arms on full arithmetic progressions of multipliers."""

from collections import Counter
from itertools import combinations, pairwise, product
from math import prod
from random import Random

from congruence_dither_anchors import SplitBall, dot, energy
from flint import fmpz, fmpz_mat
from isometric_intersection_fold import native_basis
from midpoint_rounding_concentration import signed_rotations
from native_ap_edge_separator import floor_sum
from permutation_wrap_gap import (
    allowed_rounding,
    groups_of,
    guide_profiles,
    multiplicity,
)


def centered(value, modulus):
    return (value + modulus // 2) % modulus - modulus // 2


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def subtract(a, b):
    return a[0] - b[0], a[1] - b[1]


def evaluate(line, j):
    return line[0] + line[1] * j


def scale(line, c):
    return c * line[0], c * line[1]


def at_least(lo, hi, line, lower):
    a, b = line
    if b > 0:
        lo = max(lo, -((a - lower) // b))
    elif b < 0:
        hi = min(hi, (a - lower) // -b)
    elif a < lower:
        return lo, lo - 1
    return lo, hi


def wrap_starts(line, size, p):
    a, b = line
    first = a // p
    last = evaluate(line, size - 1) // p
    if b > 0:
        for k in range(first + 1, last + 1):
            yield -((a - k * p) // b)
    elif b < 0:
        for k in range(last + 1, first + 1):
            yield (a - k * p) // -b + 1


def sign_intervals(lo, hi, families):
    cuts = {lo, hi + 1}
    if lo != hi:
        for family in families:
            for a, b in combinations(family, 2):
                a0, a1 = subtract(a, b)
                if a1:
                    crossing = -a0 // a1
                    cuts.update(x for x in (crossing, crossing + 1) if lo < x <= hi)
    ordered = sorted(cuts)
    for a, b in pairwise(ordered):
        yield a, b - 1


def wrap_count(lo, hi, a, bound, minimum, p):
    """Count (j,z) with minimum <= a(j)+pz < bound(j) on the interval."""
    lo, hi = at_least(lo, hi, bound, minimum + 1)
    if lo > hi:
        return 0
    top = subtract(subtract(bound, (1, 0)), a)
    bottom = subtract(a, (minimum, 0))
    length = hi - lo + 1
    return (
        length
        + floor_sum(length, p, top[1], evaluate(top, lo))
        + floor_sum(length, p, bottom[1], evaluate(bottom, lo))
    )


def endpoints(orders, profiles, fixed, direction):
    word = fixed.copy()
    baseline = (0, 0)
    for order, values in zip(orders, profiles):
        types = values[::-1] if direction == 1 else values
        for (i, a), v in zip(order, types):
            word[i] = v
            baseline = add(baseline, scale(a, v))
    return tuple(word), baseline


def radius_two(endpoint, sites):
    yield endpoint
    for group in sites:
        for i, j in combinations(group, 2):
            if endpoint[i] != endpoint[j]:
                x = list(endpoint)
                x[i], x[j] = x[j], x[i]
                yield tuple(x)


def priced_endpoint(endpoint, sites, labels, key, p, cache, work):
    if endpoint not in cache:
        cache[endpoint] = []
        for z in radius_two(endpoint, sites):
            work["prime_checks"] += 1
            if dot(labels, z) % p == key:
                cache[endpoint].append(z)
    return cache[endpoint]


def prepare_profile(p, labels, groups, profiles, key, stride):
    fixed = [0] * len(labels)
    active = []
    adjusted = list(labels)
    for group, vals in zip(groups, profiles):
        if vals[0] == vals[-1]:
            for i in group:
                fixed[i] = vals[0]
                key -= labels[i] * vals[0]
            continue
        pivot = min(
            group,
            key=lambda i: sum(
                abs(centered(stride * (labels[j] - labels[i]), p)) for j in group
            ),
        )
        offset = labels[pivot]
        key -= offset * sum(vals)
        active.append((group, vals))
        for i in group:
            adjusted[i] = (labels[i] - offset) % p
    return fixed, active, adjusted, key % p


def sweep(
    p,
    physical_labels,
    signs,
    groups,
    profiles,
    key,
    start,
    stride,
    size,
    minimum,
    cache,
    work,
):
    fixed, active, adjusted, key0 = prepare_profile(
        p,
        physical_labels,
        groups,
        profiles,
        key,
        stride,
    )
    assert len(fixed) - sum(map(len, groups)) == 0
    sites = tuple(tuple(g) for g, _ in active)
    profiles = tuple(v for _, v in active)
    columns = {
        i: (start * adjusted[i] % p, centered(stride * adjusted[i], p))
        for group in sites
        for i in group
    }
    cuts = {0, size}
    for column in columns.values():
        wraps = tuple(wrap_starts(column, size, p))
        work["wraps"] += len(wraps)
        cuts.update(wraps)
    zero = -start * pow(stride, -1, p) % p
    if zero < size:
        cuts.update((zero, zero + 1))
    cuts = sorted(cuts)
    target = start * key0, stride * key0
    outputs = {}
    for lo, hi1 in pairwise(cuts):
        if lo == zero:
            continue
        lines = {
            i: (a - p * (evaluate((a, b), lo) // p), b) for i, (a, b) in columns.items()
        }
        families = [tuple(lines[i] for i in group) for group in sites]
        for start_j, end_j in sign_intervals(lo, hi1 - 1, families):
            work["orders"] += 1
            ordered = [
                tuple(
                    (i, lines[i])
                    for i in sorted(g, key=lambda i: evaluate(lines[i], start_j))
                )
                for g in sites
            ]
            possible_cuts = [
                tuple(
                    (
                        cut,
                        rows[cut:] + tuple((i, add(a, (p, 0))) for i, a in rows[:cut]),
                    )
                    for cut in range(len(rows))
                )
                for rows in ordered
            ]
            for group_cuts in product(*possible_cuts):
                cuts_word = tuple(c for c, _ in group_cuts)
                arrangements = tuple(g for _, g in group_cuts)
                if minimum is None:
                    for direction in (1, -1):
                        endpoint, _ = endpoints(
                            arrangements, profiles, fixed, direction
                        )
                        for z in priced_endpoint(
                            endpoint, sites, physical_labels, key, p, cache, work
                        ):
                            word = tuple(u * v for u, v in zip(signs, z))
                            outputs.setdefault(
                                word,
                                (evaluate((start, stride), start_j) % p, cuts_word),
                            )
                    continue
                gaps = tuple(
                    subtract(b[1], a[1])
                    for group in arrangements
                    for a, b in pairwise(group)
                )
                assert len(gaps) >= 2
                for left, right in sign_intervals(start_j, end_j, (gaps,)):
                    work["gap_cells"] += 1
                    two = sorted(gaps, key=lambda a: evaluate(a, left))[:2]
                    bound = add(*two)
                    for direction in (1, -1):
                        endpoint, extremum = endpoints(
                            arrangements, profiles, fixed, direction
                        )
                        difference = scale(subtract(target, extremum), direction)
                        work["floor_pairs"] += 1
                        if not wrap_count(left, right, difference, bound, minimum, p):
                            continue
                        work["apertures"] += 1
                        for z in priced_endpoint(
                            endpoint, sites, physical_labels, key, p, cache, work
                        ):
                            score = (0, 0)
                            for group in arrangements:
                                for i, a in group:
                                    score = add(score, scale(a, z[i]))
                            slack = scale(subtract(score, extremum), direction)
                            a, b = at_least(left, right, slack, minimum)
                            a, b = at_least(a, b, subtract(bound, slack), 1)
                            if a <= b:
                                word = tuple(u * v for u, v in zip(signs, z))
                                witness = (
                                    evaluate((start, stride), a) % p,
                                    a,
                                    cuts_word,
                                    evaluate(slack, a),
                                    evaluate(bound, a),
                                )
                                outputs.setdefault(word, witness)
    return outputs


def test_floor_sum():
    rng = Random(12937)
    for _ in range(600):
        p = rng.choice((17, 29, 41))
        width = rng.randrange(1, 90)
        a = rng.randrange(-2000, 2000), rng.randrange(-200, 200)
        b = rng.randrange(-20, 90), rng.randrange(-10, 10)
        m = rng.randrange(2)
        direct = sum(
            max(
                0,
                (evaluate(b, j) - 1 - evaluate(a, j)) // p
                + (evaluate(a, j) - m) // p
                + 1,
            )
            for j in range(width)
        )
        actual = wrap_count(0, width - 1, a, b, m, p)
        assert actual == direct


def native_profile_control():
    n, p, omega = 16, 47809, 3069
    powers = tuple(pow(omega, i, p) for i in range(n))
    rows = fmpz_mat(native_basis(n, p, omega)).lll(delta=0.75, eta=0.51, gram="exact")
    rows = [tuple(map(int, r)) for r in rows.tolist()]
    upper = min(map(energy, rows))
    guides = sorted({min(signed_rotations(r)) for r in rows if energy(r) <= upper + 1})
    guide = guides[5]
    group_data = groups_of(guide)
    groups = tuple(tuple(s) for _, s in group_data)
    profiles = guide_profiles(guide, group_data, upper // 2, upper - 1)[77]
    assert prod(multiplicity(v) for v in profiles) == 15120
    signs = tuple(1 if a >= 0 else -1 for a in guide)
    labels = tuple(a * b % p for a, b in zip(powers, signs))
    steps = sorted(
        {
            pow((powers[i] - powers[j]) % p, -1, p)
            for group in groups
            for i in group
            for j in group
            if i > j
        }
    )
    center_work, phase_work, radius_work = Counter(), Counter(), Counter()
    center_cache, phase_cache, radius_cache = {}, {}, {}
    centered_result = {}
    result = {}
    radius_result = {}
    for d in steps:
        centered_result.update(
            sweep(
                p,
                labels,
                signs,
                groups,
                profiles,
                0,
                p // 2 * d % p,
                d,
                1,
                0,
                center_cache,
                center_work,
            )
        )
        result.update(
            sweep(
                p,
                labels,
                signs,
                groups,
                profiles,
                0,
                (p // 2 - 8) * d % p,
                d,
                17,
                1,
                phase_cache,
                phase_work,
            )
        )
        radius_result.update(
            sweep(
                p,
                labels,
                signs,
                groups,
                profiles,
                0,
                p // 2 * d % p,
                d,
                1,
                None,
                radius_cache,
                radius_work,
            )
        )
    original = set(SplitBall(p, powers, upper - 1).fiber(0, upper - 1)) - {(0,) * n}
    assert len(original) == 32 and {energy(f) for f in original} == {8}
    true_words = {
        f
        for f in original
        if tuple(tuple(sorted(f[i] * signs[i] for i in group)) for group in groups)
        == profiles
    }
    assert (
        len(true_words) == 2
        and not centered_result
        and result
        and result.keys() <= true_words
    )
    assert radius_result.keys() <= true_words
    assert all(allowed_rounding(guide, f, upper // 2) is not None for f in result)
    print(
        f"p={p}, {len(steps)} pair controls, {len(true_words)} native words in the profile"
    )
    print(f"midpoint search {dict(center_work)}; outcomes {len(centered_result)}")
    print(f"variable phase search {dict(phase_work)}; outcomes {result}")
    print(
        f"midpoint two-site search without the gap test {dict(radius_work)}; outcomes {radius_result}"
    )


def large_progression_control():
    n, a = 16, 44
    p = a**n + 1
    assert fmpz(p).is_prime()
    powers = tuple(a**i for i in range(n))
    groups = (tuple(range(3)), tuple(range(3, n)))
    profiles = ((-1, 0, a), (0,) * (n - 3))
    size = (p - 1) // (2 * a * a)
    work = Counter()
    result = sweep(p, powers, (1,) * n, groups, profiles, 0, 1, 1, size, 1, {}, work)
    expected = {(a, -1) + (0,) * (n - 2), (0, a, -1) + (0,) * (n - 3)}
    assert result.keys() == expected and work["wraps"] == 0
    print(f"p={p}, {size} distinct progression multipliers, {dict(work)}")
    print(f"positive-slack native endpoint correction {result}")


if __name__ == "__main__":
    test_floor_sum()
    native_profile_control()
    large_progression_control()
