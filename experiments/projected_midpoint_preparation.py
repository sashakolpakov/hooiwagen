"""Prepare/count distinct feasible differences from a common-step midpoint guide."""

from collections import defaultdict
from math import isqrt

from canonical_midpoint_pair_join import allocation_parameters, canonical_join, sign
from congruence_dither_anchors import ball, dot, energy, native_rows
from midpoint_rounding_concentration import signed_rotations


def candidate_count(guide, cap, grade, *, exact=True, box=None, right=None):
    base = tuple(sign(g) * (abs(g) // 2) for g in guide)
    right = cap if right is None else right
    if right < 0 or grade < 0 or energy(base) > cap:
        return 0, 0, 0, 0
    odd_magnitudes = {abs(g) for g in guide if g % 2}
    assert len(odd_magnitudes) <= 1
    limit = (cap - energy(base)) // next(iter(odd_magnitudes)) if odd_magnitudes else 0
    alphabet = range(-isqrt(grade), isqrt(grade) + 1)
    radii = (0,) * len(guide) if box is None else box
    assert len(radii) == len(guide) and all(r >= 0 for r in radii)
    assert not exact or not any(radii)
    assert all(r == 0 or abs(g) <= 1 for g, r in zip(guide, radii))
    local = [
        [
            (
                digit * digit,
                (a - digit) ** 2,
                2 * sign(g) * digit - abs(g) if g % 2 else 0,
                2 * radius + 1 if digit == 0 else 1,
            )
            for digit in alphabet
        ]
        for a, g, radius in zip(base, guide, radii)
    ]
    thresholds = {0}
    if limit:
        thresholds.update(
            saving for site in local for _, _, saving, _ in site if saving > 0
        )

    count, visits, transitions, maximum = 0, 0, 0, 0
    for threshold in sorted(thresholds):
        right_cap = right + limit * threshold
        states = {(0, 0, 0, 0): 1}
        for site in local:
            following = defaultdict(int)
            prepared = [
                (
                    dg,
                    cost - max(0, saving - threshold) if limit else cost,
                    int(bool(limit) and saving > threshold),
                    int(threshold > 0 and saving >= threshold),
                    ways,
                )
                for dg, cost, saving, ways in site
            ]
            visits += len(states)
            for (g, cost, above, atleast), multiplicity in states.items():
                for dg, dc, da, dt, ways in prepared:
                    transitions += 1
                    if (
                        g + dg <= grade
                        and cost + dc <= right_cap
                        and above + da < max(1, limit)
                    ):
                        following[
                            g + dg, cost + dc, above + da, min(limit, atleast + dt)
                        ] += multiplicity * ways
            states = following
            maximum = max(maximum, len(states))
        count += sum(
            multiplicity
            for (g, _, _, atleast), multiplicity in states.items()
            if (not exact or g == grade) and (not threshold or atleast == limit)
        )
    return count, visits, transitions, maximum


def physical_reference(guide, cap, grade):
    base, limit = allocation_parameters(guide, cap)
    count = 0
    for g, f in ball(len(guide), grade):
        if g != grade:
            continue
        savings = sorted(
            (2 * sign(g) * a - abs(g) for g, a in zip(guide, f) if g % 2), reverse=True
        )
        right = sum((a - b) ** 2 for a, b in zip(f, base))
        if right - sum(max(0, value) for value in savings[:limit]) <= cap:
            count += 1
    return count


def main():
    for guide, grade, cap in (
        ((1, -1, 0, -2, 1, 2, 1, 0), 7, 4),
        ((3, -3, 0, -2, 3, 2, 3, 0), 9, 7),
        ((3, -3, 0, 0), 5, 2),
    ):
        count, _, _, _ = candidate_count(guide, cap, grade)
        assert count == physical_reference(guide, cap, grade)

    prime, root = 4166689, 3129791
    weights = tuple(pow(root, i, prime) for i in range(16))
    rows = native_rows(prime, weights)
    incumbent = min(map(energy, rows))
    grade, cap = incumbent - 1, incumbent // 2
    guides = sorted(
        {min(signed_rotations(g)) for g in rows if energy(g) <= incumbent + 1}
    )
    for index, guide in enumerate(guides, 1):
        count, visits, transitions, maximum = candidate_count(guide, cap, grade)
        native, _, _, _ = canonical_join(guide, weights, prime, cap, grade)
        assert all(dot(weights, f) % prime == 0 and energy(f) == grade for f in native)
        print(
            f"guide {index}: distinct candidates={count}, native={len(native)}, "
            f"prefix states={visits}, transitions={transitions}, peak={maximum}"
        )
        if native:
            assert len(native) == 1 and index == 4
            print(f"Uniform physical proposal has native mass 1/{count} on this chart")
            break
    else:
        raise AssertionError("No occupied chart")


if __name__ == "__main__":
    main()
