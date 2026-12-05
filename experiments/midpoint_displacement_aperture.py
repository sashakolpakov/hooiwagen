"""Audit an exact correction box for a midpoint-guide proposal."""

from collections import defaultdict
from fractions import Fraction
from itertools import product

from canonical_midpoint_pair_join import allocation_parameters, canonical_join, sign
from congruence_dither_anchors import ball, dot, energy, native_rows
from midpoint_rounding_concentration import signed_rotations
from projected_midpoint_preparation import candidate_count


def clipped(word, box):
    return tuple(sign(a) * max(0, abs(a) - radius) for a, radius in zip(word, box))


def dictionary(guide, weights, prime, limit):
    sites, count = [], 0
    values = {0: ()}
    for i, g in enumerate(guide):
        if abs(g) > 1 or 3 * len(values) > limit:
            continue
        enlarged = {}
        for key, digits in values.items():
            for digit in (-1, 0, 1):
                label = (key + weights[i] * digit) % prime
                count += 1
                if label in enlarged:
                    break
                enlarged[label] = (*digits, digit)
            else:
                continue
            break
        else:
            values = enlarged
            sites.append(i)
    return sites, values, count


def in_projection(f, guide, cap, grade):
    if energy(f) > grade:
        return False
    u, limit = allocation_parameters(guide, cap)
    savings = sorted(
        (2 * sign(g) * a - abs(g) for g, a in zip(guide, f) if g % 2), reverse=True
    )
    right_energy = sum((a - b) ** 2 for a, b in zip(u, f))
    return right_energy - sum(max(0, value) for value in savings[:limit]) <= cap


def small_control():
    guide, grade, cap = (-1, 1, 2, 0), 5, 3
    box = (1, 2, 0, 1)
    roundings = list(product(*(sorted({g // 2, (g + 1) // 2}) for g in guide)))
    physical = {
        f
        for _, f in ball(len(guide), grade)
        if any(
            energy(x) <= cap and sum((a - b) ** 2 for a, b in zip(x, f)) <= cap
            for x in roundings
        )
    }
    corrections = list(product(*(range(-r, r + 1) for r in box)))
    aperture = {
        tuple(a + b for a, b in zip(f, c)) for f in physical for c in corrections
    }
    for z in product(range(-3, 4), range(-4, 5), range(-2, 3), range(-3, 4)):
        assert (z in aperture) == (clipped(z, box) in physical)
    size, _, _, _ = candidate_count(guide, cap, grade, exact=False, box=box)
    assert size == len(aperture)

    prime, weights = 17, (1, 2, 4, 8)
    lists = defaultdict(list)
    for c in corrections:
        lists[dot(weights, c) % prime].append(c)
    assert len(lists) < len(corrections)
    totals = defaultdict(Fraction)
    for z in aperture:
        choices = lists.get(dot(weights, z) % prime, ())
        for c in choices:
            f = tuple(a - b for a, b in zip(z, c))
            if energy(f) == grade and f in physical:
                totals[f] += Fraction(1, len(choices))
    native = {
        f for f in physical if energy(f) == grade and dot(weights, f) % prime == 0
    }
    assert native and dict(totals) == dict.fromkeys(native, len(lists))
    print(
        f"Colliding control: {len(corrections)} corrections at {len(lists)} residues, {len(native)} verified targets"
    )


def main():
    small_control()
    n, prime, root = 16, 4166689, 3129791
    weights = tuple(pow(root, i, prime) for i in range(n))
    rows = native_rows(prime, weights)
    incumbent = min(map(energy, rows))
    grade, cap = incumbent - 1, incumbent // 2
    guides = sorted(
        {min(signed_rotations(g)) for g in rows if energy(g) <= incumbent + 1}
    )
    for index, guide in enumerate(guides, 1):
        sites, lookup, probes = dictionary(guide, weights, prime, 3**9)
        box = tuple(int(i in sites) for i in range(n))
        size, visits, transitions, peak = candidate_count(
            guide, cap, grade, exact=False, box=box
        )
        old, _, _, _ = candidate_count(guide, cap, grade)
        baseline_cap, _, _, _ = candidate_count(guide, cap, grade, exact=False)
        gain = Fraction(old * len(lookup), size)
        print(
            f"guide {index}: {len(sites)} correction sites, {len(lookup)} labels, {probes} dictionary probes, "
            f"{size} aperture words, {visits} visits, {transitions} transitions, peak {peak}"
        )
        print(
            f"grade-{grade} relative gain {float(gain):.5f}; sublevel gain {baseline_cap * len(lookup) / size:.5f}"
        )
        native, _, _, _ = canonical_join(guide, weights, prime, cap, grade)
        if not native:
            continue
        assert index == 4 and len(native) == 1 and len(lookup) == 3 ** len(sites)
        f = next(iter(native))
        for values in product((-1, 0, 1), repeat=len(sites)):
            c = [0] * n
            for i, digit in zip(sites, values):
                c[i] = digit
            z = tuple(a + b for a, b in zip(f, c))
            assert in_projection(clipped(z, box), guide, cap, grade)
            label = dot(weights, z) % prime
            assert lookup[label] == values
            assert tuple(a - b for a, b in zip(z, c)) == f
        assert gain > 1
        print(
            f"One verified grade-{grade} word has {len(lookup)} distinct clean preimages."
        )
        print(f"Its improved initial mass is exactly {Fraction(len(lookup), size)}.")
        break
    else:
        raise AssertionError("No occupied guide")


if __name__ == "__main__":
    main()
