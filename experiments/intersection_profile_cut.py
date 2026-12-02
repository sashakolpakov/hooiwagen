"""Replay the degree-128 joint prefix and autocorrelation certificate.

Run with python3 experiments/intersection_profile_cut.py.
Only the Python standard library is needed.
"""

import json
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt


DEGREE = 128
PRIME = 8407134721
ROOT = 1024772299
DIMENSION = DEGREE // 2 - 1


def word_profile(word):
    """Return the coefficients of f times its conjugate in R."""
    product = [0] * DEGREE
    for i, first in word:
        for j, second in word:
            wraps, index = divmod(i - j, DEGREE)
            product[index] += (-1 if wraps % 2 else 1) * first * second
    assert product[DEGREE // 2] == 0
    assert all(product[DEGREE - j] == -product[j] for j in range(1, DIMENSION + 1))
    return product[0], tuple(product[1 : DIMENSION + 1])


def radius_three_table():
    """Index every integer profile half of l1 norm at most three by residue."""
    atom = {0: 0}
    for j in range(1, DIMENSION + 1):
        atom[j] = (pow(ROOT, j, PRIME) + pow(ROOT, -j, PRIME)) % PRIME
        atom[-j] = -atom[j]

    buckets = defaultdict(list)
    for a, b, c in combinations_with_replacement(range(-DIMENSION, DIMENSION + 1), 3):
        # Opposite nonzero atoms cancel. With zero padding the rest are unique.
        if (a and a == -b) or (a and a == -c) or (b and b == -c):
            continue
        residue = (atom[a] + atom[b] + atom[c]) % PRIME
        buckets[residue].append((a, b, c))
    count = sum(map(len, buckets.values()))
    assert count == sum(2**k * comb(DIMENSION, k) * comb(3, k) for k in range(4))
    return buckets, count


def profiles_on_shell(buckets, energy):
    """Join complementary residue buckets and apply the exact l1 cap."""
    limit = energy * (energy - 1) // 2
    candidates = set()
    pairs = 0
    for residue, left in buckets.items():
        right = buckets.get((-energy - residue) % PRIME, ())
        for first in left:
            for second in right:
                pairs += 1
                profile = [0] * DIMENSION
                for atom in first + second:
                    if atom:
                        profile[abs(atom) - 1] += 1 if atom > 0 else -1
                if sum(map(abs, profile)) <= limit:
                    candidates.add(tuple(profile))
    return candidates, pairs


def sparse(profile):
    return tuple((j, value) for j, value in enumerate(profile, 1) if value)


def root_power_bits(exponent, precision):
    """Coefficients of X^exponent=(1+pi)^exponent in F2[pi]/pi^precision."""
    exponent %= DEGREE  # X^n = -1 = 1 in this quotient, for precision <= n.
    mask = (1 << precision) - 1
    value = 1
    shift = 1
    while shift <= exponent and shift < precision:
        if exponent & shift:
            value = (value ^ (value << shift)) & mask
        shift *= 2
    return value


def child_supports(parent, half, energy):
    """Enumerate all low-weight refinements of this parity mask."""
    occupied = [i for i in range(half) if parent & (1 << i)]
    empty = [i for i in range(half) if not parent & (1 << i)]
    for positions in product(*((i, i + half) for i in occupied)):
        for count in range(min(len(empty), (energy - len(occupied)) // 2) + 1):
            for pairs in combinations(empty, count):
                yield positions + pairs + tuple(i + half for i in pairs)


def prefix_search(profiles, energy):
    """Reach the complete parity masks using only the computed profiles."""
    counts = {}
    surviving = {energy % 2}
    depth = 2
    while depth <= DEGREE:
        precision = min(DEGREE, 2 * depth)
        powers = [root_power_bits(i, precision) for i in range(DEGREE)]
        profile_bits = []
        for profile in profiles:
            value = energy % 2
            for lag, coefficient in sparse(profile):
                if coefficient % 2:
                    value ^= powers[lag] ^ powers[-lag]
            profile_bits.append(value)

        attempted = 0
        kept = set()
        for parent in surviving:
            for sites in child_supports(parent, depth // 2, energy):
                attempted += 1
                word_bits = 0
                norm_bits = 0
                for i in sites:
                    word_bits ^= powers[i]
                    for j in sites:
                        norm_bits ^= powers[i - j]
                valuation = (word_bits & -word_bits).bit_length() - 1 if word_bits else depth
                test_precision = min(DEGREE, 2 * depth, depth + valuation)
                mask = (1 << test_precision) - 1
                if any((norm_bits ^ value) & mask == 0 for value in profile_bits):
                    kept.add(sum(1 << i for i in sites))

        # At the terminal depth two odd coefficients cannot attain energy four.
        assert energy == 4
        weights = (0, 4) if depth == DEGREE else (0, 2, 4)
        counts[depth] = {
            "ordinary_shell_tags": sum(comb(depth, w) for w in weights if w <= depth),
            "attempted_masks": attempted,
            "cumulative_profile_tags": len(kept),
        }
        surviving = kept
        depth *= 2
    return surviving, counts


def shell_four_lifts(mask):
    """List the integral coefficient words with this full parity and energy four."""
    if not mask:
        for i in range(DEGREE):
            for value in (-2, 2):
                yield ((i, value),)
    elif mask.bit_count() == 4:
        sites = [i for i in range(DEGREE) if mask & (1 << i)]
        for signs in product((-1, 1), repeat=4):
            yield tuple(zip(sites, signs))


def main():
    assert 2 ** (DEGREE // 4) <= PRIME < 2 ** (1 + DEGREE // 4)
    assert all(PRIME % divisor for divisor in range(2, isqrt(PRIME) + 1))
    assert pow(ROOT, DEGREE, PRIME) == PRIME - 1

    buckets, records = radius_three_table()
    assert (records, len(buckets)) == (341503, 341483)
    by_energy = {}
    pairs_examined = {}
    for energy in range(1, 5):
        by_energy[energy], pairs_examined[energy] = profiles_on_shell(buckets, energy)
    assert all(not by_energy[energy] for energy in (1, 2, 3))
    profiles = by_energy[4]

    # Modulo pi^4, X^4 = 1 in characteristic two. At even energy only
    # odd lags survive, all with the common factor X + X^3.
    assert all(sum(profile[::2]) % 2 == 1 for profile in profiles)
    masks, levels = prefix_search(profiles, 4)
    roots = [pow(ROOT, i, PRIME) for i in range(DEGREE)]
    lifts = 0
    solutions = []
    for mask in masks:
        for word in shell_four_lifts(mask):
            lifts += 1
            if sum(value * roots[i] for i, value in word) % PRIME == 0:
                solutions.append(word)
    assert solutions
    witness = min(solutions)
    witness_energy, actual_profile = word_profile(witness)
    assert witness_energy == 4 and actual_profile in profiles
    expected_profiles = {
        ((11, -1), (26, 1), (36, 1), (47, -1), (55, 1), (62, 1)),
        ((10, 1), (26, 1), (31, -1), (40, 2), (50, -1)),
    }
    assert {sparse(profile) for profile in profiles} == expected_profiles
    assert [row["attempted_masks"] for row in levels.values()] == [2, 4, 48, 256, 512, 1024, 2048]
    assert [row["cumulative_profile_tags"] for row in levels.values()] == [1, 4, 16, 32, 64, 128, 256]
    assert lifts == 4096 and len(solutions) == 256
    orbit = set()
    for shift in range(2 * DEGREE):
        rotated = []
        for i, value in witness:
            wraps, target = divmod(i + shift, DEGREE)
            rotated.append((target, -value if wraps % 2 else value))
        orbit.add(tuple(sorted(rotated)))
    assert set(solutions) == orbit
    print(json.dumps({
        "degree": DEGREE,
        "prime": PRIME,
        "root": ROOT,
        "recovered_witness": witness,
        "minimum_squared_norm": witness_energy,
        "radius_three_records": records,
        "occupied_residue_keys": len(buckets),
        "ordered_pairs_examined": pairs_examined,
        "profile_counts_before_prefix": {e: len(rows) for e, rows in by_energy.items()},
        "energy_four_profiles": sorted(sparse(profile) for profile in profiles),
        "actual_witness_profile": sparse(actual_profile),
        "zero_prefix_mod_pi_squared_nonzero_hits_through_four": 0,
        "prefix_levels": levels,
        "signed_coefficient_lifts_checked": lifts,
        "all_minimizers_found": len(solutions),
        "recovered_witness_orbit_size": len(orbit),
    }, indent=2))


if __name__ == "__main__":
    main()
