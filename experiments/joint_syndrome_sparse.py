#!/usr/bin/env python3
"""Exact sparse cyclic core and finite checks for joint-syndrome search.

The sparse transform is implemented. Stage-dependent scalar-character
filters are checked on small instances by exhaustive paths. This replay
does not implement the general convex integer algorithm in the theorem.
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt
from random import Random
import json


def ceil_fraction(value):
    return -((-value.numerator) // value.denominator)


def sparse_transform(costs, modulus, budget, cap=None):
    """Emit cost<=budget residues, without scanning the cyclic modulus.

    Values are (minimum cost, old residue, added integer coordinate).
    Stop after cap+1 DISTINCT outputs when a cap is supplied.
    """
    if modulus < 1 or budget < 0 or (cap is not None and cap < 0):
        raise ValueError("positive modulus and nonnegative budgets required")
    if any(not 0 <= h < modulus or w < 0 for h, w in costs.items()):
        raise ValueError("invalid residue or prefix cost")
    hull, cuts = [], []
    seeds = sorted((h + shift * modulus, w, h)
                   for h, w in costs.items() for shift in (-1, 0, 1))
    for center, weight, old in seeds:
        while hull:
            previous, old_weight, _ = hull[-1]
            crossing = Fraction(weight + center * center
                                - old_weight - previous * previous,
                                2 * (center - previous))
            if len(hull) == 1 or crossing > cuts[-1]:
                break
            hull.pop()
            cuts.pop()
        cuts.append(None if not hull else crossing)
        hull.append((center, weight, old))

    output = {}
    for index, (center, weight, old) in enumerate(hull):
        if weight > budget:
            continue
        radius = isqrt(budget - weight)
        lower = max(0, center - radius,
                    ceil_fraction(cuts[index]) if index else 0)
        upper = min(modulus - 1, center + radius,
                    ceil_fraction(cuts[index + 1]) - 1
                    if index + 1 < len(hull) else modulus - 1)
        for residue in range(lower, upper + 1):
            coordinate = residue - center
            output[residue] = (weight + coordinate * coordinate,
                               old, coordinate)
            if cap is not None and len(output) > cap:
                return output, True
    return output, False


def scalar_suffix_pass(syndrome, energy, stage, generators, modulus,
                       characters, budget):
    """Exact k=1 relaxation, including a zero-rank suffix matrix."""
    remaining = generators[stage:]
    subgroup_step = modulus
    for value in remaining:
        subgroup_step = gcd(subgroup_step, value)
    if syndrome % subgroup_step:
        return False
    character = characters[stage]
    # Input-fixed nonbalanced lifts, not a replacement made per threshold.
    lifts = [Fraction(character * value % modulus, modulus)
             for value in remaining]
    gram = sum((entry * entry for entry in lifts), Fraction(0))
    value = Fraction(character * syndrome % modulus, modulus)
    distance = min(value, 1 - value)
    if not gram:
        return not distance and energy <= budget
    return energy + distance * distance / gram <= budget


def check_eligible_paths(generators, modulus, characters, budget):
    """Compare cheapest-prefix dominance against actual eligible paths."""
    size = len(generators)
    radius = isqrt(budget)
    states = {(0, False): 0}
    observed = [states]
    for stage, generator in enumerate(generators, 1):
        following = {}
        for (syndrome, nonzero), energy in states.items():
            for coordinate in range(-radius, radius + 1):
                cost = energy + coordinate * coordinate
                target = (syndrome + coordinate * generator) % modulus
                if cost > budget or not scalar_suffix_pass(
                        target, cost, stage, generators, modulus,
                        characters, budget):
                    continue
                key = (target, nonzero or coordinate != 0)
                following[key] = min(following.get(key, cost), cost)
        states = following
        observed.append(states)

        exhaustive = {}
        for prefix in product(range(-radius, radius + 1), repeat=stage):
            energy = syndrome = 0
            for index, coordinate in enumerate(prefix, 1):
                energy += coordinate * coordinate
                syndrome = (syndrome
                            + coordinate * generators[index - 1]) % modulus
                if not scalar_suffix_pass(syndrome, energy, index,
                                          generators, modulus,
                                          characters, budget):
                    break
            else:
                key = (syndrome, any(prefix))
                exhaustive[key] = min(exhaustive.get(key, energy), energy)
        assert states == exhaustive

    actual = None
    for word in product(range(-radius, radius + 1), repeat=size):
        energy = sum(value * value for value in word)
        if not any(word) or energy > budget:
            continue
        if sum(a * b for a, b in zip(word, generators)) % modulus == 0:
            actual = energy if actual is None else min(actual, energy)
    assert states.get((0, True)) == actual
    return observed


def replay():
    random = Random(83)
    comparisons = 0
    for modulus in (3, 9, 17, 101):
        for _ in range(30):
            costs = {h: random.randrange(12)
                     for h in random.sample(range(modulus), min(4, modulus))}
            budget = random.randrange(25)
            sparse, capped = sparse_transform(costs, modulus, budget)
            expected = {}
            for residue in range(modulus):
                value = min(w + min((residue - h + shift * modulus) ** 2
                                    for shift in (-1, 0, 1))
                            for h, w in costs.items())
                if value <= budget:
                    expected[residue] = value
            assert not capped
            assert {h: row[0] for h, row in sparse.items()} == expected
            for residue, (cost, old, coordinate) in sparse.items():
                assert (old + coordinate) % modulus == residue
                assert costs[old] + coordinate * coordinate == cost
            comparisons += 1

    huge = (1 << 100) + 267
    sparse, capped = sparse_transform({1: 2, huge - 2: 3}, huge, 20)
    assert not capped and len(sparse) == 12
    stopped, capped = sparse_transform({0: 0}, huge, 1 << 220, 7)
    assert capped and len(stopped) == 8

    path_checks = 0
    for generators, modulus, characters in (
            ([1, 2, 4, 8], 17, [1, 2, 3, 4, 5]),
            ([2, 4, 3], 12, [1, 5, 2, 3]),
            ([0, 2, 3], 6, [0, 1, 0, 2])):
        previous = None
        for budget in range(6):
            states = check_eligible_paths(generators, modulus,
                                          characters, budget)
            if previous is not None:
                for old, new in zip(previous, states):
                    assert set(old) <= set(new)
            previous = states
            path_checks += 1

    print(json.dumps({"status": "PASS", "dense_comparisons": comparisons,
                      "huge_modulus_bits": huge.bit_length(),
                      "huge_modulus_outputs": len(sparse),
                      "cap_outputs": len(stopped),
                      "stage_dependent_path_checks": path_checks,
                      "general_convex_integer_solver_implemented": False},
                     indent=2))


if __name__ == "__main__":
    replay()
