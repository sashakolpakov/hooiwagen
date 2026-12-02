#!/usr/bin/env python3
"""Finite exact radix-filter replay; not the general convex-IP solver."""
from fractions import Fraction
from itertools import product
from math import isqrt
import json


def search(a, dimension, modulus, budget, target=0):
    assert (a ** dimension + 1) % modulus == 0
    quotient = (a ** dimension + 1) // modulus
    ceiling = isqrt((budget + a * a - 2) // (a * a - 1))
    if ceiling * ceiling * (a * a - 1) < budget:
        ceiling += 1
    bound = 1 + min(modulus, (1 + 4 * ceiling * quotient) * (1 + 2 * ceiling))
    states = {(0, False): (0, ())}
    widths = [1]
    for stage in range(1, dimension + 1):
        following = {}
        generator = pow(a, stage - 1, modulus)
        inverse = pow(a, -stage, modulus)
        tail = a ** (dimension - stage)
        gram = Fraction((tail * tail - 1) // (a * a - 1), modulus * modulus)
        for (previous, nonzero), (energy, word) in states.items():
            for coordinate in range(-isqrt(budget), isqrt(budget) + 1):
                cost = energy + coordinate * coordinate
                if cost > budget:
                    continue
                residue = (previous + generator * coordinate) % modulus
                phase = Fraction(inverse * (target - residue) % modulus, modulus)
                distance = min(phase, 1 - phase)
                if ((gram and cost + distance * distance / gram > budget)
                        or (not gram and distance)):
                    continue
                candidate = cost, word + (coordinate,)
                key = residue, nonzero or coordinate != 0
                if key not in following or candidate < following[key]:
                    following[key] = candidate
        states = following
        assert len(states) <= bound
        widths.append(len(states))
        for cost, word in states.values():
            value = sum(x * a ** j for j, x in enumerate(word))
            assert (a * a - 1) * value * value <= budget * a ** (2 * stage)
            remainder = (value - target) * tail % modulus
            remainder = min(remainder, modulus - remainder)
            assert (a * a - 1) * remainder * remainder <= budget * tail * tail
    return states, widths


def replay():
    for a, dimension, modulus in ((2, 4, 17), (2, 6, 13), (3, 4, 41)):
        upper = a * a + 1
        brute = {}
        for word in product(range(-isqrt(upper), isqrt(upper) + 1), repeat=dimension):
            cost = sum(x * x for x in word)
            if cost <= upper:
                key = sum(x * a ** j for j, x in enumerate(word)) % modulus, any(word)
                brute[key] = min(brute.get(key, cost), cost)
        states, _ = search(a, dimension, modulus, upper)
        assert states[(0, True)][0] == brute[(0, True)]
    affine = {}
    for word in product(range(-2, 3), repeat=4):
        cost = sum(x * x for x in word)
        if cost <= 4:
            residue = sum(x * 2 ** j for j, x in enumerate(word)) % 17
            affine[residue] = min(affine.get(residue, cost), cost)
    for target in range(17):
        states, _ = search(2, 4, 17, 4, target)
        assert min(row[0] for row in states.values()) == affine[target]
    states, widths = search(8, 64, 8 ** 64 + 1, 65)
    assert states[(0, True)][0] == 65
    below, _ = search(8, 64, 8 ** 64 + 1, 64)
    assert (0, True) not in below
    print(json.dumps({"status": "PASS", "small_svp_cases": 3,
                      "affine_targets": 17, "dimension64_minimum": 65,
                      "dimension64_filtered_width": max(widths),
                      "dimension64_raw_midpoint_width": 1 << 32,
                      "general_convex_integer_solver_implemented": False}, indent=2))


if __name__ == "__main__":
    replay()
