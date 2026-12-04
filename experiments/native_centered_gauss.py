"""One centered binary Gauss line per new carrier reading.

Run python3 experiments/native_centered_gauss.py. Only the native input is
used to construct each word. The fixed order menu is motivated by exploratory
trials on the degree-eight example. All menu outcomes are reported. An
independent full-ball check on the two small fixtures follows the search.
"""

import json
from collections import Counter
from math import gcd

from native_binary_row_slicing import gauss_basis, precompute_residuals
from native_full_lane_join import energy, integer_ball, kernel_incumbent
from native_interval_inverse import dot
from native_interval_progressions import calibrated_rows, centered
from sunit_probe import determinant


def reading_basis(n, p, omega):
    assert n >= 2 and n & (n - 1) == 0 and pow(omega, n, p) == p - 1
    weights = tuple(pow(omega, i, p) for i in range(n))
    lane = weights[::2]
    basis = calibrated_rows(p, lane)
    assert abs(determinant(basis)) == p ** (len(lane) - 1)
    schedule = []
    for w in basis:
        assert all((x - w[0] * h) % p == 0 for x, h in zip(w, lane))
        for parity in (0, 1):
            row = tuple(w[i // 2] if i % 2 == parity else 0 for i in range(n))
            # The even and odd lane evaluations of a native word are opposite.
            multiplier = (-1) ** parity * w[0] * pow(weights[parity], -1, p) % p
            schedule.append((row, multiplier))
    # The combined matrix sends the native lattice to an index-p^(n-1)
    # sublattice. Its image is inside {z_i = multiplier_i*t (mod p)}.
    # One multiplier is a unit, so the two indices coincide. Consequently
    # every specified prefix in this common-residue set extends integrally.
    assert any(multiplier for _, multiplier in schedule)
    return weights, schedule


def order_menu(n):
    evens = list(range(0, n, 2))
    odds = list(range(1, n, 2))
    yield "interleaved", tuple(range(n))
    yield "reverse", tuple(reversed(range(n)))
    for shift in range(len(odds)):
        yield f"reverse_even_shift_odd_{shift}", tuple(evens[::-1] + odds[shift:] + odds[:shift])


def centered_word(weights, schedule, p, order):
    rows = precompute_residuals([schedule[i] for i in order])
    _, multiplier, normal, _ = rows[0]
    # If the first reading has multiplier zero, it ranges over pZ and the
    # common residue is still free. Otherwise its first step fixes the residue.
    residue = pow(multiplier, -1, p) if multiplier else None
    step = normal if multiplier else tuple(p * a for a in normal)
    vertical_steps = 0
    for row, multiplier, normal, norm in rows[1:]:
        drift = dot(row, step)
        previous_energy = energy(step)
        free_residue = residue is None and multiplier != 0
        modulus = 1 if free_residue else p
        slope = 0 if residue is None else centered(multiplier * residue, p)
        u, _, squared, _, _ = gauss_basis(modulus, slope, previous_energy, drift, norm)
        # A binary Hermite check in the actual projected physical metric.
        assert 3 * squared**2 * norm <= 4 * previous_energy * modulus**2
        change = u[1] - drift * u[0]
        step = tuple(u[0] * a + change * b for a, b in zip(step, normal))
        assert energy(step) == squared
        if free_residue:
            residue = u[1] * pow(multiplier, -1, p) % p
        elif residue is not None:
            residue = residue * u[0] % p
        vertical_steps += u[0] == 0

    assert all(x.denominator == 1 for x in step)
    word = tuple(int(x) for x in step)
    assert any(word) and dot(word, weights) % p == 0
    # A primitive generator in the native lattice can have ambient content p.
    content = gcd(*word)
    assert content == 1 or (content == p and dot([x // p for x in word], weights) % p)
    return word, vertical_steps


def replay(n, p, omega):
    weights, schedule = reading_basis(n, p, omega)
    best = None
    trials = []
    for name, order in order_menu(n):
        word, vertical = centered_word(weights, schedule, p, order)
        q = energy(word)
        trials.append({"order": name, "energy": q, "vertical_steps": vertical})
        if best is None or q < best["energy"]:
            best = {"order": name, "indices": order, "energy": q, "word": word}

    incumbent = energy(kernel_incumbent(p, weights))
    # Independent small-fixture audit. The search above has no energy cutoff.
    control_cap = min(incumbent, best["energy"])
    native_minimum = min(
        energy(x) for x in integer_ball(n, control_cap) if any(x) and dot(weights, x) % p == 0
    )
    return {
        "n": n, "p": p, "omega": omega, "best": best,
        "ordinary_gram_lll": incumbent, "control_minimum": native_minimum,
        "order_count": len(trials), "binary_reductions": len(trials) * (n - 1),
        "off_center_lines": 0,
        "energy_histogram": dict(sorted(Counter(t["energy"] for t in trials).items())),
        "trials": trials,
    }


if __name__ == "__main__":
    print(json.dumps([replay(8, 3217, 279), replay(16, 1153, 194)], indent=2))
