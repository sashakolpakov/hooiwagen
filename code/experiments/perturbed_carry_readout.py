"""Read a signed native minimum from perturbed scalar carries on a small shell.

Run python3 experiments/perturbed_carry_readout.py. The arithmetic oracle is
a min-plus transfer with one input-dependent intermediate residue restriction.
It returns one integer, with zero as the default on an empty transfer. The
Fourier calculation is an exact classical simulation of a noisy query.
"""

import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from random import Random


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def centered(x, q):
    return (x + q // 2) % q - q // 2


def scalar_carry(weights, p, grade, tags, q):
    """Keep two of q colors halfway through the raw, unmarked transfer."""
    states = {(0, 0): 0}
    transitions = 0
    peak = 1
    row_weights = [w + p * tag for w, tag in zip(weights, tags)]
    for i, row_weight in enumerate(row_weights):
        layer = {}
        for (used, residue), price in states.items():
            radius = isqrt(grade - used)
            for digit in range(-radius, radius + 1):
                transitions += 1
                new_residue = (residue + digit * weights[i]) % p
                if i + 1 == len(weights) // 2 and (new_residue - sum(tags)) % q >= 2:
                    continue
                key = used + digit**2, new_residue
                cost = price + digit * row_weight
                if key not in layer or cost < layer[key]:
                    layer[key] = cost
        states = layer
        peak = max(peak, len(states))
    price = states.get((grade, 0))
    if price is None:
        return 0, transitions, peak
    assert price % p == 0
    return price // p, transitions, peak


def outcome_law(offsets, scalars, q):
    """Exact law after multiplication of the measured frequency by k inverse.

    For candidate v, the target Fourier amplitude at kv for phase k is the
    normalized sum of zeta^(k*(scalar(u)-v.u)). Averaging its squared modulus
    over k=1,...,q-1 gives the integer numerator calculated below.
    """
    size = len(offsets)
    denominator = (q - 1) * size**2
    if all((s - scalars[0]) % q == 0 for s in scalars):
        return {tuple(0 for _ in offsets[0]): denominator}, denominator
    masses = {}
    for vector in offsets:
        histogram = [0] * q
        for u, scalar in zip(offsets, scalars):
            histogram[(scalar - dot(vector, u)) % q] += 1
        mass = q * sum(a * a for a in histogram) - size**2
        if mass:
            masses[tuple(centered(x, q) for x in vector)] = mass
    assert sum(masses.values()) == denominator
    return masses, denominator


def phase_crosscheck(errors, q):
    """Multiply the phase polynomial by its conjugate for every nonzero k."""
    histogram = Counter(e % q for e in errors)
    coefficients = [0] * q
    for k in range(1, q):
        for x, nx in histogram.items():
            for y, ny in histogram.items():
                coefficients[k * (x - y) % q] += nx * ny
    # Every nonzero coefficient is equal. Sum zeta^a over a=1..q-1 is -1.
    assert len(set(coefficients[1:])) == 1
    return Fraction(coefficients[0] - coefficients[1], (q - 1) * len(errors) ** 2)


def verified_samples(masses, denominator, weights, p, grade, rng):
    for trial in range(1, 10001):
        index = rng.randrange(denominator)
        for vector, weight in masses.items():
            index -= weight
            if index < 0:
                break
        if dot(vector, vector) == grade and dot(weights, vector) % p == 0:
            return {"tries": trial, "word": vector}
    raise AssertionError("no verified sample in the replay budget")


def exact_shell(weights, p, grade):
    radius = isqrt(grade)
    return [
        x
        for x in product(range(-radius, radius + 1), repeat=len(weights))
        if dot(x, x) == grade and dot(x, weights) % p == 0
    ]


def stability_audit(words, weights, p, base, q):
    def base_price(x):
        return dot(weights, x) // p + dot(base, x)

    winner = min(words, key=base_price)
    # A linear function on this finite rectangular box attains its minimum
    # at the coordinatewise endpoint selected by the sign of its coefficient.
    margin = min(
        base_price(x)
        - base_price(winner)
        + (q - 1) * sum(min(0, a - b) for a, b in zip(x, winner))
        for x in words
        if x != winner
    )
    assert margin > 0
    return winner, base_price(winner), margin


def replay():
    n, p, omega = 4, 41, 3
    assert pow(omega, n, p) == p - 1
    weights = tuple(centered(pow(omega, i, p), p) for i in range(n))
    # The native word omega-X gives a starting energy bound directly.
    bound = omega**2 + 1
    rng = Random(0)
    base = tuple(rng.randint(1, 4096) for _ in range(n))
    q = next(prime for prime in (3, 5, 7, 11) if prime > 2 * isqrt(bound))
    stages = []
    for grade in range(1, bound + 1):
        offsets = list(product(range(q), repeat=n))
        values = []
        work = 0
        widest = 0
        for u in offsets:
            tags = tuple(t + d for t, d in zip(base, u))
            scalar, visits, width = scalar_carry(weights, p, grade, tags, q)
            values.append(scalar)
            work += visits
            widest = max(widest, width)
        masses, denominator = outcome_law(offsets, values, q)
        accepted = {
            x: count
            for x, count in masses.items()
            if count and dot(x, x) == grade and dot(weights, x) % p == 0
        }
        stages.append(
            {
                "grade": grade,
                "q": q,
                "offsets": len(offsets),
                "scalar_dp_transitions": work,
                "peak_scalar_dp_states": widest,
                "verified_words_with_fourier_mass": len(accepted),
            }
        )
        if accepted:
            break
    else:
        raise AssertionError("the readout did not produce a native word")

    # Independent audits start here. These words, labels, and histograms were
    # unavailable to the scalar oracle. Lower emptiness is checked exactly.
    assert all(not exact_shell(weights, p, e) for e in range(1, grade))
    native = exact_shell(weights, p, grade)
    winner, intercept, margin = stability_audit(native, weights, p, base, q)
    errors = [s - intercept - dot(winner, u) for u, s in zip(offsets, values)]
    size = len(offsets)
    correct = sum(d == 0 for d in errors)
    correct_mod = sum(d % q == 0 for d in errors)
    assert size < q * correct and 2 * correct_mod < size
    guaranteed = Fraction(q * correct - size, (q - 1) * size) ** 2
    observed = Fraction(masses[winner], denominator)
    assert observed == phase_crosscheck(errors, q) and observed >= guaranteed

    # Synthetic adversarial control: preserve exactly the genuine correct
    # offsets and distribute all other errors evenly over nonzero residues.
    fake = []
    bad_seen = 0
    for d in errors:
        if d == 0:
            fake.append(0)
        else:
            fake.append(1 + bad_seen % (q - 1))
            bad_seen += 1
    synthetic_probability = phase_crosscheck(fake, q)
    assert guaranteed <= synthetic_probability <= observed

    return {
        "n": n,
        "p": p,
        "omega": omega,
        "weights": weights,
        "base_tags": base,
        "input_energy_bound": bound,
        "stages": stages,
        "minimum": grade,
        "independent_native_shell_size": len(native),
        "stable_winner": winner,
        "base_carry": intercept,
        "least_margin_over_all_offsets": margin,
        "correct_integer_replies": correct,
        "correct_mod_q_replies": correct_mod,
        "winning_error_histogram_mod_q": sorted(Counter(d % q for d in errors).items()),
        "winner_probability": str(observed),
        "winner_lower_bound_from_exact_replies": str(guaranteed),
        "synthetic_balanced_corruptions_winner_probability": str(synthetic_probability),
        "any_verified_minimum_probability": str(
            Fraction(sum(accepted.values()), denominator)
        ),
        "sampled_verified_word": verified_samples(
            masses, denominator, weights, p, grade, Random(804)
        ),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
