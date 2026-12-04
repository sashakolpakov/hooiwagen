"""Fourier readout from a relaxed raw minimum that is foreign at every offset.

Run python3 experiments/relaxed_scalar_readout.py. The scalar transfer uses
one modulus-seven counter. The physical shell and its native subset are used
only for the separately charged exploratory search and independent audit.
"""

import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from random import Random

from perturbed_carry_readout import (
    centered,
    dot,
    outcome_law,
    phase_crosscheck,
    stability_audit,
    verified_samples,
)


def relaxed_raw_price(weights, p, rounded, aux, radius, grade, tags):
    """Minimize a raw integer numerator in each (energy, auxiliary residue)."""
    states = {(0, 0): 0}
    steps = 0
    peak = 1
    for weight, counter_weight, tag in zip(weights, rounded, tags):
        layer = {}
        raw_weight = weight + p * tag
        for (used, residue), cost in states.items():
            bound = isqrt(grade - used)
            for digit in range(-bound, bound + 1):
                key = used + digit**2, (residue + digit * counter_weight) % aux
                value = cost + digit * raw_weight
                if key not in layer or value < layer[key]:
                    layer[key] = value
                steps += 1
        states = layer
        peak = max(peak, len(states))
    raw = min(
        price
        for (used, res), price in states.items()
        if used == grade and abs(centered(res, aux)) <= radius
    )
    return raw, steps, peak


def audit_chart(
    words, native_indices, weights, p, q, offsets, base, slopes, moves, stats
):
    """Screen a proposed chart with the full finite shell available."""
    start = [dot(x, weights) + p * dot(x, base) for x in words]
    winner = min(native_indices, key=start.__getitem__)
    # moves[i][j] is min_u p*(x_i-x_j).u. Positive dominance is valid
    # throughout the box, including its boundary and all discrete ties.
    if any(
        start[i] - start[winner] + moves[i][winner] <= 0
        for i in native_indices
        if i != winner
    ):
        return None
    stats["stable_native_charts"] += 1
    undominated = [
        i
        for i, si in enumerate(start)
        if all(i == j or si - sj + moves[i][j] <= 0 for j, sj in enumerate(start))
    ]
    if len(undominated) == 1:
        stats["single_relaxed_slope_charts"] += 1
        return None
    stats["multiple_relaxed_slope_candidates"] += 1
    stats["offset_tables_priced"] += 1
    stats["candidate_raw_price_entries"] += len(offsets) * len(undominated)
    raw = [min(start[i] + p * row[i] for i in undominated) for row in slopes]
    scalars = [v // p for v in raw]
    native_scores = [start[winner] // p + row[winner] for row in slopes]
    if any(a >= b for a, b in zip(scalars, native_scores)):
        return None
    stats["fully_foreign_multiple_slope_charts"] += 1
    numerators = {}
    size = len(offsets)
    for i in native_indices:
        errors = Counter((v - row[i]) % q for v, row in zip(scalars, slopes))
        numerators[i] = q * sum(n * n for n in errors.values()) - size**2
    den = (q - 1) * size**2
    if numerators[winner] * size <= den:
        return None
    if sum(numerators.values()) * size <= 3 * len(native_indices) * den:
        return None
    return base


def exploratory_selection(words, native_indices, weights, p, q, offsets):
    """Reproduce the finite search for a threefold native-mass gain."""
    moves = [
        [p * (q - 1) * sum(min(0, a - b) for a, b in zip(x, y)) for y in words]
        for x in words
    ]
    slopes = [[dot(u, x) for x in words] for u in offsets]
    rng = Random(17)
    stats = Counter()
    for trial in range(1, 1001):
        base = tuple(rng.randint(-20, 20) for _ in weights)
        result = audit_chart(
            words, native_indices, weights, p, q, offsets, base, slopes, moves, stats
        )
        if result is not None:
            stats["base_tag_trials"] = trial
            stats["precomputed_offset_word_dots"] = len(words) * len(offsets)
            stats["precomputed_pairwise_cube_bounds"] = len(words) ** 2
            return result, dict(stats)
    raise AssertionError("no fixture passed the stated search within the trial cap")


def replay():
    n, p, omega, grade, q, aux = 4, 41, 3, 7, 7, 7
    assert pow(omega, n, p) == p - 1
    w = tuple(centered(pow(omega, i, p), p) for i in range(n))
    rounded = tuple((2 * aux * wi + p) // (2 * p) for wi in w)
    # At grade seven in four dimensions each word has magnitudes 2,1,1,1.
    # For a native word the rounded sum differs from a multiple of aux by
    # at most (1/2)*||x||_1 = 5/2. Its centered integer reading has size <=2.
    radius = 2
    offsets = list(product(range(q), repeat=n))
    # This particular tag was selected using a finite full-shell audit below.
    # Acquisition at the fixed tag uses only a scalar auxiliary residue table.
    base = (19, -19, -2, -13)
    raw_values = []
    work = 0
    peak = 0
    for u in offsets:
        tags = tuple(t + d for t, d in zip(base, u))
        raw, steps, width = relaxed_raw_price(w, p, rounded, aux, radius, grade, tags)
        raw_values.append(raw)
        work += steps
        peak = max(peak, width)
    scalars = [raw // p for raw in raw_values]
    masses, den = outcome_law(offsets, scalars, q)
    sample = verified_samples(masses, den, w, p, grade, Random(109))

    # Independent charged fixture selection and validation.
    capped = list(product(range(-isqrt(grade), isqrt(grade) + 1), repeat=n))
    shell = [x for x in capped if dot(x, x) == grade]
    assert all(sorted(abs(y) for y in x) == [1, 1, 1, 2] for x in shell)
    relaxed = [x for x in shell if abs(centered(dot(rounded, x), aux)) <= radius]
    native = [x for x in shell if dot(w, x) % p == 0]
    assert set(native) < set(relaxed) < set(shell)
    assert all(not any(x) or dot(w, x) % p or dot(x, x) >= grade for x in capped)
    native_indices = [relaxed.index(x) for x in native]
    selected, selection_work = exploratory_selection(
        relaxed, native_indices, w, p, q, offsets
    )
    assert selected == base
    winner, intercept, margin = stability_audit(native, w, p, base, q)
    native_carries = [intercept + dot(u, winner) for u in offsets]
    assert all(v < c for v, c in zip(scalars, native_carries))
    start = [dot(w, x) + p * dot(base, x) for x in relaxed]
    minimizers = set()
    for u, price in zip(offsets, raw_values):
        values = [a + p * dot(u, x) for a, x in zip(start, relaxed)]
        assert min(values) == price
        minimizers.update(x for x, val in zip(relaxed, values) if val == price)
    assert set(native).isdisjoint(minimizers)
    errors = [v - c for v, c in zip(scalars, native_carries)]
    winner_probability = Fraction(masses[winner], den)
    any_probability = Fraction(sum(masses.get(x, 0) for x in native), den)
    uniform = Fraction(len(native), q**n)
    assert winner_probability == phase_crosscheck(errors, q)
    assert winner_probability > Fraction(1, q**n) and any_probability > 3 * uniform
    return {
        "n": n,
        "p": p,
        "omega": omega,
        "grade": grade,
        "readout_q": q,
        "auxiliary_modulus": aux,
        "rounded_row": rounded,
        "band_radius": radius,
        "selected_base_tags": base,
        "exploratory_search_using_shell": selection_work,
        "shell_words": len(shell),
        "relaxed_words": len(relaxed),
        "native_minima": len(native),
        "stable_native_winner": winner,
        "native_winner_margin_over_cube": margin,
        "offsets": len(offsets),
        "distinct_foreign_raw_minimizers": len(minimizers),
        "exact_integer_carry_replies": sum(v == 0 for v in errors),
        "correct_replies_mod_q": sum(v % q == 0 for v in errors),
        "smallest_native_minus_reported_carry": min(-v for v in errors),
        "scalar_dp_transitions": work,
        "scalar_dp_peak_states": peak,
        "winner_probability": str(winner_probability),
        "uniform_winner_probability": str(Fraction(1, q**n)),
        "any_native_probability": str(any_probability),
        "uniform_native_probability": str(uniform),
        "native_gain": str(any_probability / uniform),
        "verified_sample": sample,
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
