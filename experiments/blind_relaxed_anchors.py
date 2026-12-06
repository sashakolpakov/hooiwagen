"""Select a finite relaxed-carry anchor family from public corner prices.

Run python3 experiments/blind_relaxed_anchors.py. The corner rule and stop at
32 anchors were proposed after exploratory work on this input. All 32 charts
and their misses enter the reported average. None of the measured success
probabilities or true shell vectors are supplied to the selector.
"""

import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from random import Random

from perturbed_carry_readout import centered, dot, exact_shell, verified_samples
from relaxed_scalar_readout import relaxed_raw_price


def corner_words(weights, p, tags, rounded, aux, radius, grade):
    """Return up to four witnesses of the least raw price; four forces rejection."""
    states = {(0, 0): (0, [()])}
    transitions = 0
    for w, tag, counter in zip(weights, tags, rounded):
        layer = {}
        for (used, residue), (cost, words) in states.items():
            bound = isqrt(grade - used)
            for digit in range(-bound, bound + 1):
                transitions += 1
                key = used + digit * digit, (residue + digit * counter) % aux
                price = cost + digit * (w + p * tag)
                if key not in layer or price < layer[key][0]:
                    layer[key] = price, []
                saved_price, saved = layer[key]
                if price == saved_price and len(saved) < 4:
                    saved.extend(word + (digit,) for word in words[: 4 - len(saved)])
        states = layer
    finalists = [
        entry
        for (used, residue), entry in states.items()
        if used == grade and abs(centered(residue, aux)) <= radius
    ]
    best = min(price for price, _ in finalists)
    kept = []
    for price, words in finalists:
        if price == best:
            kept.extend(words[: 4 - len(kept)])
    return kept, transitions


def select_anchors(weights, p, grade, q, aux, rounded, radius, count):
    rng = Random(17)
    corners = tuple(product((0, q - 1), repeat=len(weights)))
    selected = []
    stats = Counter()
    while len(selected) < count:
        if stats["base_tag_trials"] >= 4096:
            raise AssertionError("fixed candidate budget exhausted")
        stats["base_tag_trials"] += 1
        base = tuple(rng.randint(-20, 20) for _ in weights)
        exposed = set()
        for u in corners:
            tags = tuple(b + offset for b, offset in zip(base, u))
            words, visits = corner_words(weights, p, tags, rounded, aux, radius, grade)
            stats["corner_scalar_queries"] += 1
            stats["corner_dp_transitions"] += visits
            exposed.update(words)
        if len(exposed) not in (2, 3):
            continue
        if any(dot(x, weights) % p == 0 for x in exposed):
            continue
        selected.append((base, tuple(sorted(exposed))))
        stats[f"anchors_with_{len(exposed)}_corner_words"] += 1
    return selected, dict(stats)


def all_frequency_masses(values, offsets, q):
    """Exact multidimensional DFT over Z[X]/(X^q-1), with no native labels."""
    n = len(offsets[0])
    size = len(values)
    assert size == q**n
    layer = [[int(residue == scalar % q) for residue in range(q)] for scalar in values]
    for axis in range(n):
        stride = q ** (n - axis - 1)
        output = [None] * size
        for block in range(0, size, q * stride):
            for start in range(block, block + stride):
                rows = [layer[start + slot * stride] for slot in range(q)]
                for freq in range(q):
                    counts = [0] * q
                    for slot, row in enumerate(rows):
                        shift = (slot * freq) % q
                        rotated = row[shift:] + row[:shift]
                        counts = [a + b for a, b in zip(counts, rotated)]
                    output[start + freq * stride] = counts
        layer = output
    denominator = (q - 1) * size**2
    masses = {}
    for v, counts in zip(offsets, layer):
        assert sum(counts) == size
        numerator = q * sum(count * count for count in counts) - size**2
        if numerator:
            masses[tuple(centered(vi, q) for vi in v)] = numerator
    assert sum(masses.values()) == denominator
    return masses, denominator


def certify_coordinate(weights, p, base, q, aux, rounded, radius, grade, ref, index):
    """Cheapest foreign-coordinate competitor relative to ref, over the whole cube."""
    states = {(0, 0): 0}
    steps = 0
    for i, (tag, wi, row, reference_digit) in enumerate(
        zip(base, weights, rounded, ref)
    ):
        layer = {}
        for (used, residue), current in states.items():
            bound = isqrt(grade - used)
            for digit in range(-bound, bound + 1):
                if i == index and digit == reference_digit:
                    continue
                steps += 1
                difference = digit - reference_digit
                # For this word the minimum over independent offset coordinates
                # lies at 0 in a nonnegative direction and q-1 otherwise.
                gap = (wi + p * tag) * difference + p * (q - 1) * min(0, difference)
                key = used + digit * digit, (residue + digit * row) % aux
                price = current + gap
                if key not in layer or price < layer[key]:
                    layer[key] = price
        states = layer
    eligible = [
        gap
        for (used, residue), gap in states.items()
        if used == grade and abs(centered(residue, aux)) <= radius
    ]
    return not eligible or min(eligible) > 0, steps


def direct_fibers(selected, weights, p, grade, q, aux, rounded, radius):
    """Price all physical completions with at most two uncertified coordinates."""
    counts = Counter()
    dimensions = Counter()
    first = None
    for index, (base, words) in enumerate(selected, 1):
        fixed = {}
        for word in words:
            for i in range(len(weights)):
                if i in fixed:
                    continue
                valid, steps = certify_coordinate(
                    weights, p, base, q, aux, rounded, radius, grade, word, i
                )
                counts["coordinate_dp_queries"] += 1
                counts["coordinate_dp_transitions"] += steps
                if valid:
                    fixed[i] = word[i]
        free = [i for i in range(len(weights)) if i not in fixed]
        dimensions[len(free)] += 1
        if len(free) > 2:
            continue
        found = []
        for digits in product(range(-isqrt(grade), isqrt(grade) + 1), repeat=len(free)):
            trial = dict(fixed)
            trial.update(zip(free, digits))
            vector = tuple(trial[i] for i in range(len(weights)))
            counts["free_coordinate_trials"] += 1
            if dot(vector, vector) == grade and dot(vector, weights) % p == 0:
                found.append(vector)
        if found:
            counts["priced_fibers_with_witness"] += 1
            if first is None:
                first = {
                    "selected_anchor_number": index,
                    "base": base,
                    "fixed_digits": fixed,
                    "native_completions": found,
                }
    return {
        "work": dict(counts),
        "free_dimensions": dict(dimensions),
        "first_hit": first,
    }


def replay():
    n, p, omega, e, q, aux = 4, 41, 3, 7, 7, 7
    weights = tuple(centered(pow(omega, i, p), p) for i in range(n))
    rounded = tuple((2 * aux * w + p) // (2 * p) for w in weights)
    radius = 2
    selected, selection = select_anchors(weights, p, e, q, aux, rounded, radius, 32)
    direct = direct_fibers(selected, weights, p, e, q, aux, rounded, radius)
    offsets = list(product(range(q), repeat=n))
    mixture = Counter()
    results = []
    priced = []
    steps = 0
    peak = 0
    for base, _ in selected:
        values = []
        for u in offsets:
            tags = tuple(b + offset for b, offset in zip(base, u))
            raw, visits, width = relaxed_raw_price(
                weights, p, rounded, aux, radius, e, tags
            )
            steps += visits
            peak = max(peak, width)
            values.append(raw // p)
        masses, den = all_frequency_masses(values, offsets, q)
        mixture.update(masses)
        good = sum(
            weight
            for x, weight in masses.items()
            if dot(x, x) == e and dot(x, weights) % p == 0
        )
        results.append(good)
        priced.append(values)
    mixture_den = len(selected) * den
    assert sum(mixture.values()) == mixture_den
    verified = verified_samples(mixture, mixture_den, weights, p, e, Random(109))

    # All checks involving the actual shell begin after selection and readout.
    native = exact_shell(weights, p, e)
    assert all(not exact_shell(weights, p, g) for g in range(1, e))
    native_dots = [[dot(x, u) for x in native] for u in offsets]
    fully_foreign = 0
    for (base, _), values in zip(selected, priced):
        initial = [dot(weights, x) // p + dot(base, x) for x in native]
        if all(
            scalar < min(a + b for a, b in zip(initial, row))
            for scalar, row in zip(values, native_dots)
        ):
            fully_foreign += 1
    uniform = Fraction(len(native), len(offsets))
    # q > 2*sqrt(e), so centered q-ary words cover the entire physical shell.
    physical_shell_size = sum(
        dot(x, x) == e for x in product(range(-isqrt(e), isqrt(e) + 1), repeat=n)
    )
    average = Fraction(sum(results), mixture_den)
    prefixes = {}
    for length in (1, 4, 8, 16, 32):
        prefixes[length] = str(Fraction(sum(results[:length]), length * den) / uniform)
    assert len(selected) == 32 and fully_foreign == 32 and average > uniform
    return {
        "n": n,
        "p": p,
        "omega": omega,
        "grade": e,
        "q": q,
        "auxiliary_modulus": aux,
        "selector_work": selection,
        "public_fixed_digit_fibers": direct,
        "anchors_retained": len(selected),
        "first_base": selected[0][0],
        "last_base": selected[-1][0],
        "full_offset_scalar_queries": len(selected) * len(offsets),
        "scalar_dp_transitions": steps,
        "peak_scalar_states": peak,
        "frequency_transform_residue_additions": len(selected)
        * n
        * q
        * q
        * len(offsets),
        "native_minima": len(native),
        "fully_foreign_charts": fully_foreign,
        "anchors_with_native_mass": sum(g > 0 for g in results),
        "anchors_with_zero_native_mass": sum(g == 0 for g in results),
        "each_anchor_native_mass_numerator": results,
        "per_anchor_denominator": den,
        "any_native_probability": str(average),
        "uniform_word_native_probability": str(uniform),
        "uniform_physical_shell_native_probability": str(
            Fraction(len(native), physical_shell_size)
        ),
        "gain_on_all_selected_anchors": str(average / uniform),
        "prefix_gains": prefixes,
        "verified_mixture_sample": verified,
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
