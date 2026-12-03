"""Certified native SVP search on a specified range of energies.

Run python3 experiments/fourier_shell_selection.py (requires python-flint).
The selector uses arithmetic-progression Fourier samples and physical prefix
search. The small-fixture reference enumerates signed supports afterwards.
"""

import argparse
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, permutations, product
import json
from math import isqrt

from flint import acb, arb, arb_mat, ctx, fmpz

if __package__:
    from .gaussian_terminal import gaussian_target, price
else:
    from gaussian_terminal import gaussian_target, price


@dataclass(frozen=True)
class Instance:
    degree: int
    prime: int
    root: int
    step: int
    energy_cap: int
    length: int


CASES = {
    "n8": Instance(8, 337, 191, 248, 6, 32),
    "n16": Instance(16, 257, 136, 3, 3, 32),
}


class MorePrecisionNeeded(Exception):
    pass


class FourierSuffixes:
    """Real Fourier sums for all suffixes, remaining energies and AP frequencies."""

    def __init__(self, case):
        n, p, step = case.degree, case.prime, case.step
        if n < 1 or n & (n - 1) or not fmpz(p).is_prime() or p == 2:
            raise ValueError("expected a positive dyadic degree and an odd prime")
        if pow(case.root, n, p) != p - 1 or step % p == 0:
            raise ValueError("expected a root of order 2n and a nonzero AP step")
        if case.energy_cap < 1 or not 1 <= case.length <= p:
            raise ValueError("invalid energy cap or AP length")
        self.case = case
        self.axes = [pow(case.root, i, p) for i in range(n)]

        @lru_cache(maxsize=None)
        def cosine(residue):
            return (arb(2 * residue) / p).cos_pi()

        self.cosine = cosine
        cap, length = case.energy_cap, case.length
        self.values = [
            [[arb(0) for _ in range(length)] for _ in range(cap + 1)]
            for _ in range(n + 1)
        ]
        self.values[n][0] = [arb(1) for _ in range(length)]
        self.transitions = 0
        for i in reversed(range(n)):
            following = self.values[i + 1]
            for energy in range(cap + 1):
                current = following[energy][:]
                for digit in range(1, isqrt(energy) + 1):
                    phase = step * digit * self.axes[i] % p
                    previous = following[energy - digit * digit]
                    for frequency in range(length):
                        current[frequency] += (
                            2 * cosine(frequency * phase % p) * previous[frequency]
                        )
                    self.transitions += length
                self.values[i][energy] = current


def fit_filter(frequencies, rounding_bits=20):
    """Fit a real filter by a ridge solve and enforce exact integer normalization."""
    length = len(frequencies)
    ridge = arb(1) / 64
    gram = arb_mat([
        [frequencies[abs(j - k)] + (ridge if j == k else 0)
         for k in range(length)]
        for j in range(length)
    ])
    try:
        solution = gram.solve(arb_mat([[arb(1)] for _ in range(length)]))
    except (ValueError, ZeroDivisionError) as exc:
        raise MorePrecisionNeeded from exc
    scale = sum((solution[j, 0] for j in range(length)), arb(0))
    if not scale.is_finite() or not scale > 0:
        raise MorePrecisionNeeded
    denominator = 1 << rounding_bits
    numerators = []
    for j in range(length):
        coefficient = denominator * solution[j, 0] / scale
        if not coefficient.is_finite():
            raise MorePrecisionNeeded
        midpoint = coefficient.mid().fmpq()
        numerators.append(int((2 * midpoint.p + midpoint.q) // (2 * midpoint.q)))
    numerators[0] += denominator - sum(numerators)
    return numerators, denominator


class ShellSearch:
    """A native completion contributes exactly one to its prefix mass."""

    def __init__(self, suffixes, energy):
        self.suffixes = suffixes
        self.energy = energy
        self.numerators, self.denominator = fit_filter(suffixes.values[0][energy])
        self.correlations = [
            sum(a * b for a, b in zip(self.numerators, self.numerators[j:]))
            for j in range(len(self.numerators))
        ]
        self.words = []
        self.mass_checks = 0
        self.retained = [0] * (suffixes.case.degree + 1)
        self.leaf_checks = 0
        self.root_mass = self.mass(0, energy, 0)

    def mass(self, depth, remaining, residue):
        suffixes = self.suffixes
        case = suffixes.case
        row = suffixes.values[depth][remaining]
        phase = case.step * residue % case.prime
        total = self.correlations[0] * row[0]
        for j in range(1, len(row)):
            total += (2 * self.correlations[j] *
                      suffixes.cosine(j * phase % case.prime) * row[j])
        result = total / (self.denominator * self.denominator)
        if not result.is_finite() or not result.rad() < arb(1) / 8:
            raise MorePrecisionNeeded
        self.mass_checks += 1
        return result

    def run(self):
        case = self.suffixes.case
        # A positive native shell is a union of free signed rotation orbits.
        if self.root_mass.upper() < 2 * case.degree:
            return
        pending = [((), self.energy, 0, self.root_mass)]
        while pending:
            prefix, remaining, residue, mass = pending.pop()
            if mass.upper() < 1:
                continue
            depth = len(prefix)
            self.retained[depth] += 1
            if remaining == 0 or depth == case.degree:
                self.leaf_checks += 1
                if remaining == 0 and residue == 0:
                    self.words.append(prefix + (0,) * (case.degree - depth))
                continue
            axis = self.suffixes.axes[depth]
            limit = isqrt(remaining)
            # Reverse insertion gives lexicographic depth-first traversal.
            for digit in range(limit, -limit - 1, -1):
                energy = remaining - digit * digit
                label = (residue + axis * digit) % case.prime
                child_mass = self.mass(depth + 1, energy, label)
                pending.append((prefix + (digit,), energy, label, child_mass))


def select(case, precision=128):
    """Return the first occupied shell and all its words, or exhaust the cap."""
    if precision < 2:
        raise ValueError("precision must be at least two bits")
    while True:
        with ctx.workprec(precision):
            try:
                data = FourierSuffixes(case)
                shells = []
                for energy in range(1, case.energy_cap + 1):
                    search = ShellSearch(data, energy)
                    search.run()
                    shells.append(search)
                    if search.words:
                        break
                return precision, data.transitions, shells
            except MorePrecisionNeeded:
                precision *= 2


def square_shapes(energy, slots, lower=1):
    """Nondecreasing positive magnitudes with the given energy."""
    if energy == 0:
        yield ()
    elif slots:
        for digit in range(lower, isqrt(energy) + 1):
            for rest in square_shapes(energy - digit * digit, slots - 1, digit):
                yield (digit,) + rest


def reference(case, energy):
    """Independent enumeration by support, magnitudes and signs."""
    histogram = Counter()
    words = set()
    for shape in square_shapes(energy, case.degree):
        orders = sorted(set(permutations(shape)))
        for locations in combinations(range(case.degree), len(shape)):
            for magnitudes in orders:
                for signs in product((-1, 1), repeat=len(shape)):
                    signed = tuple(a * b for a, b in zip(magnitudes, signs))
                    label = sum(a * pow(case.root, i, case.prime)
                                for a, i in zip(signed, locations)) % case.prime
                    histogram[label] += 1
                    if label == 0:
                        word = [0] * case.degree
                        for i, a in zip(locations, signed):
                            word[i] = a
                        words.add(tuple(word))
    return histogram, words


def replay(case):
    precision, transitions, shells = select(case)
    records = []
    with ctx.workprec(precision):
        for search in shells:
            histogram, expected = reference(case, search.energy)
            if set(search.words) != expected or len(search.words) != len(expected):
                raise AssertionError("the prefix search and signed-support enumeration differ")
            # Check Z from the squared complex filter, without the suffix recurrence.
            direct = arb(0)
            for label, count in histogram.items():
                phase = (acb(2 * (case.step * label % case.prime)) / case.prime).exp_pi_i()
                amplitude = acb(0)
                for coefficient in reversed(search.numerators):
                    amplitude = amplitude * phase + coefficient
                direct += count * abs(amplitude / search.denominator) ** 2
            if not direct.overlaps(search.root_mass):
                raise AssertionError("independent enclosure of Z disagrees")
            if max(search.retained) * 3 > 4 * search.root_mass.upper():
                raise AssertionError("retained-prefix mass budget exceeded")
            records.append({
                "energy": search.energy,
                "ambient_words": sum(histogram.values()),
                "native_words": len(expected),
                "certified_Z": search.root_mass.str(12),
                "mass_checks": search.mass_checks,
                "retained_prefixes": sum(search.retained),
                "leaf_checks": search.leaf_checks,
            })
    if not shells[-1].words or shells[-1].energy != case.energy_cap:
        raise AssertionError("fixture minimum not recovered")
    witness = shells[-1].words[0]
    gauge, target = gaussian_target(case.prime, case.root, witness)
    fiber_energy, even, odd = price(case.degree // 2, gauge, target, nonzero=True)
    lift = tuple(digit for pair in zip(even, odd) for digit in pair)
    if fiber_energy != shells[-1].energy or lift not in set(shells[-1].words):
        raise AssertionError("the Gaussian fiber did not return a verified minimum")
    return {
        "degree": case.degree, "prime": case.prime, "root": case.root,
        "step": case.step, "AP_length": case.length, "Arb_bits": precision,
        "suffix_digit_frequency_updates": transitions,
        "shells": records, "witness": list(witness),
        "gauge": gauge, "gaussian_target": list(target), "fiber_energy": fiber_energy,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("all", *CASES), default="all")
    options = parser.parse_args()
    for name, case in CASES.items():
        if options.case in ("all", name):
            print(json.dumps(replay(case)))
