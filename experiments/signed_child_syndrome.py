#!/usr/bin/env python3
"""Verify rectangular Fourier preparation of additive native child labels.

The source evaluates one selected character by matrix products. The full
frequency grid and grade sphere here are separate, small-instance audits.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import ceil, isqrt, prod
from random import Random

import numpy as np


def physical_words(dimension, cap):
    def visit(digits, left):
        if len(digits) == dimension:
            yield digits
            return
        radius = isqrt(left)
        for digit in range(-radius, radius + 1):
            yield from visit(digits + (digit,), left - digit * digit)

    yield from visit((), cap)


def labels(site, digit, dimension, prime, omega):
    # zeta_8 satisfies t^2=1-t in the selected F9 quotient.
    width = dimension // 4
    a, b = 1, 0
    for _ in range(site // width):
        a, b = b, (a - b) % 3
    trit = digit * (a + (site % width) * b)
    return digit * pow(omega, site, prime) % prime, trit % 3, int(site == 0 and digit < 0)


def options_for_histogram(magnitudes, order):
    count = len(magnitudes)
    by_block = [order[i::count] for i in range(count)]
    return sorted(
        [[(site, sign * magnitude) for site in sites for sign in (-1, 1)]
         for sites, magnitude in zip(by_block, magnitudes)],
        key=len,
    )


def audit_fourier(options, dimension, prime, omega):
    sizes = list(map(len, options))
    physical_count = prod(sizes)
    moduli = np.array([prime, 3, 2])
    frequencies = np.indices(tuple(moduli)).reshape(3, -1).T
    tab = [[labels(site, digit, dimension, prime, omega) for site, digit in alphabet]
           for alphabet in options]
    gauges = [[(-1) ** (j * j + j * i + i // 2) for j in range(size)]
              for i, size in enumerate(sizes)]
    amplitudes = None
    for i, (size, local) in enumerate(zip(sizes, tab)):
        characters = np.exp(2j * np.pi * ((frequencies / moduli) @ np.array(local).T))
        if amplitudes is None:
            amplitudes = characters * gauges[i]
            continue
        prev = sizes[i - 1]
        transfer = np.exp(2j * np.pi * np.outer(np.arange(prev), np.arange(size)) / size)
        amplitudes = (amplitudes @ transfer) * characters * gauges[i]
    spectrum = amplitudes.sum(axis=1).reshape(tuple(moduli))
    native = np.zeros(tuple(moduli), dtype=complex)
    multiplicity = Counter()
    for path in product(*map(range, sizes)):
        raw = sum((np.array(tab[i][u]) for i, u in enumerate(path)), np.zeros(3, dtype=int))
        key = tuple(raw % moduli)
        multiplicity[key] += 1
        exponent = sum(path[i - 1] * path[i] / sizes[i] for i in range(1, len(sizes)))
        native[key] += np.exp(2j * np.pi * exponent) * prod(gauges[i][u] for i, u in enumerate(path))
    # The source evaluates positive exponent characters; fft returns coefficients.
    reconstructed = np.fft.fftn(spectrum) / spectrum.size
    error = float(np.max(np.abs(reconstructed - native)))
    bound = sizes[-1] * physical_count
    max_power = float(np.max(np.abs(spectrum) ** 2))
    assert error < 1e-8 and max_power <= bound + 1e-8
    herald = float(np.sum(np.abs(native) ** 2) / bound)
    assert abs(herald - np.mean(np.abs(spectrum) ** 2) / bound) < 1e-9
    return sizes, len(multiplicity), max(multiplicity.values()), max_power, bound, herald, error


def verify():
    n, p, omega, cap = 8, 881, 767, 7
    assert pow(omega, n, p) == p - 1
    # Fixed grade-seven magnitude types and permutation. No native test yet.
    profiles = [(1,) * 7, (2, 1, 1, 1)]
    order = list(range(n))
    Random(20261204).shuffle(order)
    for profile in profiles:
        outcome = audit_fourier(options_for_histogram(profile, order), n, p, omega)
        print("profile", profile, "sizes,bins,max multiplicity,max power,bound,herald,error",
              *outcome)
    # Post-preparation physical check of the all-permutation mixture at each grade.
    totals, native, by_hash = Counter(), Counter(), Counter()
    ground_probability = Fraction()
    inspected = 0
    for x in physical_words(n, cap):
        inspected += 1
        energy = sum(a * a for a in x)
        totals[energy] += 1
        if not energy:
            continue
        readings = [labels(i, digit, n, p, omega) for i, digit in enumerate(x)]
        if sum(v[0] for v in readings) % p:
            continue
        native[energy] += 1
        trit = sum(v[1] for v in readings) % 3
        by_hash[energy, trit, int(x[0] < 0)] += 1
        if energy == cap:
            ground_probability += Fraction(1, 2 * ceil(n / sum(a != 0 for a in x)))
    assert [native[e] for e in range(1, cap + 1)] == [0] * 6 + [16]
    assert inspected == 12369
    print("grade sizes", [totals[e] for e in range(1, cap + 1)],
          "native", [native[e] for e in range(1, cap + 1)])
    print("ground (grade,trit,negative first digit)", sorted(by_hash.items()))
    print("preherald native mass on grade 7", ground_probability / totals[cap],
          "physical reference words including zero", inspected)
    # Exact combinatorial fourth moment. For two binary words at distance d,
    # random running differences at the d-1 intermediate mismatch sites are independent.
    from math import comb
    length, buckets = 6, 7
    expected = sum(Fraction(comb(length, d), 2 ** length)
                   * (1 if not d else 2 * Fraction(buckets + 1, buckets) ** (d - 1))
                   for d in range(length + 1))
    assert 1 < expected < 2 * Fraction(buckets + 1, buckets) ** (length - 1)
    print("rolling phase full binary 6-site normalized fourth moment", expected)


if __name__ == "__main__":
    verify()
