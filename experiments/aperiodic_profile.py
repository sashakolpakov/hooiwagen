"""Exact ordinary spectral factors and bounded negacyclic alias lifts.

Run: python3 experiments/aperiodic_profile.py
Requires python-flint. Factors are trimmed (nonzero constant and leading
coefficients), with positive constant coefficient. Overall signs and
monomial shifts are omitted. The orientation cap is polynomial in the
NUMERICAL coefficient energy; no uniform QP alias-count bound is claimed.
"""

from collections import defaultdict
from itertools import combinations, product
from math import isqrt, prod
import json
from time import perf_counter

from flint import fmpz_mat, fmpz_poly

import native_cofactor as native


def trim(values):
    values = list(values)
    while len(values) > 1 and values[-1] == 0:
        values.pop()
    return tuple(values)


def ordinary_profile(word):
    return tuple(sum(a * b for a, b in zip(word, word[lag:]))
                 for lag in range(len(word)))


def associate(values):
    values = trim(values)
    return tuple(-value for value in values) if values[-1] < 0 else values


def spectral_factors(profile):
    """Return all trimmed, sign-normalized integer factors and orientation count.

    If A is the Laurent profile, factor Z^d A=P P*. Reciprocal pairs
    permit e+1 allocations; self-reciprocal multiplicities must be even.
    Smyth and Mahler/Parseval give N^3<=E^4 for every valid profile.
    This exact cap also prevents costly enumeration on invalid profiles.
    """
    profile = trim(profile)
    energy, degree = profile[0], len(profile) - 1
    if energy <= 0:
        return set(), 0
    coefficients = [0] * (2 * degree + 1)
    coefficients[degree] = energy
    for lag in range(1, degree + 1):
        coefficients[degree - lag] = coefficients[degree + lag] = profile[lag]
    content, factorization = fmpz_poly(coefficients).factor()
    content = abs(int(content))
    scalar = isqrt(content)
    if scalar * scalar != content:
        return set(), 0
    factors = {associate(tuple(map(int, factor.coeffs()))): int(exponent)
               for factor, exponent in factorization}
    base, pairs, seen = fmpz_poly([scalar]), [], set()
    for factor, exponent in factors.items():
        if factor in seen:
            continue
        reverse = associate(reversed(factor))
        if reverse == factor:
            if exponent % 2:
                return set(), 0
            base *= fmpz_poly(list(factor)) ** (exponent // 2)
        else:
            if factors.get(reverse) != exponent:
                return set(), 0
            pairs.append((fmpz_poly(list(factor)), fmpz_poly(list(reverse)), exponent))
        seen.update((factor, reverse))
    count = prod(exponent + 1 for _, _, exponent in pairs)
    if count ** 3 > energy ** 4:
        return set(), count
    result = set()
    for choices in product(*(range(exponent + 1) for _, _, exponent in pairs)):
        polynomial = base
        for (first, second, exponent), choice in zip(pairs, choices):
            polynomial *= first ** choice * second ** (exponent - choice)
        word = tuple(map(int, polynomial.coeffs()))
        if word[0] < 0:
            word = tuple(-value for value in word)
        if ordinary_profile(word) == profile:
            result.add(word)
    return result, count


def alias_lifts(polarization):
    """All ordinary profiles within the necessary unordered-pair l1 budget.

    a_j-a_(n-j)=h_j; the middle lag is free. This enumerates a superset:
    each returned ordinary profile still needs spectral factorization.
    """
    size = len(polarization)
    middle = size // 2
    energy = polarization[0]
    budget = energy * (energy - 1) // 2
    minimum = [0] * (middle + 1)
    for index in range(middle - 1, 0, -1):
        minimum[index] = minimum[index + 1] + abs(polarization[index])
    profile = [energy] + [0] * (size - 1)

    def visit(index, remaining):
        if index == middle:
            for value in range(-remaining, remaining + 1):
                profile[middle] = value
                yield trim(profile)
            return
        difference = polarization[index]
        for value in range(-remaining, remaining + 1):
            other = value - difference
            cost = abs(value) + abs(other)
            if cost + minimum[index + 1] <= remaining:
                profile[index], profile[size - index] = value, other
                yield from visit(index + 1, remaining - cost)

    if minimum[1] <= budget:
        yield from visit(1, budget)


def galois(word, exponent):
    size = len(word)
    result = [0] * size
    for index, value in enumerate(word):
        quotient, position = divmod(exponent * index, size)
        result[position] += value * (-1 if quotient % 2 else 1)
    return tuple(result)


def small_exhaustion():
    expected = defaultdict(set)
    for degree in range(5):
        for word in product(range(-2, 3), repeat=degree + 1):
            if word[0] > 0 and word[-1] and sum(value * value for value in word) <= 8:
                expected[ordinary_profile(word)].add(word)
    for profile, words in expected.items():
        recovered, count = spectral_factors(profile)
        assert recovered == words and count ** 3 <= profile[0] ** 4
    invalid_checks = 0
    for energy in range(1, 7):
        for first, second in product(range(-2, 3), repeat=2):
            profile = trim((energy, first, second))
            assert spectral_factors(profile)[0] == expected.get(profile, set())
            invalid_checks += 1
    return {"valid_profiles": len(expected),
            "trimmed_words": sum(map(len, expected.values())),
            "additional_profiles": invalid_checks}


def alias_replay():
    size = 8
    witness = (1, 1, 0, 0, 1, 0, 0, 0)
    polarization = native.multiply(witness, native.conjugate(witness))
    assert not spectral_factors(polarization[:size // 2])[0]
    lifts = list(alias_lifts(polarization))
    assert len(lifts) == len(set(lifts)) == 12
    recovered = {word + (0,) * (size - len(word))
                 for profile in lifts for word in spectral_factors(profile)[0]}
    expected = set()
    for positions in combinations(range(1, size), 2):
        for signs in product((-1, 1), repeat=2):
            word = [1] + [0] * (size - 1)
            for position, sign in zip(positions, signs):
                word[position] = sign
            if native.multiply(word, native.conjugate(word)) == polarization:
                expected.add(tuple(word))
    assert recovered == expected and witness in recovered
    return {"degree": size, "energy": 3, "support_span": 4,
            "canonical_lift_has_no_spectral_factor": True,
            "alias_lifts": len(lifts), "all_trimmed_words_recovered": len(recovered)}


def native_replay():
    size, prime, root = native.DEGREE, native.PRIME, native.ROOT
    # Given autocorrelation only: construction never reads REPRESENTATIVE.
    polarization = [4] + [0] * (size - 1)
    for lag, value in ((3, -1), (18, 1), (20, 1), (26, -1)):
        polarization[lag], polarization[size - lag] = value, -value
    polarization = tuple(polarization)
    assert native.evaluate(polarization, root, prime) == 0
    norm_squared = abs(int(fmpz_mat(native.multiplication_matrix(polarization)).det()))
    alias_count = sum(1 for _ in alias_lifts(polarization))
    assert alias_count == 1008
    for chart in range(1, 2 * size, 2):
        transformed = galois(polarization, chart)
        words, orientations = spectral_factors(transformed[:size // 2])
        if not words:
            continue
        recovered = set()
        for word in words:
            padded = word + (0,) * (size - len(word))
            assert native.multiply(padded, native.conjugate(padded)) == transformed
            original = galois(padded, pow(chart, -1, 2 * size))
            if native.evaluate(original, root, prime):
                original = native.conjugate(original)
            assert native.evaluate(original, root, prime) == 0
            assert native.multiply(original, native.conjugate(original)) == polarization
            assert sum(value * value for value in original) == 4
            norm = abs(int(fmpz_mat(native.multiplication_matrix(original)).det()))
            assert norm % prime == 0 and norm * norm == norm_squared
            recovered.add(original)
        assert chart == 3 and all(len(word) - 1 == 14 for word in words)
        return {"degree": size, "prime": prime, "root": root,
                "first_successful_galois_chart": chart, "spectral_factor_span": 14,
                "ordinary_factors": len(words), "orientation_count": orientations,
                "alias_lifts_counted": alias_count,
                "independent_norm_and_residue_checks": len(words),
                "absolute_norm": norm,
                "recovered_words": [[[index, value] for index, value in enumerate(word) if value]
                                    for word in sorted(recovered)]}
    raise AssertionError("No spectral factor in the native Galois charts")


def main():
    started = perf_counter()
    print(json.dumps({"status": "PASS", "small_exhaustion": small_exhaustion(),
                      "near_half_alias": alias_replay(), "native": native_replay(),
                      "elapsed_seconds": round(perf_counter() - started, 4),
                      "scope": "specified profiles and alias lifts; no uniform profile factory"},
                     indent=2))


if __name__ == "__main__":
    main()
