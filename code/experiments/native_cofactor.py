"""Complete exact shortest-shell replay for one native cyclotomic prime ideal.

Run: python3 experiments/native_cofactor.py
Uses only the standard library and the repository's integer determinant code.
This is a finite correctness fixture, not a uniform shortest-vector algorithm.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt
from time import perf_counter
import json

from sunit_probe import canonical, determinant, multiplication_matrix


DEGREE = 64
PRIME = 67073
ROOT = 1266
COFACTOR = 48779777
COFACTOR_ROOT = 27635174
REPRESENTATIVE = tuple(
    {0: -1, 18: -1, 41: -1, 44: 1}.get(index, 0)
    for index in range(DEGREE)
)


def is_prime(number):
    return number >= 2 and all(
        number % divisor for divisor in range(2, isqrt(number) + 1)
    )


def evaluate(coefficients, root, modulus):
    result = 0
    for coefficient in reversed(coefficients):
        result = (result * root + coefficient) % modulus
    return result


def scalar_rotate(coefficients):
    return (-coefficients[-1],) + coefficients[:-1]


def scalar_orbit(coefficients):
    result = set()
    for _ in range(2 * len(coefficients)):
        result.add(coefficients)
        coefficients = scalar_rotate(coefficients)
    return result


def conjugate(coefficients):
    return (coefficients[0],) + tuple(
        -coefficients[-index] for index in range(1, len(coefficients))
    )


def multiply(left, right):
    """Exact multiplication in Z[X]/(X^64+1)."""
    size = len(left)
    result = [0] * size
    for i, first in enumerate(left):
        if not first:
            continue
        for j, second in enumerate(right):
            if second:
                result[(i + j) % size] += first * second * (
                    1 if i + j < size else -1
                )
    return tuple(result)


def nonintegral_dual_minimum():
    """Check every nonintegral coset of the actual coefficient dual.

    I* = Z^64 + (1/p) Z (1,root,...,root^63). Coordinate centering
    minimizes norm within each coset; opposite cosets have equal minima.
    Since p is odd, every centered representative is unique.
    """
    powers = tuple(pow(ROOT, index, PRIME) for index in range(DEGREE))
    best = None
    for multiplier in range(1, (PRIME + 1) // 2):
        numerator = sum(
            ((multiplier * power + PRIME // 2) % PRIME - PRIME // 2) ** 2
            for power in powers
        )
        best = numerator if best is None else min(best, numerator)
    assert best == 16739475683
    result = Fraction(best, PRIME ** 2)
    assert result == Fraction(249571, PRIME) > 1
    return best, result


def mean_absolute_embedding_lower_bound(order=64):
    """Rational lower bound for A = mean_sigma |sigma(f)|.

    Put q=f*bar(f), u=(16-q)/16. The four signed monomials of f give
    0<=sigma(q)<=16, so 0<=sigma(u)<=1. For this interval the binomial
    expansion, with positive omitted coefficients, gives

      sqrt(1-u) >= 1-sum_{j=1}^{m-1} c_j u^j-r_{m-1} u^m,

    where r_{m-1}=sum_{j=m}^infinity c_j=binom(2m-2,m-1)/4^(m-1).
    The normalized trace of a reduced polynomial is its constant term.
    Thus integer ring powers compute all required moments exactly.
    """
    assert order >= 2
    assert sum(abs(value) for value in REPRESENTATIVE) == 4
    q = multiply(REPRESENTATIVE, conjugate(REPRESENTATIVE))
    assert q == conjugate(q) and q[0] == 4
    numerator_u = tuple((16 if index == 0 else 0) - value
                        for index, value in enumerate(q))
    coefficients = []
    coefficient = Fraction(1, 2)
    for index in range(1, order):
        coefficients.append(coefficient)
        coefficient *= Fraction(2 * index - 1, 2 * index + 2)
    tail = Fraction(comb(2 * order - 2, order - 1), 4 ** (order - 1))
    assert all(value > 0 for value in coefficients)
    assert tail == 1 - sum(coefficients)

    lower = Fraction(1)
    power = (1,) + (0,) * (DEGREE - 1)
    for index in range(1, order + 1):
        power = multiply(power, numerator_u)
        moment = Fraction(power[0], 16 ** index)
        assert 0 <= moment <= 1
        lower -= (coefficients[index - 1] if index < order else tail) * moment
    lower *= 4  # sqrt(q)=4*sqrt(1-u)
    assert lower > Fraction(18333, 10000) > 0
    assert 25 * lower ** 2 > 84
    return lower


def constant_positive_shell(weight):
    """All signed weight-`weight` supports with constant coefficient +1.

    Every vector with coefficients in {0,+1,-1} has a scalar rotation of
    this form. For squared norm <=4, the only other nonzero possibility
    is a signed coefficient-two monomial, checked separately below.
    """
    powers = [pow(ROOT, index, PRIME) for index in range(DEGREE)]
    hits = set()
    for positions in combinations(range(1, DEGREE), weight - 1):
        for signs in product((-1, 1), repeat=weight - 1):
            if (1 + sum(sign * powers[index]
                        for index, sign in zip(positions, signs))) % PRIME:
                continue
            coefficients = [0] * DEGREE
            coefficients[0] = 1
            for index, sign in zip(positions, signs):
                coefficients[index] = sign
            hits.add(tuple(coefficients))
    return hits


def main():
    started = perf_counter()
    assert DEGREE & (DEGREE - 1) == 0
    assert 2 ** (DEGREE // 4) <= PRIME < 2 ** (DEGREE // 4 + 1)
    assert PRIME % (2 * DEGREE) == 1
    assert is_prime(PRIME) and is_prime(COFACTOR)
    assert pow(ROOT, DEGREE, PRIME) == PRIME - 1
    assert pow(COFACTOR_ROOT, DEGREE, COFACTOR) == COFACTOR - 1

    shells = {weight: constant_positive_shell(weight)
              for weight in range(1, 5)}
    assert all(not shells[weight] for weight in (1, 2, 3))
    # The signed coefficient-two monomials form one scalar orbit and
    # cannot lie in this odd-prime ideal: their evaluations are nonzero.
    assert all((sign * 2 * pow(ROOT, index, PRIME)) % PRIME
               for index in range(DEGREE) for sign in (-1, 1))

    minima = scalar_orbit(REPRESENTATIVE)
    assert len(minima) == 2 * DEGREE
    assert len(shells[4]) == 4
    assert {canonical(point) for point in shells[4]} == {REPRESENTATIVE}
    assert shells[4] == {point for point in minima if point[0] == 1}

    expected_norm = 2 * PRIME * COFACTOR
    primitive_roots = {
        PRIME: tuple(pow(ROOT, exponent, PRIME)
                     for exponent in range(1, 2 * DEGREE, 2)),
        COFACTOR: tuple(pow(COFACTOR_ROOT, exponent, COFACTOR)
                        for exponent in range(1, 2 * DEGREE, 2)),
    }
    expected_zeros = {PRIME: {ROOT}, COFACTOR: {COFACTOR_ROOT}}
    assert all(len(set(roots)) == DEGREE
               for roots in primitive_roots.values())
    conjugate_zeros = {
        prime: {pow(root, -1, prime) for root in roots}
        for prime, roots in expected_zeros.items()
    }
    for prime, roots in primitive_roots.items():
        assert {root for root in roots
                if evaluate(conjugate(REPRESENTATIVE), root, prime) == 0
                } == conjugate_zeros[prime]
        assert expected_zeros[prime].isdisjoint(conjugate_zeros[prime])

    # Directly replay the determinant and exact prime support for EVERY
    # minimum, rather than relying only on invariance under scalar units.
    for point in minima:
        assert sum(value * value for value in point) == 4
        assert evaluate(point, ROOT, PRIME) == 0
        assert abs(determinant(multiplication_matrix(point))) == expected_norm
        assert sum(point) % 2 == 0  # the ramified prime (1-X) divides it
        for prime, roots in primitive_roots.items():
            zeros = {root for root in roots
                     if evaluate(point, root, prime) == 0}
            assert zeros == expected_zeros[prime]

    # Odd scalar/Galois exponents preserve this parity split. No minimum
    # can be moved into the even child subfield by either operation.
    assert all(sorted(sum(value != 0 for value in point[parity::2])
                      for parity in (0, 1)) == [1, 3]
               for point in minima)

    dual_numerator, dual_nonintegral_minimum = nonintegral_dual_minimum()
    mean_lower = mean_absolute_embedding_lower_bound()
    assert 25 * Fraction(18333, 10000) ** 2 > 84
    # A^2<=mean |sigma(f)|^2=4 by Cauchy--Schwarz. For the pair of
    # actual minima (f,1), the optimized tilt ratio is R=2*sqrt(4-A^2).
    # Bounding its square avoids any numerical square-root comparison.
    ratio_squared_upper = 4 * (4 - mean_lower ** 2)
    assert 0 <= ratio_squared_upper < Fraction(64, 25)

    print(json.dumps({
        "status": "PASS",
        "degree": DEGREE,
        "prime": PRIME,
        "root_of_order_128": ROOT,
        "constant_positive_shell_counts": {
            str(weight): len(points) for weight, points in shells.items()
        },
        "minimum_squared_norm": 4,
        "complete_minimum_count": len(minima),
        "scalar_orbit_count": 1,
        "representative": [[index, value]
                           for index, value in enumerate(REPRESENTATIVE)
                           if value],
        "absolute_norm": expected_norm,
        "norm_factorization": {"2": 1, str(PRIME): 1, str(COFACTOR): 1},
        "prime_ideal_roots": {
            str(prime): sorted(roots)
            for prime, roots in expected_zeros.items()
        },
        "conjugate_prime_ideal_roots": {
            str(prime): sorted(roots)
            for prime, roots in conjugate_zeros.items()
        },
        "common_odd_prime_ideal_support": [],
        "whole_orbit_determinants_checked": len(minima),
        "has_2_and_p_supported_minimum": False,
        "has_even_child_minimum": False,
        "dual": {
            "nonintegral_cosets_checked_up_to_sign": (PRIME - 1) // 2,
            "minimum_centered_numerator": dual_numerator,
            "minimum_nonintegral_squared_norm": str(dual_nonintegral_minimum),
            "minimum_squared_norm": 1,
            "all_minima_are_integral_coefficient_units": True,
            "minimum_count": 2 * DEGREE,
        },
        "mean_absolute_embedding_certificate": {
            "binomial_remainder_order": 64,
            "strict_rational_lower_bound": "18333/10000",
            "exact_lower_bound_bits": {
                "numerator": mean_lower.numerator.bit_length(),
                "denominator": mean_lower.denominator.bit_length(),
            },
            "25_times_mean_squared_strictly_exceeds_84": True,
            "tilt_ratio_definition": "2*sqrt(4-A^2)",
            "tilt_ratio_strict_upper_bound": "8/5",
        },
        "elapsed_seconds": round(perf_counter() - started, 3),
        "scope": "one native ideal: complete primal shell, dual, trace certificate",
    }, indent=2))


if __name__ == "__main__":
    main()
