"""Select low graph energies by exact moments, then follow a signed prefix."""

from fractions import Fraction
from itertools import product
from math import ceil, floor, isqrt

from sympy import Matrix, Poly, Rational, symbols

from graph_energy_annihilator import EnergyMoments, H, Q, T, signed_center


def negative_vector(matrix):
    """An exact negative witness for a rational symmetric form, or None."""
    for i in range(matrix.rows):
        if matrix[i, i] < 0:
            return Matrix.eye(matrix.rows)[:, i]
    for i in range(matrix.rows):
        if matrix[i, i] <= 0:
            continue
        other = [j for j in range(matrix.rows) if j != i]
        column = matrix.extract(other, [i])
        smaller = matrix.extract(other, other) - column * column.T / matrix[i, i]
        result = negative_vector(smaller)
        if result is None:
            return None
        witness = Matrix.zeros(matrix.rows, 1)
        for j, coefficient in zip(other, result):
            witness[j] = coefficient
        witness[i] = -(column.T * result)[0] / matrix[i, i]
        return witness
    for i in range(matrix.rows):
        for j in range(i):
            if matrix[i, j]:
                witness = Matrix.zeros(matrix.rows, 1)
                witness[i] = 1
                witness[j] = -1 if matrix[i, j] > 0 else 1
                return witness
    return None


def nearby_integers(poly, lower, upper):
    result = set()
    for (left, right), _ in poly.intervals(eps=Rational(1, 4)):
        first = max(lower, floor(left) - 1)
        last = min(upper, ceil(right) + 1)
        result.update(range(first, last + 1))
    return result


def all_strictly_positive(poly, lower, upper):
    if lower > upper:
        return True
    if poly.is_zero:
        return False
    # Away from the isolating intervals the sign is constant.
    boundaries = sorted(nearby_integers(poly, lower, upper) | {lower, upper})
    tests = set(boundaries)
    tests.update(a + 1 for a, b in zip(boundaries, boundaries[1:]) if a + 1 < b)
    return all(poly.eval(t) > 0 for t in tests)


def run():
    variable = symbols("energy")
    root = EnergyMoments()
    for degree in range(12):
        grams = [Matrix(degree + 1, degree + 1, lambda i, j: root.moment(i+j+h))
                 for h in range(3)]
        pivots = list(grams[0].rref()[1])
        gram, shift, square = (g.extract(pivots, pivots) for g in grams)
        powers = Matrix([variable**i for i in pivots])
        inverse = gram.inv()
        exclusion = Poly(4 * (powers.T * inverse * powers)[0] - 1, variable)
        spectrum = (inverse * shift).charpoly(variable).as_poly()
        candidates = sorted(nearby_integers(spectrum, 1, T))
        for e in candidates:
            signed_form = square - 2 * e * shift + (e*e - 1) * gram
            witness = negative_vector(signed_form)
            if witness is None or not all_strictly_positive(exclusion, 1, e-1):
                continue
            assert (witness.T * signed_form * witness)[0] < 0
            polynomial = Poly((1-(variable-e)**2) * (witness.T*powers)[0]**2, variable)
            coefficients = list(map(Fraction, reversed(polynomial.all_coeffs())))
            def price(prefix):
                oracle = root if not prefix else EnergyMoments(prefix)
                return sum(c * oracle.moment(i) for i, c in enumerate(coefficients) if c)
            prefix = []
            current = price(())
            assert current > 0
            cuts = 0
            for _ in H:
                lo, hi = -2*isqrt((T+1)//2), 2*isqrt((T+1)//2)
                while lo < hi:
                    middle = (lo + hi)//2
                    left = price(tuple(prefix + [(lo, middle)]))
                    if left > 0:
                        hi = middle
                        current = left
                    else:
                        lo = middle + 1
                        current -= left
                        cuts += 1
                prefix.append((lo, lo))
            word = tuple(lo for lo, _ in prefix)
            errors = tuple(signed_center(sum(c*x for c, x in zip(row, word))) for row in H)
            assert any(word) and sum(x*x for x in word + errors) == e
            print(f"degree {degree}, moment order {2*degree+2}, {len(candidates)} candidate "
                  f"integers from compressed spectrum, certified empty 1..{e-1}, "
                  f"witness {word + errors}, energy {e}, nonpositive left branches {cuts}")
            # Original graph verification occurs after the certificates and extraction.
            scan = range(-isqrt(T), isqrt(T)+1)
            actual = min(sum(x*x for x in word) + sum(signed_center(sum(c*x for c,x in zip(row,word)))**2
                         for row in H) for word in product(scan, repeat=len(H)) if any(word))
            assert actual == e
            return
    raise AssertionError("degree budget exhausted")


if __name__ == "__main__":
    run()
