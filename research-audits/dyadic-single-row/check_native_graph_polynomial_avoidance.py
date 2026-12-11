"""Exact full-cap replay in degree four. Requires python-flint for basis reduction."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isqrt

from flint import fmpz_mat


def rotate(word):
    return (-word[-1],) + word[:-1]


def graph_basis(multiplier, modulus):
    degree = len(multiplier)
    unit = (1,) + (0,) * (degree - 1)
    zero = (0,) * degree
    rows = []
    tap = multiplier
    for _ in range(degree):
        rows.append(unit + tap)
        rows.append(zero + tuple(modulus * x for x in unit))
        unit, tap = rotate(unit), rotate(tap)
    reduced = fmpz_mat(rows).lll()
    assert abs(int(reduced.det())) == modulus**degree
    return [tuple(map(int, row)) for row in reduced.tolist()]


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def capped_words(rows, cap):
    size = len(rows)
    orthogonal = []
    lengths = []
    readings = []
    for row in rows:
        reading = [Fraction(dot(row, u), norm) for u, norm in zip(orthogonal, lengths)]
        vector = [x - sum(c * u[i] for c, u in zip(reading, orthogonal))
                  for i, x in enumerate(row)]
        orthogonal.append(vector)
        lengths.append(dot(vector, vector))
        readings.append(reading)
    coefficients = [0] * size

    def visit(i, remaining):
        if i < 0:
            if any(coefficients):
                yield tuple(sum(c * row[j] for c, row in zip(coefficients, rows))
                            for j in range(size))
            return
        center = -sum((readings[j][i] * coefficients[j] for j in range(i + 1, size)),
                      Fraction(0))
        den = center.denominator
        radius = isqrt(int(remaining * den**2 / lengths[i]))
        low = -((radius - center.numerator) // den)
        high = (center.numerator + radius) // den
        for value in range(low, high + 1):
            coefficients[i] = value
            yield from visit(i - 1, remaining - (value - center)**2 * lengths[i])

    yield from visit(size - 1, Fraction(cap))


def gaussian_product(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def main():
    degree, modulus = 4, 2**64
    prefix = (1, 2, 0, 0)
    digest = sha256(b"native-graph-subfield-rows-degree-four").digest()
    multiplier = tuple((a + 4 * int.from_bytes(digest[8*j:8*j+8], "little")) % modulus
                       for j, a in enumerate(prefix))
    rows = graph_basis(multiplier, modulus)
    powers = [multiplier]
    for _ in range(1, degree):
        powers.append(rotate(powers[-1]))

    count = 0
    cap = 2 * degree * modulus
    minimum = cap + 1
    for word in capped_words(rows, cap):
        x, y = word[:degree], word[degree:]
        grade = dot(word, word)
        assert 0 < grade <= cap
        assert all((dot(x, col) - e) % modulus == 0 for col, e in zip(zip(*powers), y))
        assert all(x[i] * y[j] != x[j] * y[i] for i, j in combinations(range(degree), 2))
        assert gaussian_product((x[0], x[2]), (y[1], y[3])) != gaussian_product(
            (x[1], x[3]), (y[0], y[2]))
        count += 1
        minimum = min(minimum, grade)
    assert count > 0
    print("multiplier", multiplier)
    print("nonzero words through cap", count, "squared minimum", minimum)


if __name__ == "__main__":
    main()
