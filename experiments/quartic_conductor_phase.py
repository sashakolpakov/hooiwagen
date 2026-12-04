"""Exact rational fourth phases and the native prime on their integral lines."""

from itertools import combinations
from math import gcd

from flint import fmpq_poly
from folded_anchor_windows import (
    energy,
    evaluate,
    first_in_ball,
    native_basis,
    native_span,
)


class Cyclotomic:
    def __init__(self, degree):
        if degree < 8 or degree & (degree - 1):
            raise ValueError("Expected a dyadic degree of at least eight")
        self.degree = degree
        self.modulus = fmpq_poly([1] + [0] * (degree - 1) + [1])
        self.one = fmpq_poly([1])

    def multiply(self, left, right):
        return (left * right) % self.modulus

    def divide(self, numerator, denominator):
        if not denominator:
            raise ZeroDivisionError
        common, inverse, _ = denominator.xgcd(self.modulus)
        return self.multiply(numerator, inverse / common[0])

    def conjugate(self, value, exponent):
        coefficients = [0] * self.degree
        for i, coefficient in enumerate(value):
            j = i * exponent % (2 * self.degree)
            coefficients[j % self.degree] += (
                coefficient if j < self.degree else -coefficient
            )
        return fmpq_poly(coefficients)

    def sigma(self, value):
        return self.conjugate(value, 1 + self.degree // 2)

    def gamma(self, value):
        return self.conjugate(value, 1 + self.degree)

    def phase(self, value):
        return self.divide(self.gamma(value), value)

    def fourth(self, a, b, c):
        for origin, left, right in ((a, b, c), (b, c, a), (c, a, b)):
            u, v = left - origin, right - origin
            p = self.multiply(u, self.gamma(u))
            q = self.multiply(v, self.gamma(v))
            det = self.multiply(p, self.sigma(q)) - self.multiply(q, self.sigma(p))
            if not det:
                continue
            cross = self.multiply(u, self.gamma(v)) + self.multiply(v, self.gamma(u))
            s = self.divide(
                self.multiply(cross, self.sigma(q))
                - self.multiply(q, self.sigma(cross)),
                det,
            )
            t = self.divide(
                self.multiply(p, self.sigma(cross))
                - self.multiply(cross, self.sigma(p)),
                det,
            )
            assert self.sigma(s) == s and self.sigma(t) == t
            denominator = self.one - self.multiply(s, t)
            first = self.divide(self.one - s, denominator)
            second = self.divide(self.one - t, denominator)
            candidate = origin + self.multiply(u, first) + self.multiply(v, second)
            assert self.multiply(candidate, self.gamma(candidate)) == self.one
            return candidate
        raise ValueError("Expected three distinct norm-one points")


def price_line(field, phase, p, omega):
    direction = (
        field.one + field.gamma(phase) if phase != -field.one else fmpq_poly([0, 1])
    )
    assert field.phase(direction) == phase
    # native_span adds each generator's translate by i, then saturates over Z.
    generators = []
    for j in range(0, field.degree // 2, 2):
        power = field.multiply(direction, fmpq_poly([0] * j + [1]))
        numerator = power.numer()
        coefficients = [int(numerator[i]) for i in range(field.degree)]
        content = gcd(*coefficients)
        generators.append([x // content for x in coefficients])
    # Modulus one requests the saturated integer line with a vacuous congruence.
    integral = native_span(generators, 1, 0)
    automatic = all(evaluate(row, omega, p) == 0 for row in integral)
    basis = integral if automatic else native_span(generators, p, omega)
    assert len(basis) == field.degree // 2
    low, high = 0, energy(basis[0])
    while low + 1 < high:
        middle = (low + high) // 2
        word, _ = first_in_ball(basis, middle)
        if word is None:
            low = middle
        else:
            high = energy(word)
    word, _ = first_in_ball(basis, high)
    assert energy(word) == high and not evaluate(word, omega, p)
    assert field.phase(fmpq_poly(word)) == phase
    return automatic, high


def replay(p, omega, grade, expected):
    field = Cyclotomic(8)
    distinct = {
        tuple(field.phase(fmpq_poly(row)))
        for row in native_basis(8, p, omega)
        if energy(row) > grade
    }
    seeds = [fmpq_poly(list(key)) for key in sorted(distinct)]
    seed_min = min(price_line(field, value, p, omega)[1] for value in seeds)
    fourths = set()
    for a, b, c in combinations(seeds, 3):
        new = field.fourth(a, b, c)
        assert new == field.fourth(c, a, b)
        if new not in (a, b, c):
            assert field.fourth(new, b, c) == a
        if tuple(new) not in distinct:
            fourths.add(tuple(new))
    prices = [price_line(field, fmpq_poly(list(key)), p, omega) for key in fourths]
    report = (
        len(distinct),
        len(prices),
        sum(automatic for automatic, _ in prices),
        seed_min,
        min(v for _, v in prices),
    )
    assert report == expected, (p, report)
    print(
        f"p={p} seeds, new lines, automatic prime checks, best seed energy, best new energy = {report}"
    )


if __name__ == "__main__":
    replay(17, 3, 3, (5, 10, 6, 5, 245))
    replay(97, 8, 4, (5, 10, 6, 13, 105850))
