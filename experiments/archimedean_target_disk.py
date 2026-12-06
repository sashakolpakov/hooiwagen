"""Decide one rational disk of the exceptional embedding, at a fixed energy cap."""

from fractions import Fraction
from math import isqrt, lcm
import json

from flint import arb, ctx, fmpq, fmpz_mat

from archimedean_conductor_shear import (
    NearestPlane, construct, dot, multiply, native_ball, small_at_other_places,
)


def ball(value):
    return arb(fmpq(value.numerator, value.denominator))


def integral_approximation(value):
    digit = int((value.mid() + arb(1) / 2).floor().unique_fmpz())
    if not abs(value - digit) < 1:
        raise ArithmeticError("insufficient precision for rounding")
    return digit


def disk_contains(z, place, center, radius):
    """Decide the closed inequality, including algebraic equality."""
    m = len(z)
    real, imag = center
    difference = list(z)
    difference[0] -= real
    difference[m // 2] -= imag if place % 4 == 1 else -imag
    conjugate = [difference[0], *[-c for c in difference[:0:-1]]]
    comparison = multiply(difference, conjugate)
    comparison[0] -= radius**2
    if not any(comparison):
        return True
    denominator = lcm(*(x.denominator for x in comparison))
    coefficients = [int(x * denominator) for x in comparison]
    height = sum(map(abs, coefficients)).bit_length()
    precision = height + m.bit_length() + 48
    while True:
        with ctx.workprec(precision):
            value = sum(c * (arb(place * i) / m).cos_pi() for i, c in enumerate(coefficients))
            if value < 0:
                return True
            if value > 0:
                return False
        precision *= 2


class DiskDecoder:
    def __init__(self, point_decoder, place):
        self.point = point_decoder
        self.m = m = len(point_decoder.w)
        if m < 4 or not (1 <= place < m and place % 2):
            raise ValueError("expected one of the complex places in half-degree at least four")
        if not small_at_other_places(point_decoder.w, place, 2):
            raise ValueError("the supplied shear is not small at the other places")
        self.place = place
        self.scale = scale = 1 << (m * (m + 6 + point_decoder.bound.bit_length()))
        with ctx.workprec(scale.bit_length() + 2 * m.bit_length() + 48):
            self.axes = []
            for i in range(m):
                sine, cosine = (arb(place * i) / m).sin_cos_pi()
                self.axes.append([integral_approximation(scale * cosine),
                                  integral_approximation(scale * sine)])
        product = fmpz_mat([[int(i == j) for j in range(m)] + self.axes[i] for i in range(m)])
        p, theta = point_decoder.p, point_decoder.omega**2
        basis = [[p] + [0] * (m - 1)]
        for i in range(1, m):
            basis.append([-pow(theta, i, p)] + [int(i == j) for j in range(1, m)])
        self.plane = NearestPlane(fmpz_mat(basis) * product)
        error_bound = 3 * (1 + 3 * m) * (isqrt(point_decoder.bound) + 1) + 1
        if min(self.plane.lengths) <= 4 * error_bound**2:
            raise ArithmeticError("target graph fails the decoding-radius certificate")

    def decode(self, real, imag):
        real, imag = Fraction(real), Fraction(imag)
        m, scale = self.m, self.scale
        denominator = 256 * m**2 * scale
        precision = denominator.bit_length() + 4 * m.bit_length() + 64
        precision += max(abs(real.numerator).bit_length(), abs(imag.numerator).bit_length())
        with ctx.workprec(precision):
            projected = []
            for i in range(m):
                sine, cosine = (arb(self.place * i) / m).sin_cos_pi()
                coord = (2 * denominator) * (ball(real) * cosine + ball(imag) * sine) / m
                projected.append(Fraction(integral_approximation(coord), denominator))
        target = projected + [dot(projected, column) for column in zip(*self.axes)]
        residual = self.plane.residual(target)
        recovered = [target[i] - residual[i] for i in range(m)]
        assert all(x.denominator == 1 for x in recovered)
        z = list(map(int, recovered))
        if not disk_contains(z, self.place, (real, imag), Fraction(1, scale)):
            return None
        result = self.point.decode(z)
        if result["status"] in ("unique bounded word", "zero only"):
            return tuple(result["word"])
        return None


def rounded_embedding(z, place, denominator):
    m = len(z)
    with ctx.workprec(denominator.bit_length() + max(abs(v).bit_length() for v in z) +
                      4 * m.bit_length() + 64):
        real, imag = arb(0), arb(0)
        for i, c in enumerate(z):
            sine, cosine = (arb(place * i) / m).sin_cos_pi()
            real += c * cosine
            imag += c * sine
        return tuple(Fraction(integral_approximation(v * denominator), denominator)
                     for v in (real, imag))


def replay(n, p, omega, place, bound):
    point, _ = construct(n, p, omega, bound, place)
    oracle = DiskDecoder(point, place)
    count = 0
    for word in native_ball(n, p, omega, bound):
        z = [a + wb for a, wb in zip(word[::2], multiply(point.w, word[1::2]))]
        center = rounded_embedding(z, place, 8 * oracle.scale)
        assert oracle.decode(*center) == tuple(word)
        assert oracle.decode(center[0] + Fraction(4, oracle.scale), center[1]) is None
        count += 1
    radius = Fraction(1, oracle.scale)
    assert oracle.decode(radius, 0) == (0,) * n
    assert oracle.decode(0, radius) == (0,) * n
    assert oracle.decode(0, radius + radius**2) is None
    assert oracle.decode(p, 0) is None
    return dict(n=n, prime=p, place=place, positive_disks=count, shifted_empty_disks=count,
                boundary_tests=3, empty_fiber_disks=1, radius_denominator_bits=oracle.scale.bit_length())


if __name__ == "__main__":
    print(json.dumps([replay(8, 97, 8, 1, 4), replay(16, 97, 19, 3, 3)], indent=2))
