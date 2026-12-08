"""Integer certificate for the radius 5/4 in shifted real ideal decoding."""

from fractions import Fraction
from math import factorial, prod


def verify_hermite_bound():
    degree = 256
    ratio = Fraction(999, 1000)
    radius = Fraction(5, 4)
    e_upper = Fraction(27183, 10000)
    partial = sum(Fraction(1, factorial(j)) for j in range(12))
    assert partial + Fraction(13, 12 * factorial(12)) < e_upper

    base = 2 * e_upper * radius**2 / (degree * ratio * (1 + ratio))
    prefactor = 1 - ratio**2
    power = degree * (degree + 1)
    factorials = prod(factorial(j) for j in range(degree + 1))
    left = base.numerator**power * prefactor.denominator**(degree + 1) * factorials**2
    right = base.denominator**power * prefactor.numerator**(degree + 1)
    assert left < right
    return left.bit_length(), right.bit_length()


def check_shifted_example():
    # Each omitted nonzero coefficient would already contribute at least two.
    # The cap forces a_0 in {-1,0,1} and a_1 in {0,1}.
    return [
        (a0, a1, a0**2 + 2 * (a1 - Fraction(1, 2))**2)
        for a0 in (-1, 0, 1)
        for a1 in (0, 1)
        if a0**2 + 2 * (a1 - Fraction(1, 2))**2 <= Fraction(25, 16)
    ]


if __name__ == "__main__":
    bit_lengths = verify_hermite_bound()
    points = check_shifted_example()
    assert len(points) == 6
    assert sum(distance > 1 for _, _, distance in points) == 4
    print(f"Certified strict inequality with integer bit lengths {bit_lengths}.")
    print(f"Shifted list has {len(points)} points, four at squared distance 3/2.")
