"""Exact rank-18 rational certificate for the dyadic generator ratio.

Run python3 -B experiments/reciprocal_ratio_stencil.py. The interval products
use only integers. The printed logarithm is an optional display value.
"""

from fractions import Fraction
from math import factorial, log, prod


def certify():
    dimension = 18
    degree = dimension - 1
    subdivisions = 64
    cells = 2 * dimension * subdivisions
    indices = [(2 * index + 1) * subdivisions for index in range(dimension)]
    vandermonde = prod(
        right - left for index, right in enumerate(indices) for left in indices[:index]
    )
    squared_bounds = []
    for cell in range(cells):
        distances = [
            max(abs(cell - node), abs(cell + 1 - node)) for node in indices
        ]
        all_factors = prod(distances)
        squared_bounds.append(sum((all_factors // item) ** 2 for item in distances))

    # Bound e by the partial series through 5 and a geometric tail from 6!.
    e_upper = Fraction(68, 25)
    partial = sum(Fraction(1, factorial(j)) for j in range(6))
    assert partial + Fraction(7, 6 * factorial(6)) < e_upper
    margin = Fraction(101, 100)
    assert (2 * cells) % dimension == 0
    left = (
        e_upper.numerator ** (2 * cells * degree)
        * prod(squared_bounds)
        * margin.numerator ** (2 * cells)
    )
    right = (
        e_upper.denominator ** (2 * cells * degree)
        * (2 * cells) ** (cells * degree)
        * vandermonde ** ((2 * cells) // dimension)
        * margin.denominator ** (2 * cells)
    )
    assert left < right
    display = (
        degree - degree * log(2 * cells) / 2
        - log(vandermonde) / dimension
        + sum(map(log, squared_bounds)) / (2 * cells)
    )
    print(f"rank={dimension} degree={degree} rational cells={cells}")
    print(f"integer certificate: {left.bit_length()} bits < {right.bit_length()} bits")
    print(f"gate < -log(101/100); cell upper bound using log(e)=1: {display:.9f}")


if __name__ == "__main__":
    certify()
