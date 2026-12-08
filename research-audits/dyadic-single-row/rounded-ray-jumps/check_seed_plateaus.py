"""Verify the degree-four written-incumbent example on the triangular compiler."""

from fractions import Fraction
from math import floor, isqrt

from sympy import Matrix, eye, zeros


def truncate_root(scale, square):
    """Truncate scale * sqrt(square) to an integer, with exact arithmetic."""
    value = Fraction(scale**2 * square)
    magnitude = isqrt(value.numerator // value.denominator)
    return magnitude if scale >= 0 else -magnitude


def triangular_compiler(gram):
    n = gram.rows
    height = max(2, n, *map(abs, gram))
    radius_scale = int(height) ** (n + 2)
    scale = radius_scale ** (5 * n + 10)
    lower, diagonal = gram.inv().LDLdecomposition(hermitian=False)
    matrix = zeros(n, n + 1)
    kernel = [1]
    for i in range(n):
        for j in range(i + 1):
            matrix[i, j] = truncate_root(scale * lower[i, j], diagonal[j, j])
        matrix[i, i + 1] = 1
        kernel.append(-sum(int(matrix[i, j]) * kernel[j] for j in range(i + 1)))
    return matrix, tuple(kernel)


def check():
    n = 4
    mark = zeros(n)
    for j in range(n - 1):
        mark[j + 1, j] = 1
    mark[0, -1] = -1
    written = eye(n) + mark + mark**2
    assert abs(written.det()) == 1
    gram = written.T * written
    assert list(gram.diagonal()) == [3] * n
    matrix, velocity = triangular_compiler(gram)
    assert matrix * Matrix(velocity) == zeros(n, 1)
    fast = matrix[:, -1]
    assert abs(Matrix.hstack(*(mark**i * fast for i in range(n))).det()) == 1
    section = zeros(1, n).col_join(matrix[:, 1:].inv())
    assert matrix * section == eye(n)
    norm = sum(v * v for v in velocity)
    count = 0
    for basis, energy in ((eye(n), 3), (written.inv(), 1)):
        for word in basis.columnspace():
            for sign in (-1, 1):
                point = sign * word
                lift = tuple(map(int, section * point))
                assert (point.T * gram * point)[0] == energy
                seed = Fraction(sum(v * a for v, a in zip(velocity, lift)), norm)
                assert tuple(floor(seed * v + Fraction(1, 2)) for v in velocity) == lift
                # Every slower coordinate stays strictly in its current slab
                # even at BOTH extreme endpoints of the fastest slab.
                ends = sorted(Fraction(2 * lift[-1] + delta, 2 * velocity[-1])
                              for delta in (-1, 1))
                assert ends[0] < seed < ends[1]
                for end in ends:
                    assert all(abs(a - v * end) < Fraction(1, 2)
                               for a, v in zip(lift[:-1], velocity[:-1]))
                    assert abs(lift[-1] - velocity[-1] * end) == Fraction(1, 2)
                count += 1
    print(f"Degree {n}, written incumbent 3, exact minimum 1.")
    print(f"{count} signed seeds checked, both adjacent jumps generate the whole module.")
    print(f"Fastest frequency has {abs(velocity[-1]).bit_length()} bits.")


if __name__ == "__main__":
    check()
