"""Classical checks of the line and scale steps of REFLECTIVE_VECTORS.md."""

from itertools import combinations, product
from math import gcd
from random import Random

from sympy import Matrix, Rational, ZZ, diag, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


def shift(n):
    j = zeros(n)
    j[0, n - 1] = -1
    for k in range(n - 1):
        j[k + 1, k] = 1
    return j


def scramble(d):
    random = Random(84251)
    basis = eye(d)
    for _ in range(3 * d):
        i, j = random.sample(range(d), 2)
        basis[:, i] += random.choice((-2, -1, 1, 2)) * basis[:, j]
    assert basis.det() == 1
    return basis


def integral(matrix):
    return all(value.is_Integer for value in matrix)


def check_line(basis, metric, scalar, point, line, s):
    """Test ordinary reflection, commuting reflection, saturation and scale."""
    d, n = line.shape
    inverse = basis.inv()
    x = inverse * point
    assert integral(x) and gcd(*(int(v) for v in x)) == 1
    energy = point.dot(metric * point)
    ordinary = eye(d) - 2 * point * point.T * metric / energy
    assert integral(inverse * ordinary * basis)
    gram = line.T * metric * line
    projection = line * gram.inv() * line.T * metric
    involution = inverse * (eye(d) - 2 * projection) * basis
    action = inverse * scalar * basis
    hidden_gram = basis.T * metric * basis
    assert all(map(integral, (involution, action, hidden_gram)))
    assert involution * action == action * involution
    assert involution**2 == eye(d) and involution.T * hidden_gram * involution == hidden_gram
    child = inverse * line
    assert integral(child) and (involution + eye(d)) * child == zeros(d, n)
    assert (involution + eye(d)).rank() == d - n
    smith = smith_normal_form(child, domain=ZZ)
    assert all(abs(smith[i, i]) == 1 for i in range(n))
    assert gram.det() / Rational(2) ** (2 * s) == (energy / 2) ** n
    return energy


def even_sum_basis(d):
    basis = eye(d)
    basis[d - 1, d - 1] = 2
    for j in range(d - 1):
        basis[d - 1, j] = -1
    return basis


def glued_example():
    n, d = 8, 16
    scalar = diag(shift(n), shift(n))
    half = Matrix.ones(d, 1) / 2
    generators = (2 * even_sum_basis(d)).row_join(Matrix.ones(d, 1))
    basis = hermite_normal_form(generators) / 2 * scramble(d)
    assert abs(basis.det()) == 1
    inverse = basis.inv()
    assert all(basis[:, j].dot(basis[:, j]) % 2 == 0 for j in range(d))
    # Every word in the other coset has squared length at least 16/4.
    units = eye(d)
    count = 0
    for i, j in combinations(range(d), 2):
        for a, b in product((-1, 1), repeat=2):
            x = inverse * (a * units[:, i] + b * units[:, j])
            assert integral(x) and gcd(*(int(v) for v in x)) == 1
            count += 1
    assert count == 480
    lane = even_sum_basis(n).col_join(zeros(n))
    assert check_line(basis, units, scalar, units[:, 0] - units[:, 1], lane, 1) == 2
    diagonal = eye(n).col_join(eye(n))
    diagonal[:, n - 1] = half
    assert check_line(basis, units, scalar, units[:, 0] + units[:, n], diagonal, 3) == 2
    print("D16+: 480 roots; saturated line determinants 4 and 64")


def variable_scale():
    n, d = 4, 8
    height = 2**140 + 27
    metric = diag(height * eye(n), (height + 1) * eye(n))
    scalar = diag(shift(n), shift(n))
    basis = scramble(d)
    lane = eye(n).col_join(zeros(n))
    units = eye(d)
    assert check_line(basis, metric, scalar, units[:, 0], lane, 2) == height
    assert check_line(basis, metric, scalar, units[:, 0] - units[:, 1], lane, 0) == 2 * height
    print("Content-one Gram: recovered 141-bit and 142-bit energies")


def fractional_line():
    n = 4
    pi = eye(n) - shift(n)
    line = pi.inv().col_join(zeros(n))
    basis = diag(pi.inv(), eye(n)) * scramble(2 * n)
    point = (pi * eye(n)[:, 0]).col_join(zeros(n, 1))
    assert check_line(basis, diag(4 * eye(n), 11 * eye(n)), diag(shift(n), shift(n)), point, line, -1) == 8
    print("Fractional line pi^(-1)R: recovered squared length 8")


if __name__ == "__main__":
    glued_example()
    variable_scale()
    fractional_line()
