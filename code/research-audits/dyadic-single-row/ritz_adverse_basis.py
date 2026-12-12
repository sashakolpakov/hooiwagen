"""Construct and check the same-lattice presentation in ALL_CLASS_RITZ_PRESENTATIONS."""

from itertools import product
from math import isqrt

from sympy import Matrix, ceiling, eye, zeros


def ceil_root(value):
    """An integer upper bound for the square root of a nonnegative rational."""
    n = int(ceiling(value))
    k = isqrt(n)
    return k + (k * k < n)


def orbit_bounds(gram, mark, word, field_degree):
    orbit = [word]
    for _ in range(1, field_degree):
        orbit.append(mark * orbit[-1])
    basis = Matrix.hstack(*orbit)
    inner = basis.T * gram * basis
    return ceil_root(inner.trace()), max(1, ceil_root(inner.inv().trace()))


def adverse_basis(gram, mark, field_degree, cap):
    """Return a unimodular basis matrix in the original coordinates and proof bounds."""
    gram, mark = Matrix(gram), Matrix(mark)
    dimension = gram.rows
    units = eye(dimension)
    assert dimension >= 2 and cap >= 0
    assert mark.T * gram * mark == gram and mark**field_degree == -units

    inverse = gram.inv()
    squared_bound = cap * max(inverse.diagonal())
    coefficient_cap = isqrt(int(squared_bound.p) // int(squared_bound.q))
    base = 2 * coefficient_cap + 2
    digits = Matrix([base**j for j in range(dimension)])
    direction = Matrix([-sum(digits[1:])] + [1] * (dimension-1))
    assert (digits.T * direction)[0] == 0
    first_upper = max(orbit_bounds(gram, mark, units[:, j], field_degree)[0]
                      for j in range(dimension))
    reciprocal_lower = orbit_bounds(gram, mark, direction, field_degree)[1]
    strength = 1 + max(coefficient_cap, (ceil_root(cap) + first_upper) * reciprocal_lower)
    update = strength * direction * digits.T
    first, first_inverse = units + update, units - update
    intermediate_gram = first.T * gram * first
    intermediate_mark = first_inverse * mark * first
    bounds = [orbit_bounds(intermediate_gram, intermediate_mark, units[:, j], field_degree)
              for j in range(dimension)]
    height = max(2, dimension, cap, int(ceiling(intermediate_gram.trace())),
                 int(ceiling(intermediate_gram.inv().trace())),
                 max(u for u, _ in bounds), bounds[0][1])
    shear = 2**64 * height**10
    second = units.copy()
    second[:2, :2] = Matrix([[shear, 2*shear+1], [1, 2]])
    return first * second, height, shear


if __name__ == "__main__":
    from polynomial_ritz_word import polynomial_ritz_word

    n, cap = 4, 8
    mark = zeros(n)
    for j in range(n-1):
        mark[j+1, j] = 1
    mark[0, n-1] = -1
    gram = 3*eye(n) - mark - mark.T
    basis, height, shear = adverse_basis(gram, mark, n, cap)
    inverse = basis.inv()
    new_gram = basis.T * gram * basis
    new_mark = inverse * mark * basis
    assert abs(basis.det()) == 1 and new_mark.T * new_gram * new_mark == new_gram

    radius = ceil_root(cap * max(gram.inv().diagonal()))
    original_energies = []
    for entry in product(range(-radius, radius+1), repeat=n):
        v = Matrix(entry)
        energy = v.dot(gram*v)
        if 0 < energy <= cap:
            assert all(inverse*v)
            original_energies.append(int(energy))
    result = polynomial_ritz_word(new_gram)
    decoded = basis * Matrix(result['word'])
    assert decoded.dot(gram*decoded) == result['energy'] > cap
    print(f"original minimum={min(original_energies)}, words through {cap}={len(original_energies)}, "
          "all have full written support")
    print(f"shear bits={shear.bit_length()}, signed grid radius bits={result['grid_radius'].bit_length()}, "
          f"binary splits={result['split_count']}, retained energy={result['energy']}")
