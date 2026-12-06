"""Compute exact between-block cut widths from a fractional cyclotomic ideal basis.

Uses Python 3 and SymPy. Run this file for mixed degree-16 and degree-32 checks.
"""

from dataclasses import dataclass
from math import lcm, prod

from sympy import Matrix, Rational, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form

from ramified_decode import _bit_reversed_order, _valuation_two


def integral_multiple(basis):
    denominator = lcm(*(int(value.q) for value in basis))
    return (denominator*basis).applyfunc(int), denominator


def rational_hnf(generators):
    """Column HNF of an integer multiple, rescaled to the original lattice."""
    integral, denominator = integral_multiple(generators)
    return hermite_normal_form(integral) / denominator


def shift_matrix(n):
    shift = zeros(n)
    for i in range(n-1):
        shift[i+1, i] = 1
    shift[0, n-1] = -1
    return shift


@dataclass
class BlockProfile:
    residue: int
    stripped_basis: Matrix
    projected_basis: Matrix
    widths: tuple


def block_profile(basis, degree):
    """Return r, a basis of V=(1-zeta)^(-r) I, the first E-block projection,
    and all cut widths, including both endpoints. Columns are lattice vectors.
    """
    basis = Matrix(basis)
    n = basis.rows
    if (n < 2 or n & (n-1) or basis.cols != n or not isinstance(degree, int)
            or degree < 1 or n % degree or any(not x.is_Rational for x in basis)):
        raise ValueError("expected a square dyadic rational basis and a dividing degree")
    index = abs(basis.det(method="domain-ge"))
    if not index:
        raise ValueError("the basis must have full rank")
    shift = shift_matrix(n)
    if any(not x.is_Integer for x in basis.inv()*shift*basis):
        raise ValueError("the columns do not generate a cyclotomic ideal")
    blocks = n // degree
    valuation = _valuation_two(int(index.p)) - _valuation_two(int(index.q))
    residue = valuation % blocks
    stripped = (eye(n) - shift)**(-residue) * basis
    first_block = list(range(0, n, blocks))
    projected = rational_hnf(stripped.extract(first_block, range(n)))

    order = [j + k*blocks for j in _bit_reversed_order(blocks) for k in range(degree)]
    integral, denominator = integral_multiple(stripped.extract(order, range(n)))
    # Scaling all coordinates preserves these indices. A known determinant
    # also permits the modular HNF algorithm on either ordering of the rows.
    determinant = int(index * denominator**n / 2**residue)
    prefix = hermite_normal_form(integral, D=determinant)
    suffix = hermite_normal_form(integral[::-1, :], D=determinant)[::-1, ::-1]
    widths = []
    for i in range(0, n+1, degree):
        # The two supported sublattices use the first i columns of the
        # upper-triangular prefix basis and the last n-i of the suffix basis.
        separated = prod(prefix[j, j] for j in range(i))
        separated *= prod(suffix[j, j] for j in range(i, n))
        width, remainder = divmod(int(separated), determinant)
        assert remainder == 0
        widths.append(width)
    return BlockProfile(residue, stripped, projected, tuple(widths))


def prime_basis(n, p, root, step):
    """The integral lattice (p, X^step-root), with X^step=root in its residue ring."""
    basis = eye(n)
    for j in range(step):
        basis[j, j] = p
    for j in range(step, n):
        basis[j % step, j] = -pow(root, j//step, p)
    return basis


def multiplication_matrix(coeffs):
    column = Matrix(coeffs)
    result = []
    for _ in range(len(coeffs)):
        result.append(column)
        column = (-column[-1:, :]).col_join(column[:-1, :])
    return Matrix.hstack(*result)


def mixed_fixture(n, ramification, exponent):
    d, blocks = 4, n//4
    shift = shift_matrix(n)
    # The positive checks have distinct characteristics. Multiplying their
    # generators gives the intersection. X^(n/8)-7 is irreducible mod 17
    # because 7 has order 16 and the residue degree upstairs equals n/8.
    root = next(x for x in range(2, 193) if pow(x, n, 193) == 192)
    half = n//8
    assert pow(7, 8, 17) == 16
    positive = prime_basis(n, 193, root, 1)
    residual = rational_hnf((17*positive).row_join((shift**half - 7*eye(n))*positive))
    # The inverse of the split prime at b is generated over R by 1 and t/257.
    # Modulo 257, t evaluates to n at b and to zero at all other split slots.
    b = next(x for x in range(2, 257) if pow(x, n, 257) == 256)
    t = multiplication_matrix([pow(b, -i, 257) for i in range(n)])
    residual = rational_hnf(residual.row_join(t*residual / 257))
    extended = (2*eye(n) + shift**blocks)**exponent
    basis = (eye(n) - shift)**ramification * extended * residual
    profile = block_profile(basis, d)
    quotient, residue = divmod(ramification, blocks)
    assert profile.residue == residue

    # Independent local count: at every interior cut the positive split
    # check contributes 193. For the negative split check t/257 has a
    # nonzero residue in every coordinate, and contributes 257. At 17 each
    # pair of adjacent E-blocks is one check; a cut inside a pair contributes
    # 17 and a cut between pairs contributes one. The other factors extend.
    expected = tuple(1 if i in (0, blocks) else 193*257*(17 if i % 2 else 1)
                     for i in range(blocks+1))
    assert profile.widths == expected
    # At the two positive checks the first block projects surjectively.
    # The negative check enlarges its integral projection by index 257.
    expected_projection = Rational(17**exponent, 257) * Rational(2)**quotient
    assert abs(profile.projected_basis.det()) == expected_projection
    print(f"n={n}, d={d}, ramification={ramification}, subfield exponent={exponent}, "
          f"r={residue}, widths={profile.widths}, det(A)={expected_projection}")


if __name__ == "__main__":
    mixed_fixture(16, 5, 24)
    mixed_fixture(32, -11, 37)
