"""Exact Gaussian median and carry-index replay. Run with Python 3 and SymPy."""

from itertools import product
from math import gcd, isqrt, prod

from sympy import I, Matrix, diag, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
from sympy.polys.domains import ZZ_I


def gaussian_matrix(real, imag):
    return real.row_join(-imag).col_join(imag.row_join(real))


def product_basis(factors):
    return gaussian_matrix(diag(*(a for a, _ in factors)),
                           diag(*(b for _, b in factors)))


def turn(basis, a, b):
    identity = eye(basis.rows // 2)
    return gaussian_matrix(a * identity, b * identity) * basis


def arms(basis):
    """Integer column HNF in (imag, real) order gives axes and paired lifts."""
    d = basis.rows // 2
    flipped = basis[d:, :].col_join(basis[:d, :])
    hnf = hermite_normal_form(flipped)
    pure = hnf[:d, :d]
    assert hnf[d:, :d] == zeros(d)
    return pure, hnf[d:, d:], hnf[:d, d:]


def exact_index(basis, a, b):
    """Length of T_g/A_g, independently from the original Smith presentation."""
    pure, projected, _ = arms(turn(basis, a, b))
    index = abs(pure.det() / projected.det())
    assert index.is_Integer
    return int(index)


def gaussian_associates(z):
    return {z, -z, (I*z).expand(), (-I*z).expand()}


def as_pair(z):
    return tuple(map(int, z.as_real_imag()))


def norm(z):
    a, b = as_pair(z)
    return a*a + b*b


def choose_associate(z):
    return next(w for w in gaussian_associates(z)
                if as_pair(w)[0] > 0 and as_pair(w)[1] >= 0)


def quotient_data(basis):
    pure, projected, partners = arms(basis)
    M = projected.inv() * pure
    Y = projected.inv() * partners
    assert all(z.is_Integer for z in (*M, *Y))
    assert all(z.is_Integer for z in M.inv() * (Y**2 + eye(M.rows)))
    relations = M.row_join(I*eye(M.rows) - Y)
    smith = smith_normal_form(relations, domain=ZZ_I)
    factors = [choose_associate(smith[j, j]) for j in range(M.rows)]
    assert prod(map(norm, factors)) == abs(M.det())
    return int(abs(M.det())), factors


def gaussian_gcd_norm(z, w):
    common = ZZ_I.gcd(ZZ_I.from_sympy(z), ZZ_I.from_sympy(w))
    return norm(ZZ_I.to_sympy(common))


def annihilator_orientation(a, b, annihilator):
    common = ZZ_I.gcd(ZZ_I.from_sympy(a - b*I), ZZ_I.from_sympy(annihilator))
    return choose_associate(ZZ_I.to_sympy(common)).conjugate()


def check_physical_count():
    """A determinant optimum and a strict cut at the true physical minimum."""
    basis = product_basis([(1, 0), (1, 0), (2, 1)])
    weights = (100, 100, 1)
    minimum = min(w*n for w, n in zip(weights, (1, 1, 5)))
    assert minimum == 5
    H, smith = quotient_data(basis)
    assert H == 5 and smith[1] == 1
    answers = []
    for a, b in [(1, 0), (2, -1)]:
        _, projected, _ = arms(turn(basis, a, b))
        assert projected.is_diagonal()
        scaled_weights = [w*int(projected[j,j])**2 for j, w in enumerate(weights)]
        cap = (a*a+b*b)*minimum-1
        bounds = [isqrt(cap//w) for w in scaled_weights]
        count = sum(sum(w*t*t for w,t in zip(scaled_weights, key)) <= cap
                    for key in product(*(range(-r, r+1) for r in bounds)))
        index = exact_index(basis, a, b)
        print(f'  g=({a},{b})  H_g {index}, carries of Schur grade < {minimum}: {count}')
        answers.append((index, count))
    assert answers == [(5,5), (25,1)]


def replay():
    # The five Gaussian ideals share no Gaussian factor. Only three tracks
    # have a ramified factor 1+i; four have a factor 2+i, to different powers.
    factors = [(1, 0), (2, 1), (1, 3), (-1, 7), (-3, 11)]
    original = product_basis(factors)
    d = len(factors)
    # Physical real GL_d mixes tracks and commutes with every scalar rotation.
    mixing = eye(d)
    mixing[0, :] += mixing[2, :]
    mixing[3, :] -= 2*mixing[4, :]
    mixing.row_swap(0, 4)
    mixing[1, :] += mixing[0, :]
    # Independently scramble the whole ordinary Z-basis, mixing real and
    # imaginary columns. The routines receive only the resulting integer basis.
    chart = eye(2*d)
    for j in range(2*d):
        k = (j+3) % (2*d)
        chart[:, k] += (-1)**j * chart[:, j]
    assert abs(mixing.det()) == abs(chart.det()) == 1
    basis = diag(mixing, mixing) * original * chart
    assert gcd(*map(int, basis)) == 1
    H, smith = quotient_data(basis)
    assert quotient_data(original) == (H, smith)
    central = smith[(d-1)//2]
    g = central.conjugate()
    assert gcd(*as_pair(g)) == 1
    best = exact_index(basis, *as_pair(g))
    assert best < H

    limit = 8
    orientations = [(a, b) for a, b in product(range(-limit, limit+1), repeat=2)
                    if gcd(a, b) == 1]
    costs = {}
    strict_count = 0
    partial = []
    for a, b in orientations:
        measured = exact_index(basis, a, b)
        assert measured == exact_index(original, a, b)
        image_index = prod(gaussian_gcd_norm(a-I*b, z) for z in smith)
        assert measured * image_index**2 == H * (a*a+b*b)**d
        smaller = annihilator_orientation(a, b, smith[-1])
        c, t = as_pair(smaller)
        assert gcd(c,t) == 1
        _, projected_k, _ = arms(turn(basis, a, b))
        _, projected_divisor, _ = arms(turn(basis, c, t))
        assert projected_k == projected_divisor
        original_norm = a*a + b*b
        reduced_norm = norm(smaller)
        assert original_norm % reduced_norm == 0
        if reduced_norm < original_norm:
            strict_count += 1
            if reduced_norm > 1 and a > 0 and b > 0:
                partial.append((original_norm//reduced_norm, (a,b), (c,t)))
        costs[(a, b)] = measured
    winners = {key for key, val in costs.items() if val == min(costs.values())}
    assert min(costs.values()) == best
    assert winners == {as_pair(z) for z in gaussian_associates(g)}
    print(f'ordinary entry gcd 1; initial H = {H}')
    print(f'Gaussian Smith factors {", ".join(map(str,smith))}; oriented median {g}')
    print(f'minimum H_g = {best} (index improvement {H//best}x)')
    print(f'{len(costs)} primitive oriented pairs checked, |a|,|b| <= {limit}')
    print(f'minimizing pairs in the box: {sorted(winners)}')
    for a, b in [(1, 0), (1, -1), (2, -1), as_pair(g), as_pair(central)]:
        print(f'  g=({a},{b})  direct HNF index {costs[a,b]}')
    factor, original_key, smaller_key = max(partial)
    print(f'all {len(costs)} projected HNFs equal the annihilator-divisor HNF; '
          f'{strict_count} multipliers strictly shrink in norm')
    print(f'  k={original_key} -> {smaller_key}, identical projection, '
          f'physical Schur grades multiplied by {factor}')
    print('Separate physical count check, weights (100,100,1):')
    check_physical_count()


if __name__ == '__main__':
    replay()
