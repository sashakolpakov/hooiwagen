"""Finite tests of the centered dual moment identities and shell reconstruction.

Run with Python, SymPy and mpmath. Only exact D4 shell moments enter the
decoder. The independent one-dimensional Gaussian check uses truncated sums.
"""

from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import prod

import mpmath as mp
import sympy as sp


def monomials(dimension, low_degree, high_degree):
    for degree in range(low_degree, high_degree + 1):
        for indices in combinations_with_replacement(range(dimension), degree):
            yield tuple(indices.count(i) for i in range(dimension))


def add(*multiindices):
    return tuple(map(sum, zip(*multiindices)))


def evaluate(powers, x):
    return prod(value**degree for value, degree in zip(x, powers))


def integral_roots(dimension):
    for i, j in combinations(range(dimension), 2):
        for a, b in product((-1, 1), repeat=2):
            root = [0] * dimension
            root[i], root[j] = a, b
            yield tuple(root)


def recover_from_moments(moment, dimension, squared_norm, separator):
    # The graded list starts with the linear monomials in coordinate order.
    features = list(monomials(dimension, 1, 2 * squared_norm))
    linear = features[:dimension]
    gram = sp.Matrix([[moment(add(a, b)) for b in features] for a in features])
    _, pivots = gram.rref()
    assert pivots[:dimension] == tuple(range(dimension))
    basis = [features[i] for i in pivots]
    minor = gram.extract(pivots, pivots)
    weighted = sp.Matrix([
        [sum(c * moment(add(a, b, u)) for c, u in zip(separator, linear))
         for b in basis] for a in basis
    ])
    directions = (weighted * minor.inv()).eigenvects()
    roots = set()
    for eigenvalue, multiplicity, eigenspace in directions:
        assert multiplicity == len(eigenspace) == 1
        axis = list(eigenspace[0][:dimension])
        score = sum(c * v for c, v in zip(separator, axis))
        assert score
        word = tuple(v * eigenvalue / score for v in axis)
        assert all(x.is_Integer for x in word)
        assert sum(x*x for x in word) == squared_norm
        roots.add(word)
    return roots, len(pivots), len(features)


def d4_test():
    truth = set(integral_roots(4))
    assert len(truth) == 24

    @cache
    def exact_shell_moment(powers):
        if sum(powers) % 2:
            return 0
        return sum(evaluate(powers, x) for x in truth)

    decoded, rank, count = recover_from_moments(exact_shell_moment, 4, 2, (1, 5, 25, 125))
    assert decoded == truth
    print(f"D4: {len(decoded)} signed shortest vectors from centered moments, "
          f"feature rank {rank}/{count}, all odd raw moments set to zero")


def e8_test():
    doubled = [tuple(2*a for a in x) for x in integral_roots(8)]
    doubled += [x for x in product((-1, 1), repeat=8) if prod(x) == 1]
    assert len(set(doubled)) == 240
    for a in monomials(8, 4, 4):
        # sum_x <x,u>^4 = 36 ||u||^4 for actual (undoubled) roots.
        # A specified mixed reading x_i^2 x_j^2 thus sums to 12.
        expected = 36 if 4 in a else 12 if a.count(2) == 2 else 0
        assert sum(evaluate(a, x) for x in doubled) == 16 * expected
    qfeatures = tuple(monomials(8, 2, 2))
    lines = [x for x in doubled if next(a for a in x if a) > 0]
    quadratic = sp.Matrix([[evaluate(a, x) for a in qfeatures] for x in lines])
    rank = quadratic.rank()
    assert rank == 36 < len(lines) == 120
    print(f"E8: all 330 fourth moments agree with 36||u||^4; "
          f"quadratic feature rank {rank} for {len(lines)} projective shortest lines")


def poisson_test():
    mp.mp.dps = 85
    width = mp.mpf('1.3')
    span = range(-18, 19)
    dual = [mp.exp(-mp.pi*y*y/width**2) for y in span]
    primal = [mp.exp(-mp.pi*x*x*width**2) for x in span]
    scale = mp.sqrt(2*mp.pi) * width

    def hermite(k, z):
        previous, current = mp.mpf(1), z
        for j in range(1, k):
            previous, current = current, z * current - j * previous
        return current if k else previous

    errors = []
    for k in range(0, 11, 2):
        dual_value = mp.fsum(
            weight * hermite(k, mp.sqrt(2*mp.pi)*y/width)
            for y, weight in zip(span, dual)
        ) / mp.fsum(dual)
        primal_value = mp.fsum(
            weight * x**k for x, weight in zip(span, primal)
        ) / mp.fsum(primal)
        errors.append(abs((-1)**(k//2)*dual_value/scale**k - primal_value))
    assert max(errors) < mp.mpf('1e-78')
    print(f"Z: centered Poisson-Hermite, even degrees 0..10, "
          f"maximum absolute discrepancy {mp.nstr(max(errors), 4)}")


if __name__ == "__main__":
    d4_test()
    e8_test()
    poisson_test()
