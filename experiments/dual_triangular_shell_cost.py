"""Verify the reverse-basis prefix count on three small integral Grams."""
from itertools import product
from math import isqrt, prod

from flint import arb, ctx
from sympy import Matrix, Rational, diag, eye

ctx.prec = 128


def real(value):
    value = Rational(value)
    return arb(int(value.p)) / int(value.q)


def theta_upper(width_squared):
    """Upper bound including the tail beyond the twelfth pair."""
    reciprocal = width_squared > 1
    t = real(1 / width_squared if reciprocal else width_squared)
    u = (-arb.pi() / t).exp()
    theta = 1 + 2 * sum(u ** (j*j) for j in range(1, 13))
    theta += 2 * u ** 169 / (1 - u)
    return theta * real(width_squared).sqrt() if reciprocal else theta


def integer_box(gram, bound):
    inverse = gram.inv()
    radii = [isqrt(int(bound * inverse[i, i])) for i in range(gram.rows)]
    return product(*(range(-r, r + 1) for r in radii))


def check(name, gram, bound):
    dimension = gram.rows
    reciprocal = gram[::-1, ::-1]
    _, dual_pivots = gram.inv().LDLdecomposition()
    _, primal_pivots = reciprocal.LDLdecomposition()
    assert all(dual_pivots[i, i] * primal_pivots[-i-1, -i-1] == 1
               for i in range(dimension))
    total = 1
    points = set()
    for depth in range(1, dimension + 1):
        # Schur complement is the exact energy of a suffix minimized over its real prefix.
        projected = reciprocal.inv()[-depth:, -depth:].inv()
        suffixes = {x for x in integer_box(projected, bound)
                    if (Matrix(x).T * projected * Matrix(x))[0] <= bound}
        total += len(suffixes)
        if depth == dimension:
            points = {x[::-1] for x in suffixes}
    reference = {x for x in integer_box(gram, bound)
                 if (Matrix(x).T * gram * Matrix(x))[0] <= bound}
    assert points == reference

    def node_upper(j):
        squared_width = Rational(j, bound)
        factors = (theta_upper(pivot / squared_width) for pivot in dual_pivots.diagonal())
        return (dimension + 1) * (arb.pi() * real(squared_width) * bound).exp() * prod(factors)

    certificates = [node_upper(j) for j in range(1, dimension + 2)]
    assert all(arb(total) < upper for upper in certificates)
    print(f"{name}: {len(points)} words, {total} prefix nodes, "
          f"best grid ceiling {min(int(x.upper().ceil().unique_fmpz()) for x in certificates)}")


if __name__ == "__main__":
    a2 = Matrix([[2, -1], [-1, 2]])
    shear = Matrix([[1, 3, 0], [0, 1, -1], [0, 0, 1]])
    check("A2", a2, 6)
    check("sheared A2 plus Z", shear.T * diag(a2, 1) * shear, 4)
    check("four-square", eye(4), 4)
