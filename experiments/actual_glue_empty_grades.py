"""Exact complementary empty-grade certificates for the three-register example.

No physical ball is enumerated. The univariate certificate consumes measured
joint moments. The modular certificate tests a degree-bounded Newton simplex
of genuine lattice words and solves a polynomial identity on the whole module.
"""

from itertools import product
from math import gcd, isqrt, prod

from actual_glue_moments import BUDGET, FULL, P, discover, joint_moments, read_witness
from flint import fmpq_mat, nmod_mat


def orbit_upper_bounds(e, moments, max_degree):
    """Christoffel upper bounds using nonzero physical words in the chart."""
    orbit_size = 8
    for d in range(max_degree + 1):
        gram = fmpq_mat([[moments[i + j] for j in range(d + 1)] for i in range(d + 1)])
        target = fmpq_mat([[e**i] for i in range(d + 1)])
        solution = gram.solve(target)
        norm = (target.transpose() * solution)[0, 0]
        upper = 1 / norm
        if upper < orbit_size:
            assert gram * solution == target
            return d, upper
    raise AssertionError(f"energy {e} lacks an orbit certificate")


def physical_word(y):
    # Basis for the native hyperplane modulo 17. The remaining integral
    # generator is 17 e0 and vanishes modulo 17. Coordinates are (a0,a1,b0,b1).
    return (-4 * y[0] - 2 * y[1] - 8 * y[2], *y)


def simplex(degree):
    return [v for v in product(range(degree + 1), repeat=3) if sum(v) <= degree]


def monomial(y, power, modulus):
    return (
        prod(pow(entry, degree, modulus) for entry, degree in zip(y, power)) % modulus
    )


def constraint_values(x, e, modulus):
    b = isqrt(e)
    return [(sum(t * t for t in x) - e) % modulus] + [
        prod(t - a for a in range(-b, b + 1)) % modulus for t in x
    ]


def inside_large_chart(x, scale):
    # U=[[4,5],[-1,3]], T=[[M,1],[-1,M]] and each det(UT)=17*(M²+1).
    a, b, c, d = 4 * scale - 5, 4 + 5 * scale, -scale - 3, -1 + 3 * scale
    determinant = a * d - b * c
    for u, v in (x[:2], x[2:]):
        if max(2 * abs(d * u - b * v), 2 * abs(-c * u + a * v)) >= determinant:
            return False
    return True


def recover_modular_identity(e, degree_limit):
    # Use actual source points in an enlarged chart with the same native
    # shared key. The rank test never queries which physical points cost e.
    scale = 170
    assert gcd(scale**2 + 1, P) == 1
    alpha = isqrt(e)
    constraint_degrees = (2, *([2 * alpha + 1] * 4))
    for d in range(2, degree_limit + 1):
        recipes = [
            (i, power)
            for i, degree in enumerate(constraint_degrees)
            if degree <= d
            for power in simplex(d - degree)
        ]
        rows = []
        points = simplex(d)
        for y in points:
            x = physical_word(y)
            assert inside_large_chart(x, scale)
            assert (x[0] + 4 * x[1] + 2 * x[2] + 8 * x[3]) % P == 0
            values = constraint_values(x, e, P)
            rows.append([values[i] * monomial(y, power, P) % P for i, power in recipes])
        matrix = nmod_mat([row + [1] for row in rows], P)
        reduced, rank = matrix.rref()
        coefficients = [0] * len(recipes)
        for row_index in range(rank):
            pivot = next(j for j in range(len(recipes) + 1) if reduced[row_index, j])
            if pivot == len(recipes):
                break
            coefficients[pivot] = int(reduced[row_index, len(recipes)])
        else:
            assert all(
                sum(c * v for c, v in zip(coefficients, row)) % P == 1 for row in rows
            )
            return d, points, recipes, coefficients
    raise AssertionError(f"no modular certificate for energy {e}")


def check_prime_square_lift(e, points, recipes, coefficients):
    # A(x)=1 mod p pointwise implies A(x)(2-A(x))=1 mod p². Both expressions
    # are in the ideal of the grade guards. Exercise the formerly free 17 e0.
    modulus = P**2
    for y in points:
        x = list(physical_word(y))
        x[0] += P * (1 + sum(y))
        guards = constraint_values(x, e, modulus)
        value = sum(
            c * guards[i] * monomial(y, power, modulus)
            for c, (i, power) in zip(coefficients, recipes)
        )
        assert value * (2 - value) % modulus == 1


def main():
    moments = joint_moments(FULL, 26)
    for e in range(1, BUDGET):
        orbit_degree, upper = orbit_upper_bounds(e, moments, 12)
        degree, points, recipes, coefficients = recover_modular_identity(e, 10)
        check_prime_square_lift(e, points, recipes, coefficients)
        # Round the exact rational bound UP for display.
        hundredths = (100 * int(upper.p) + int(upper.q) - 1) // int(upper.q)
        print(
            f"e={e} empty: energy polynomial degree {orbit_degree}, count <= "
            f"{hundredths // 100}.{hundredths % 100:02d} < 8; "
            f"mod-17 identity degree {degree}, {len(points)} tests, {len(recipes)} columns"
        )
    poly = discover(moments, BUDGET, 12)
    assert poly is not None
    key, word = read_witness(BUDGET, poly)
    print(
        f"certified minimum {BUDGET}: key {key}, physical word {word}; no physical ball scan"
    )


if __name__ == "__main__":
    main()
