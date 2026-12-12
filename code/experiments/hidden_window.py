"""Exact checks for the Laurent determinant and a degree-four generator window."""

from fractions import Fraction
from itertools import product


def add(first, second, scale=1):
    result = first.copy()
    for j, value in second.items():
        result[j] = result.get(j, 0) + scale * value
    return result


def mul(first, second):
    result = {}
    for i, a in first.items():
        for j, b in second.items():
            result[i + j] = result.get(i + j, 0) + a * b
    return result


def determinant(matrix):
    rows = [list(map(Fraction, row)) for row in matrix]
    answer = Fraction(1)
    for j in range(len(rows)):
        pivot = next(i for i in range(j, len(rows)) if rows[i][j])
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            answer = -answer
        value = rows[j][j]
        answer *= value
        for i in range(j + 1, len(rows)):
            quotient = rows[i][j] / value
            for k in range(j + 1, len(rows)):
                rows[i][k] -= quotient * rows[j][k]
    return answer


def check_laurent(d, u, center):
    width = u + 1 / u - 2
    z = {1: 1 / center}
    inv_z = {-1: center}
    y = add(z, inv_z)
    argument = add(mul({0: 2 / width}, add(y, {0: -2})), {0: -1})
    chebyshev = [{0: 1}, argument]
    for _ in range(2, d + 1):
        chebyshev.append(add(mul(argument, mul({0: 2}, chebyshev[-1])),
                             chebyshev[-2], -1))
    basis = chebyshev + [mul(add(z, inv_z, -1), p) for p in chebyshev[:-1]]
    matrix = [[p.get(j, 0) for p in basis] for j in range(-d, d + 1)]
    det = abs(determinant(matrix))
    assert det == Fraction(2) ** (1 - d) * (4 / width) ** (d * d)
    local_bound_sq = d + 1 + d * (u - 1 / u) ** 2
    return local_bound_sq ** (2 * d + 1) < det ** 2


def sqrt2_sign(a, b):
    """Sign of a + b sqrt(2) over the rationals."""
    if not b:
        return (a > 0) - (a < 0)
    if b < 0:
        return -sqrt2_sign(-a, -b)
    return 1 if a >= 0 or 2 * b * b > a * a else -1


def quartic():
    # V=(2+sqrt(2))R. An integral real element in the window [1/2,9/2]
    # satisfies |a|<=9/2, |b|<2 and generates V precisely at norm 2,
    # since the prime above 2 is unique. Enumerate a conservative box.
    generators = []
    for a, b in product(range(-5, 6), range(-3, 4)):
        if a * a - 2 * b * b != 2:
            continue
        if all(sqrt2_sign(a - Fraction(1, 2), sign * b) >= 0
               and sqrt2_sign(Fraction(9, 2) - a, -sign * b) >= 0
               for sign in (-1, 1)):
            generators.append((a, b))
    assert generators == [(2, -1), (2, 1)]
    # Coefficient Gram of 2+sqrt(2)=2+z-z^3 in Z[z]/(z^4+1).
    # A monomial costs 2. Since 4(2-sqrt(2))>2, every minimum has
    # coefficient squared norm <=3, hence digits in {-1,0,1}.
    assert sqrt2_sign(6, -4) > 0
    energies = []
    for x in product((-1, 0, 1), repeat=4):
        if not any(x):
            continue
        shift = (-x[-1],) + x[:-1]
        energies.append(2 * sum(a * a + a * b for a, b in zip(x, shift)))
    assert min(energies) == 2 and energies.count(2) == 24
    print("quartic window = {2-sqrt(2), 2+sqrt(2)}; squared minimum 2, 24 ties")


def exceptional_places():
    d, u, k = 64, Fraction(5), 129
    t, rho = Fraction(11, 10), Fraction(1, 512)
    width = u + 1 / u - 2
    local_sq = d + 1 + d * (u - 1 / u) ** 2
    assert 17 * t ** 2 < u ** 2 and local_sq < 40 ** 2
    det_inverse = 2 ** (d - 1) * (width / 4) ** (d * d)
    assert (local_sq ** k * det_inverse ** 2
            < (60 * Fraction(4, 5) ** 31) ** (2 * k))
    assert k * 13 ** (2 * d) < 2 ** 520 and 260 * rho < 1
    assert d * rho == Fraction(1, 8) and 1 + 10 * t / rho == 5633 < 4 ** 8
    assert 480 * Fraction(4, 5) ** 31 < 1
    print("bulk condition 17, mean/min <= 10: fraction 1/512 certified at rank 129")


if __name__ == "__main__":
    checks = 0
    for u in (Fraction(2), Fraction(3), Fraction(5)):
        for center in (Fraction(1), Fraction(3, 2), Fraction(17, 5)):
            for d in range(1, 8):
                passes = check_laurent(d, u, center)
                if u == 3:
                    assert passes == (d >= 5)
                checks += 1
    print(f"{checks} exact Laurent determinants; u=3 first passes at d=5 (rank 11)")
    quartic()
    exceptional_places()
