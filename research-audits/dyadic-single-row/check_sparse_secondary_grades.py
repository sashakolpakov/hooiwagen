"""Exact secondary-grade readout on the parity ideal in Z[zeta_8]."""

from functools import cache
from itertools import product
from math import gcd

import sympy as sp


def physical_gram():
    b, g = 2**16, 8
    modulus = b**4 + 1
    identity = sp.eye(4)
    shift = sp.zeros(4)
    shift[0, 3] = -1
    for i in range(3):
        shift[i + 1, i] = 1
    total = sum((shift**i for i in range(4)), sp.zeros(4))
    membership = total / 2                     # 1/(1-zeta)
    radix = b * identity - shift
    integral_row = (g + 1) * identity + (b // 2 - 1) * total
    top = integral_row - membership * radix
    assert top == g * identity - membership
    multiplier = sum(integral_row[i, 0] * b**i for i in range(4)) % modulus
    assert gcd(int(multiplier), modulus) == 1
    inverse = radix.inv()
    gram = inverse.T * (identity + top.T * top) * inverse
    a, c = gram[0, 0], gram[0, 1]
    assert c > 0 and gram == a * identity + c * (shift + shift.T)
    shell_max = 2 * (a + c)
    # Through this cap ||z-Ty|| < 1/2. Nonzero residuals are half-integral.
    assert (1 + g + 2)**2 * shell_max < sp.Rational(1, 4)
    # Larger on-plane source words have even squared grade >= 4.
    assert sp.Rational(4 * (1 + (g - 2)**2), (b + 1)**2) > shell_max
    return gram, shift, modulus


def incoming(i, used):
    """Arcs of the accepting primary DAG. States use 0, 1 or 2 signed digits."""
    if i:
        for digit in (0, -1, 1):
            previous = used - digit**2
            if 0 <= previous <= i - 1:
                yield previous, digit


@cache
def moment(i, used, powers):
    if not i:
        return int(used == 0)
    return sum(digit**powers[-1] * moment(i - 1, previous, powers[:-1])
               for previous, digit in incoming(i, used))


def sum_over_prefix(polynomial, i, used, suffix=()):
    """Contract a symbolic weight against prefix moments with a fixed suffix."""
    answer = 0
    for powers, coefficient in polynomial.terms():
        for digit, power in zip(suffix, powers[i:]):
            coefficient *= digit**power
        answer += coefficient * moment(i, used, powers[:i])
    return answer


def check():
    gram, shift, modulus = physical_gram()
    coordinates = sp.symbols("x0:4")
    x = sp.Matrix(coordinates)
    # On the norm-two shell this equals 2 + (physical cost - 2a)/(2c).
    grade = sp.Poly(2 + (x.T * shift * x)[0], *coordinates)
    values = []
    z = sp.Symbol("z")
    for trial in range(1, 4):
        for j in range(len(values), 2 * trial + 1):
            values.append(sum_over_prefix(grade**j, 4, 2))
        hankel = sp.Matrix(trial + 1, trial + 1, lambda i, j: values[i + j])
        kernel = hankel.nullspace()
        if kernel:
            coefficients, = kernel
            annihilator = sp.Poly(sum(t * z**j for j, t in enumerate(coefficients)), z).monic()
            break
    else:
        raise AssertionError("No singular Hankel matrix in the test window")

    roots = sorted(annihilator.ground_roots())
    assert trial == 3 and roots == [1, 2, 3]
    vandermonde = sp.Matrix([[a**j for a in roots] for j in range(trial)])
    counts = list(vandermonde.inv() * sp.Matrix(values[:trial]))
    assert counts == [8, 8, 8]
    selector = annihilator.exquo(sp.Poly(z - roots[0], z))
    weight = sp.Poly(selector.as_expr().subs(z, grade.as_expr())**2, *coordinates)
    used, suffix = 2, ()
    for i in range(4, 0, -1):
        for previous, digit in incoming(i, used):
            if sum_over_prefix(weight, i - 1, previous, (digit,) + suffix) > 0:
                suffix = (digit,) + suffix
                used = previous
                break
        else:
            raise AssertionError("No positive-weight predecessor")

    # Independent verification only after the moment-based witness selection.
    def physical_cost(word):
        vector = sp.Matrix(word)
        return (vector.T * gram * vector)[0]

    scores = [physical_cost(w) for w in product((-1, 0, 1), repeat=4)
              if sum(t*t for t in w) == 2]
    prices = sorted(set(scores))
    assert [scores.count(p) for p in prices] == counts
    assert physical_cost(suffix) == min(scores) < physical_cost((1, 0, 1, 0))
    assert prices == [2 * gram[0, 0] + 2 * gram[0, 1] * (v - 2) for v in roots]
    print(f"Q={modulus}, primary minimum=2, paths={values[0]}")
    print(f"Hankel moments={values}, annihilator={sp.factor(annihilator.as_expr())}")
    print(f"physical numerators over Q={[p * modulus for p in prices]}, counts={counts}")
    print(f"selected={suffix}, cost={prices[0]}, original tie cost={prices[1]}")


if __name__ == "__main__":
    check()
