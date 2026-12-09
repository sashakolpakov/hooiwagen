"""Exact finite checks of shifted logarithmic-derivative recovery over Q."""
from itertools import product

import sympy as sp

T = sp.symbols("T")


def monic_shapes(taps, constant, degree_limit):
    first_shift = min(taps)
    shifts = sorted(taps)
    offsets = {0}
    for _ in range(degree_limit - 1):
        offsets.update({offset + shift - first_shift
                        for offset in offsets for shift in shifts})
    terminal = taps[first_shift][-1]
    factors = sp.factor_list(terminal, T)[1]
    divisors = sorted({
        sp.Poly(factor.subs(T, T - first_shift + offset), T).monic().as_expr()
        for factor, _ in factors for offset in offsets
    }, key=sp.default_sort_key)

    columns = []
    for divisor in divisors:
        logarithm_derivative = divisor.diff(T) / divisor
        column = sum(coefficient * logarithm_derivative.diff(T, order).subs(T, T + shift)
                     for shift, coefficients in taps.items()
                     for order, coefficient in enumerate(coefficients))
        columns.append(sp.cancel(column))
    expressions = [*columns, sp.sympify(-constant)]
    denominator = sp.lcm([sp.denom(entry) for entry in expressions])
    polynomials = [sp.Poly(sp.cancel(denominator * entry), T) for entry in expressions]
    max_degree = max((p.degree() for p in polynomials if p), default=0)
    matrix = sp.Matrix([[p.nth(power) for p in polynomials] for power in range(max_degree + 1)])
    reduced, pivots = matrix.rref()
    count = len(divisors)
    if count in pivots:
        return set()
    free = [i for i in range(count) if i not in pivots]
    assert len(free) <= sum(map(len, taps.values())) - 1
    result = set()
    for values in product(range(degree_limit), repeat=len(free)):
        multiplicities = dict(zip(free, values))
        for row, pivot in enumerate(pivots):
            multiplicities[pivot] = reduced[row, count] - sum(
                reduced[row, i] * multiplicities[i] for i in free
            )
        if any(m != int(m) or m < 0 for m in multiplicities.values()):
            continue
        if sum(multiplicities[i] * sp.degree(h, T)
               for i, h in enumerate(divisors)) >= degree_limit:
            continue
        result.add(sp.expand(sp.prod(h ** int(multiplicities[i])
                                     for i, h in enumerate(divisors))))
    return result


def inert_prime_roots():
    # F_169 = F_13[b]/(b^2 - 5). The other conjugate of a + cb is a - cb.
    def poly(expression):
        return sp.Poly(expression, T, modulus=13)

    weight = poly(T**2 - 5)
    roots = set()
    for a, c in product(range(13), repeat=2):
        characteristic = poly(T**2 - 2*a*T + a*a - 5*c*c)
        first = characteristic.diff()
        # Numerator of (weight * characteristic'/characteristic)'.
        numerator = (weight * first).diff() * characteristic - weight * first**2
        denominator = characteristic**2
        residual = numerator * denominator.shift(1) - numerator.shift(1) * denominator
        if residual.is_zero:
            roots.add((a, c))
    assert roots == {(0, 1), (0, 12)}
    print("All 169 residues checked; the characteristic-jet identity retains the two roots of T^2 - 5.")


def main():
    step = 2**128 + 51
    assert monic_shapes({0: [T], step: [-(T + step)]}, 0, 6) == {T**j for j in range(6)}
    weight = T * (T - 1)
    expected = {sp.expand(T**a * (T - 1)**b) for a in range(5) for b in range(5 - a)}
    shifts = {0: [weight], 1: [-2 * weight.subs(T, T + 1)], 2: [weight.subs(T, T + 2)]}
    assert monic_shapes(shifts, 0, 5) == expected
    confluent = {0: [weight.diff(T, 2), 2 * weight.diff(T), weight]}
    assert monic_shapes(confluent, 0, 5) == expected
    assert monic_shapes({0: [T]}, -2, 4) == {T**2}
    assert monic_shapes({0: [sp.Integer(1)]}, 1, 4) == set()
    assert monic_shapes({0: [sp.Integer(1)]}, 0, 4) == {sp.Integer(1)}
    print("All six exact checks passed, including 15 shapes for each order-two equation.")
    inert_prime_roots()


if __name__ == "__main__":
    main()
