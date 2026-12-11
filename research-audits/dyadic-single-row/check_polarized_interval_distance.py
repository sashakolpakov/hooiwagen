"""Exact finite checks for valuation intervals in a quadratic tower."""
from fractions import Fraction
from itertools import product


def distance(value, lower, upper):
    return max(lower - value, 0, value - upper)


def check_monomial_orders():
    count = 0
    for k, lo, width, v in product(range(2, 22, 2), range(-4, 5), range(8), range(-12, 14)):
        hi = lo + width
        orders = [i * (v - lo) - min(i, k // 2) * width for i in range(k + 1)]
        assert min(orders) == (k // 2) * (v - hi - distance(v, lo, hi))
        count += 1
    return count


def rounded_at(value, threshold):
    integer = value.numerator // value.denominator
    return integer + (value - integer > threshold)


def check_projection():
    cases = 0
    for ramification, degree in [((1, 1), (1, 1)), ((2,), (1,)), ((1,), (2,)),
                                  ((1, 1, 1, 1), (1, 1, 1, 1)), ((2, 2), (1, 1))]:
        m = sum(e * f for e, f in zip(ramification, degree))
        for profile in range(12):
            lo = [((profile + 2) * (i + 1)) % 7 - 4 for i in range(len(degree))]
            hi = [x + (profile + i) % 4 for i, x in enumerate(lo)]
            l = Fraction(sum(f * x for f, x in zip(degree, lo)), m)
            u = Fraction(sum(f * x for f, x in zip(degree, hi)), m)
            for y in range(-7, 8):
                old = Fraction(sum(f * distance(e * y, a, b) for f, e, a, b
                                   in zip(degree, ramification, lo, hi)), m)
                assert distance(y, l, u) <= old
                branches = [(rounded_at(l, Fraction(j, m)), rounded_at(u, Fraction(j, m)))
                            for j in range(m)]
                assert all(a <= b for a, b in branches)
                assert Fraction(sum(b - a for a, b in branches), m) == u - l
                assert Fraction(sum(distance(y, a, b) for a, b in branches), m) == distance(y, l, u)
                cases += 1
    return cases


if __name__ == "__main__":
    print(f"{check_monomial_orders()} monomial minima and {check_projection()} projected budgets verified.")
