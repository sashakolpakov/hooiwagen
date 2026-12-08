"""Exact interval signs for the unary degree-one binary extractor."""

from fractions import Fraction as F
from math import comb


def mean_power(left, right, degree):
    return (right**(degree + 1) - left**(degree + 1)) / ((right - left) * (degree + 1))


d = F(74403, 100000)
eta = F(1, 100000)
def root_equation(value):
    return value**2 + F(3, 5) * value - 1
assert root_equation(d - eta) < 0 < root_equation(d + eta)
threshold = (F(29, 5) - 4 * d) / 3
terms = {
    (4, 0): 1, (3, 1): 4 - 2*d, (2, 2): 4 - 8*d + d*d,
    (1, 3): -8*d + 4*d*d, (0, 4): 4*d*d, (2, 0): -threshold,
    (1, 1): 2*d*threshold, (0, 2): -d*d*threshold,
}


def conditional_bounds(first_cell, second_cell, terms_in_order):
    """Range enclosure over individual first pins using Bernstein coefficients."""
    left, right = first_cell
    power = [F(0)] * 5
    for i, j, value in terms_in_order:
        for k in range(i + 1):
            power[k] += (value * comb(i, k) * left**(i-k) * (right-left)**k
                         * mean_power(*second_cell, j))
    bernstein = [sum(power[k] * F(comb(j, k), comb(4, k)) for k in range(j+1))
                 for j in range(5)]
    return min(bernstein), max(bernstein)


def check_case(reverse, starting_half):
    oriented = [(j, i, v) if reverse else (i, j, v) for (i, j), v in terms.items()]
    left, right = (F(-1), F(0)) if starting_half < 0 else (F(0), F(1))
    first_path, second_path = [], []
    for _ in range(4):
        mid = (left + right) / 2
        loss = sum(v * mean_power(left, mid, i) * mean_power(F(-1), F(1), j)
                   for i, j, v in oriented)
        assert abs(loss) > F(1, 25)
        first_path.append("L" if loss < 0 else "R")
        if loss < 0:
            right = mid
        else:
            left = mid
    lo, hi = F(-1), F(1)
    for _ in range(4):
        mid = (lo + hi) / 2
        small, large = conditional_bounds((left, right), (lo, mid), oriented)
        assert large < -F(1, 25) or small > F(1, 25)
        second_path.append("L" if large < 0 else "R")
        if large < 0:
            hi = mid
        else:
            lo = mid
        upper = 2 * right + hi if reverse else right + 2 * hi
        if upper <= -F(1, 8):
            break
    assert upper <= -F(3, 16)
    print("y first" if reverse else "x first", starting_half, "".join(first_path),
          "".join(second_path), "upper bound on X+2Y", upper)


if __name__ == "__main__":
    for reverse in (False, True):
        for starting_half in (-1, 1):
            check_case(reverse, starting_half)
