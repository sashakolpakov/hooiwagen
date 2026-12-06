"""Check rank-two graph widths over a dyadic cyclotomic prime above 3.

Run with Python 3. Tests every multiplier in degrees four and eight, then
one multiplier of each possible Frobenius orbit size in degree 64.
"""

from collections import Counter
from itertools import combinations, product


def residue_powers(h):
    """Powers of eta in F3[X]/(X^(2h) + X^h - 1), through eta^(8h)."""
    dimension = 2 * h
    one = (1,) + (0,) * (dimension - 1)
    powers = [one]
    for _ in range(8 * h):
        last = powers[-1]
        shifted = [last[-1], *last[:-1]]
        shifted[h] = (shifted[h] - last[-1]) % 3
        powers.append(tuple(shifted))
    assert powers[4 * h] == (2,) + (0,) * (dimension - 1)
    assert powers[8 * h] == one
    return powers


def prefix_ranks(columns):
    """Incremental Gaussian elimination over F3."""
    pivots = {}
    ranks = [0]
    for column in columns:
        vector = list(column)
        for index in range(len(vector)):
            scalar = vector[index]
            if scalar == 0:
                continue
            if index not in pivots:
                # Each nonzero scalar in F3 is its own inverse.
                pivots[index] = [(scalar * x) % 3 for x in vector]
                break
            vector = [(x - scalar * y) % 3
                      for x, y in zip(vector, pivots[index])]
        ranks.append(len(pivots))
    return ranks


def graph_columns(h, multiplier, powers):
    """Scalar-coordinate syndrome columns for y - a*x in bit-reversed order."""
    n = 4 * h
    digits = (n - 1).bit_length()
    exponents = sorted(range(n), key=lambda i: format(i, f"0{digits}b")[::-1])
    columns = []
    for i in exponents:
        terms = [(coefficient, powers[i + j])
                 for j, coefficient in enumerate(multiplier) if coefficient]
        x_column = tuple(-sum(c * power[k] for c, power in terms) % 3
                         for k in range(2 * h))
        columns.extend((x_column, powers[i]))
    return columns


def trellis_width(columns):
    past = prefix_ranks(columns)
    future = prefix_ranks(reversed(columns))
    total = past[-1]
    return 3 ** max(a + b - total for a, b in zip(past, reversed(future)))


def orbit_degree(h, multiplier):
    # F_(9^s) has basis eta^(j*h/s), 0 <= j < 2s, over F3.
    s = 1
    while any(value and j % (h // s) for j, value in enumerate(multiplier)):
        s *= 2
    return s


def short_minimum(columns):
    """Enumerate all possible witnesses of squared norm one, two or three."""
    for weight in (1, 2, 3):
        for positions in combinations(columns, weight):
            for signs in product((1, -1), repeat=weight - 1):
                # Overall negation lets us fix the first sign.
                if all((values[0] + sum(s * x for s, x in zip(signs, values[1:])))
                       % 3 == 0 for values in zip(*positions)):
                    return weight
    raise AssertionError("No three-term witness")


def check_small(h):
    powers = residue_powers(h)
    monomials = set(powers[:8 * h])
    widths, minima = Counter(), Counter()
    for multiplier in product(range(3), repeat=2 * h):
        columns = graph_columns(h, multiplier, powers)
        width = trellis_width(columns)
        assert width == 9 ** orbit_degree(h, multiplier)
        squared_minimum = short_minimum(columns)
        expected = 1 if not any(multiplier) else 2 if multiplier in monomials else 3
        assert squared_minimum == expected
        widths[width] += 1
        minima[squared_minimum] += 1
    print(f"n={4*h}, width counts {dict(sorted(widths.items()))}, "
          f"squared-minimum counts {dict(sorted(minima.items()))}")


def check_orbits(h):
    powers = residue_powers(h)
    s = 1
    while s <= h:
        # 1 + eta^(h/s) has degree s over F9.
        multiplier = list(powers[h // s])
        multiplier[0] = (multiplier[0] + 1) % 3
        width = trellis_width(graph_columns(h, multiplier, powers))
        assert orbit_degree(h, multiplier) == s and width == 9 ** s
        print(f"n={4*h}, orbit={s}, width={width}")
        s *= 2


if __name__ == "__main__":
    check_small(1)
    check_small(2)
    check_orbits(16)
