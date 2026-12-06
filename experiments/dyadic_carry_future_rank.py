"""Measure future-row ranks without enumerating local digit assignments."""

from itertools import accumulate, cycle
from math import prod
from operator import mul

from dyadic_carry_live_width import GRADE, OMEGA, N, P, centered, split_difference
from flint import fmpz_mat


def places_through(score, radices):
    modulus = 1
    chosen = []
    for radix in cycle(radices):
        chosen.append(radix)
        modulus *= radix
        if modulus > score:
            return chosen
    raise ValueError("use at least one radix")


def net_digits(representatives, radices):
    column = []
    current = list(representatives)
    for radix in radices:
        quotients, digits = zip(*(divmod(value, radix) for value in current))
        a0, a1, b0, b1 = digits
        column.append(a1 - a0 - b1 + b0)
        current = list(quotients)
    assert not any(current)
    return column


def recode(coeff, modulus, mode):
    if mode == "natural":
        return 0, max(coeff, 0) % modulus, 0, max(-coeff, 0) % modulus
    if mode == "binary":
        return split_difference(centered(coeff, modulus))
    signed = centered(coeff, modulus)
    upper, lower = (abs(signed) + 1) // 2, abs(signed) // 2
    return (0, upper, lower, 0) if signed >= 0 else (lower, 0, 0, upper)


def rank_on_largest_band(row, radices, mode):
    modulus = prod(radices)
    places = list(accumulate(radices, mul, initial=1))
    columns, bands = [], [[] for _ in range(4)]
    for i, coeff in enumerate(row):
        column = net_digits(recode(coeff, modulus, mode), radices)
        assert (sum(a * b for a, b in zip(places, column)) - coeff) % modulus == 0
        columns.append(column)
        if any(column):
            first = next(j for j, value in enumerate(column) if value)
            band = sum(places[first] ** 4 >= modulus**k for k in (1, 2, 3))
            bands[band].append((i, first))
    sites = max(bands, key=len)
    cut = 1 + max(first for _, first in sites)
    future = [[columns[i][j] for i, _ in sites] for j in range(cut, len(radices))]
    return cut, len(sites), fmpz_mat(future).rank() if future else 0


def main():
    assert pow(OMEGA, N, P) == P - 1
    powers = [pow(OMEGA, i, P) for i in range(N)]
    modes = (
        ("natural binary", (2,), "natural"),
        ("recoded binary", (2,), "binary"),
        ("recoded mixed", (2, 3, 5, 7), "mixed"),
    )
    measurements = {label: [] for label, _, _ in modes}
    for t in (*range(1, 51), P // 3, P - 1):
        row = [centered(t * wi, P) for wi in powers]
        biggest = max(range(N), key=lambda i: abs(row[i]))
        first, second, *_ = (i for i in range(N) if i != biggest)
        magnitudes = (1, 2, 1)
        assert sum(d * d for d in magnitudes) == GRADE
        score = sum(
            d * abs(row[i]) for d, i in zip(magnitudes, (biggest, first, second))
        )
        for label, period, mode in modes:
            radices = places_through(score, period)
            assert prod(radices[:-1]) <= score < prod(radices)
            measurements[label].append(rank_on_largest_band(row, radices, mode))
    for label, rows in measurements.items():
        cuts, sizes, ranks = zip(*rows)
        assert min(ranks) >= 10
        print(
            f"{label}: {len(rows)} trials, cuts {min(cuts)}..{max(cuts)}, "
            f"old band {min(sizes)}..{max(sizes)}, future rank {min(ranks)}..{max(ranks)}"
        )


if __name__ == "__main__":
    main()
