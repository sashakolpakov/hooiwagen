"""Check the finite coverage bounds and small cyclic hash difference laws."""
from collections import Counter
from itertools import combinations
from math import comb


def binary_product(a, f, n):
    mask = (1 << n) - 1
    value = 0
    for shift in range(n):
        if (f >> shift) & 1:
            value ^= ((a << shift) | (a >> (n - shift))) & mask
    return value


def check_difference_law(n, h, d, units):
    words = [sum(1 << i for i in subset) for subset in combinations(range(n), h)]
    differences = {x ^ y for x, y in combinations(words, 2)}
    multipliers = [a for a in range(1 << n) if not units or a.bit_count() % 2]
    for f in differences:
        counts = Counter(binary_product(a, f, n) % (1 << d) for a in multipliers)
        assert len(counts) == 1 << d
        assert set(counts.values()) == {len(multipliers) // (1 << d)}
    return len(differences)


if __name__ == "__main__":
    n, p, k = 65_536, 131_071, 22
    population, syndromes = comb(n, 4 * k), p ** (2 * k)
    for d, exponent in [(96, 21), (100, 13)]:
        assert 2 * (4 * k) * d < n
        cost = 4 ** d * syndromes
        assert (cost << exponent) < population <= (cost << (exponent + 1))
        print(f"{d} label bits: missing-label probability < 2^-{exponent}")
    for h, d, units in [(1, 2, True), (2, 1, True), (2, 2, False)]:
        tested = check_difference_law(8, h, d, units)
        print(f"n=8, h={h}, d={d}, units={units}: {tested} differences uniform")
