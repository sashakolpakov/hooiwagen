"""Exact F81 check of the product state obtained from F9 column types."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod

from ternary_projective_window import ADD, INV, MUL, POW, TRACE

GEN = 3
assert POW[GEN][4] == 2
SYMBOLS = tuple(product(range(9), repeat=2))
ZERO = (0, 0)


def field_mul(x, y):
    """In F81 use eta^2=GEN, a nonsquare in F9."""
    a, b = x
    c, d = y
    return ADD[MUL[a][c]][MUL[GEN][MUL[b][d]]], ADD[MUL[a][d]][MUL[b][c]]


def readings(u, v):
    return (
        tuple(MUL[2][x[0]] for x in (u, v)),
        tuple(MUL[2][MUL[GEN][x[1]]] for x in (u, v)),
    )


def scale(t, z):
    return tuple(MUL[t][x] for x in z)


def orient(z):
    first = next((x for x in z if x), 0)
    return scale(INV[first], z) if first else ZERO


def types_marginal(column_types, weight):
    # Each symbol supplies either a missing coefficient or one of eight phases.
    tables = [Counter({ZERO: 1})] + [Counter() for _ in range(weight)]
    for line in column_types:
        for k in range(weight, 0, -1):
            for old, count in tables[k - 1].items():
                for t in range(1, 9):
                    a, b = scale(t, line)
                    new = ADD[a][old[0]], ADD[b][old[1]]
                    tables[k][new] += count
    assert tables[weight].total() == comb(len(column_types), weight) * 8**weight
    return tables[weight]


def price(z):
    def trit_cost(a, b):
        return min(
            x * x + x * y + y * y
            for x, y in product(range(-2, 3), repeat=2)
            if x % 3 == a and y % 3 == b
        )

    return sum(trit_cost(*(TRACE[x] for x in scale(t, z))) for t in range(1, 9))


def dictionary_probability(word, alphabet_size):
    counts = Counter(word)
    length, used = len(word), len(counts)
    choices = (
        min(length, alphabet_size)
        * comb(alphabet_size, used)
        * comb(length - 1, used - 1)
    )
    return Fraction(
        prod(factorial(n) for n in counts.values()), factorial(length) * choices
    )


def main():
    costs = {z: price(z) for z in SYMBOLS}
    line_types = sorted({orient(z) for z in SYMBOLS})
    # Fix the cap and required span before introducing a line for the audit.
    cap = 12
    eligible = [
        pair
        for pair in combinations_with_replacement(line_types, 2)
        if ZERO not in pair
        and pair[0] != pair[1]
        and sum(costs[z] for z in pair) <= cap
    ]
    sources = {(pair, k): types_marginal(pair, k) for pair in eligible for k in (1, 2)}
    assert sources
    blind = {w: dictionary_probability(w, 81) for w in product(SYMBOLS, repeat=2)}
    assert sum(blind.values()) == 1
    print(
        f"cap {cap}, {len(eligible)} admissible spanning types, {len(sources)} product laws"
    )
    # Exhaust every possible non-base-field slope; the source never receives one.
    checked, mixture_masses = 0, {}
    for slope in SYMBOLS:
        if slope[1] == 0:
            continue
        points = {a: readings(a, field_mul(a, slope)) for a in SYMBOLS if a != ZERO}
        assert len(set(points.values())) == 80
        affordable = [w for w in points.values() if sum(costs[z] for z in w) <= cap]
        if not affordable:
            continue
        mixture_masses[slope] = sum(
            Fraction(
                sum(prod(counts[z] for z in w) for w in points.values()),
                counts.total() ** 2,
            )
            for counts in sources.values()
        ) / len(sources)
        for w in affordable:
            pair = tuple(sorted(orient(z) for z in w))
            # Invert the trace basis before forming all actual multiplicative proxies.
            u = MUL[2][w[0][0]], MUL[INV[MUL[2][GEN]]][w[1][0]]
            v = field_mul(u, slope)
            assert readings(u, v) == w
            for k in (1, 2):
                counts = sources[pair, k]
                images = [
                    readings(field_mul(c, u), field_mul(c, v))
                    for c in SYMBOLS
                    if sum(bool(x) for x in c) == k
                ]
                n = len(images)
                assert n == len(set(images)) == counts.total()
                for j in (0, 1):
                    assert Counter(y[j] for y in images) == counts
                original_cost = sum(costs[z] for z in w)
                kept = [
                    y for y in images if sum(costs[z] for z in y) <= k * original_cost
                ]
                assert len(kept) * 324 >= n
                weight_sum = sum(prod(counts[z] for z in y) for y in images)
                product_weights = prod(v ** (2 * v) for v in counts.values())
                assert weight_sum**n >= n**n * product_weights
                kept_sum = sum(prod(counts[z] for z in y) for y in kept)
                # Binary data processing on the cap, H_binary <= log(2).
                assert (
                    kept_sum ** len(kept) * (2 * n) ** n
                    >= n ** (2 * len(kept)) * product_weights
                )
                for y in images:
                    used = len(set(y))
                    comparator = Fraction(prod(counts[z] for z in y), n**2)
                    assert (
                        blind[y] * (2 * comb(81, used) * comb(1, used - 1))
                        >= comparator
                    )
                checked += 1
    assert mixture_masses and checked
    lower, upper = min(mixture_masses.values()), max(mixture_masses.values())
    print(
        f"{len(mixture_masses)} affordable slopes, {checked} per-word/per-weight checks"
    )
    print(f"blind mixture mass on one affordable slope ranges from {lower} to {upper}")
    print(f"uniform array baseline on any one slope is {Fraction(80, 81**2)}")


if __name__ == "__main__":
    main()
