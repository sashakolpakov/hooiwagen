"""Frozen grade-five extension of the degree-64 two-anchor replay. Requires python-flint."""

from collections import Counter, defaultdict
from itertools import product
from math import comb

from flint import fmpq_poly, fmpz
from two_anchor_subline_renewal import (
    AUX,
    ETA,
    MODULUS,
    ONE,
    M,
    N,
    Y,
    anchor_pool,
    determinant,
    independent_counts,
    invert,
    modular_anchors,
    modular_second,
    native,
    polynomial,
    reading,
    second_line,
    signed_terms,
    squared,
)

# Fixed before this run. All six are the minimum-five rows of the two public panels.
PANEL = (68993, 69761, 70657, 72577, 76289, 76673)


def filter_tables():
    powers = [pow(ETA, j, AUX) for j in range(M)]
    grades = [set() for _ in range(5)]
    for size in range(1, 5):
        for terms in signed_terms(size):
            grades[size].add(reading(terms, powers, AUX))
    for j in range(M):
        for sign in (-1, 1):
            grades[4].add(sign * 2 * powers[j] % AUX)
    # Actual words can collide at ETA. This table supplies only a necessary condition.
    # Integrality, energy and the native constraint are always verified over the integers.
    lights = [(ONE, 1, 1)]
    for j in range(1, M // 2 + 1):
        for sign in (-1, 1):
            lights.append((1 + sign * Y**j, (1 + sign * powers[j]) % AUX, 2))
    return grades, lights


def pure_five(prime, omega):
    """All energy-five axis words, up to signed Y-rotation, using ordered support pairs."""
    powers = [pow(omega, 2 * j, prime) for j in range(M)]
    terms = set()
    pairs = defaultdict(list)
    for j in range(1, M):
        for k in range(j + 1, M):
            for sj, sk in product((-1, 1), repeat=2):
                key = (-1 - sj * powers[j] - sk * powers[k]) % prime
                for earlier in pairs.get(key, ()):
                    terms.add(((0, 1), *earlier, (j, sj), (k, sk)))
        for i in range(1, j):
            for si, sj in product((-1, 1), repeat=2):
                pairs[(si * powers[i] + sj * powers[j]) % prime].append(
                    ((i, si), (j, sj))
                )
    for j in range(1, M):
        for sign in (-1, 1):
            if (2 + sign * powers[j]) % prime == 0:
                terms.add(((0, 2), (j, sign)))
    return [polynomial(item) for item in sorted(terms)]


def orbit(word):
    """Canonical representative modulo the 128 signed rotations."""
    a, b = word
    v = tuple(int(component[j]) for j in range(M) for component in (a, b))
    orientations = []
    for _ in range(N):
        orientations.append(v)
        orientations.append(tuple(-c for c in v))
        v = (-v[-1], *v[:-1])
    return min(orientations)


def price(point, build, prime, omega, grades, lights, pure, stats):
    line = None
    accepted = set()

    def exact_line():
        nonlocal line
        if line is None:
            line = build()
            assert line is not None
            stats["exact_lines"] += 1
        return line

    def retain(word):
        if native(word, prime, omega):
            assert sum(squared(x) for x in word) == 5
            assert not determinant(exact_line(), word)
            accepted.add(orbit(word))

    for j in (0, 1):
        h, z = point[j], point[1 - j]

        def orient(light, heavy, j=j):
            return (heavy, light) if j else (light, heavy)

        if z == 0 and pure and not exact_line()[1 - j]:
            stats["axis_prices"] += 1
            for word in pure:
                retain(orient(word, fmpq_poly()))
        if h:
            slope = z * pow(h, -1, AUX) % AUX
        elif z:
            # At this root none of the unit or binomial light shapes vanishes.
            continue
        elif not exact_line()[j]:
            continue

        quotient = None
        for light, key, energy in lights:
            if h:
                stats["lookups"] += 1
                if key * slope % AUX not in grades[5 - energy]:
                    continue
                stats["filter_hits"] += 1
            if quotient is None:
                g = exact_line()
                quotient = g[1 - j] * invert(g[j]) % MODULUS
                stats["ratios"] += 1
            other = light * quotient % MODULUS
            if other.denom() == 1 and squared(other) == 5 - energy:
                retain(orient(light, other))
    return accepted


def run(prime, grades, lights):
    assert fmpz(prime).is_prime()
    omega = next(w for w in range(2, prime) if pow(w, N, prime) == prime - 1)
    anchors, smaller_pure = anchor_pool(prime, omega)
    assert not smaller_pure
    pure = pure_five(prime, omega)
    forward, conjugate = (modular_anchors(anchors, root) for root in (ETA, -ETA))
    singles, joined = set(), set()
    stats = Counter()
    first_pair = None
    for i, (v, point) in enumerate(zip(anchors, forward)):
        hits = price(point, lambda v=v: v, prime, omega, grades, lights, pure, stats)
        if hits:
            stats["single_hits"] += 1
            singles.update(hits)
    # Price the full ordered menu even after single-line success.
    for i, v in enumerate(anchors):
        for j, w in enumerate(anchors):
            if i == j:
                stats["singular"] += 1
                continue
            den, point = modular_second(
                forward[i], forward[j], conjugate[i], conjugate[j]
            )
            if not den and second_line(v, w) is None:
                stats["singular"] += 1
                continue
            stats["regular"] += 1
            hits = price(
                point,
                lambda v=v, w=w: second_line(v, w),
                prime,
                omega,
                grades,
                lights,
                pure,
                stats,
            )
            if hits:
                stats["pair_hits"] += 1
                if first_pair is None and hits - singles:
                    first_pair = (i, j, min(hits - singles))
                joined.update(hits)

    counts = independent_counts(prime, omega)
    assert counts[:4] == [0] * 4 and counts[4] % (2 * N) == 0
    assert stats["regular"] + stats["singular"] == len(anchors) ** 2
    total_orbits = counts[4] // (2 * N)
    new = joined - singles
    mixed_new = {word for word in new if any(word[::2]) and any(word[1::2])}
    assert len(singles | joined) <= total_orbits
    print(
        prime,
        omega,
        len(anchors),
        stats["single_hits"],
        stats["regular"],
        stats["pair_hits"],
        total_orbits,
        len(singles),
        len(joined),
        len(new),
        len(mixed_new),
        len(pure),
        stats["lookups"],
        stats["filter_hits"],
        stats["exact_lines"],
        stats["ratios"],
        flush=True,
    )
    if first_pair:
        i, j, word = first_pair
        terms = tuple((k, c) for k, c in enumerate(word) if c)
        print("  first pair reaching another orbit", i, j, terms, flush=True)
    return (
        len(anchors),
        stats["single_hits"],
        stats["regular"],
        stats["pair_hits"],
        total_orbits,
        len(singles),
        len(joined),
        len(new),
        len(mixed_new),
        len(pure),
    )


if __name__ == "__main__":
    filters, small_arms = filter_tables()
    words = sum(2**k * comb(M, k) for k in range(1, 5)) + 2 * M
    print(
        "ambient heavy words through four",
        words,
        "distinct keys by exact energy",
        [len(z) for z in filters[1:]],
        flush=True,
    )
    print(
        "p omega anchors single_hits regular_pairs pair_hits total_orbits "
        "single_orbits pair_orbits new_orbits new_mixed pure_normalized lookups filter_hits "
        "exact_lines exact_ratios",
        flush=True,
    )
    expected = (
        (146, 3, 21166, 0, 22, 3, 0, 0, 0, 0),
        (120, 2, 14280, 450, 28, 2, 3, 3, 0, 15),
        (129, 0, 16510, 0, 21, 0, 0, 0, 0, 0),
        (139, 5, 19174, 328, 25, 3, 3, 3, 0, 15),
        (128, 1, 16256, 208, 24, 1, 1, 1, 0, 5),
        (128, 3, 16256, 160, 25, 3, 1, 1, 0, 5),
    )
    for p, row in zip(PANEL, expected):
        assert run(p, filters, small_arms) == row
