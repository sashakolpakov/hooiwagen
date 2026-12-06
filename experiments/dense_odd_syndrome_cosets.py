"""Exact finite cosets, graph minimum and size-biased counting certificates."""

from itertools import combinations, combinations_with_replacement, product
from math import comb


def rows(n, p, omega, k):
    assert pow(omega, n, p) == p - 1
    return [tuple(pow(omega, (2*j+1)*i, p) for j in range(k)) for i in range(n)]


def syndrome(checks, support, p):
    return tuple(sum(checks[i][j] for i in support) % p for j in range(len(checks[0])))


def dense_example():
    n, p = 128, 257
    checks = rows(n, p, 3, 2)
    pairs = {syndrome(checks, pair, p): pair for pair in combinations(range(n), 2)}
    assert len(pairs) == comb(n, 2)
    c = (40, 137)
    words = set()
    for a, pair in pairs.items():
        other = pairs.get(tuple((x-y) % p for x, y in zip(c, a)))
        if other and set(pair).isdisjoint(other):
            words.add(tuple(sorted(pair + other)))
    assert len(words) == 169
    patterns = {(0 in s, 1 in s) for s in words}
    assert len(patterns) == 4
    print(f"degree={n} checks=2 center={c} weight_four_words={len(words)} patterns={len(patterns)}")


def marker_example():
    n, p, k = 128, 257, 4
    checks = rows(n, p, 3, k)
    c = (76, 6, 64, 146)
    for support in [(13, 66, 111, 117, 118), (1, 22, 26, 82, 122)]:
        assert syndrome(checks, support, p) == c
    units = [tuple(sign*x % p for x in row) for row in checks for sign in (-1, 1)]
    terms = [(0,)*k] + units
    lee_two = {tuple((a+b) % p for a, b in zip(x, y))
               for x, y in combinations_with_replacement(terms, 2)}
    assert all(tuple((a-b) % p for a, b in zip(c, y)) not in lee_two for y in lee_two)
    two_unit_tags = {tuple((a*x+b*y) % p for x, y in zip(checks[i], checks[j])): ((i,a),(j,b))
                     for i, j in combinations(range(n), 2)
                     for a, b in product((-1, 1), repeat=2)}
    energy_two = {(0,)*k} | set(units) | two_unit_tags.keys()
    assert all(tuple(a*b % p for a, b in zip(c, y)) not in energy_two for y in two_unit_tags)
    # With no word of Lee weight four or less, energy five requires five
    # distinct signed units. Split these into a triple and a pair.
    words = set()
    triple_signs = tuple(product((-1, 1), repeat=3))
    for i, j, l in combinations(range(n), 3):
        first, second, third = checks[i], checks[j], checks[l]
        for a, b, d in triple_signs:
            residual = tuple((v-a*x-b*y-d*z) % p for v, x, y, z in zip(c, first, second, third))
            pair = two_unit_tags.get(residual)
            if pair and all(pos not in (i,j,l) for pos, _ in pair):
                words.add(tuple(sorted(pair + ((i,a),(j,b),(l,d)))))
    assert len(words) == 4
    print(f"degree={n} checks={k} center={c} tag_weight=3 squared_minimum=8 "
          f"two_unit_tags_excluded={len(two_unit_tags)} graph_minimizers={2*n*len(words)}")


def counting_example(n, p, k, h, weight, floor_bits, shattering):
    # Proth's theorem gives a primality certificate for both supplied primes.
    power = (p-1) & -(p-1)
    assert (p-1)//power < power and (p-1) % (2*n) == 0
    assert any(pow(a, (p-1)//2, p) == p-1 for a in range(2, 100))
    lower = comb(n, h) // (2*p**k)
    assert lower >= 1 << floor_bits
    assert sum(comb(n, j) for j in range(shattering)) < lower
    print(f"degree={n} prime={p} checks={k} radius_squared={h} "
          f"fiber_size_at_least=2^{floor_bits} shattering_at_least={shattering}")
    if weight:
        assert 2*weight > h and weight+h <= 2*k
        r = h-weight
        ball = sum(2**j * comb(n, j) * comb(r, j) for j in range(r+1))
        bad_numerator = 4*comb(n, 2)*ball
        assert (bad_numerator << 454) < comb(n-h+k, k)
        print("two_unit_tag_failure_probability < 2^-454")


if __name__ == "__main__":
    dense_example()
    marker_example()
    counting_example(2**15, 65537, 32, 62, 0, 132, 11)
    counting_example(2**40, 6*2**40+1, 40, 51, 27, 115, 3)
