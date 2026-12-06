"""Recover physical marks using only shifted unmarked energy counts."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import isqrt


@cache
def digit_ratio(cap, order, signed):
    """Coefficients of a marked (or deleted) digit divided by its ordinary factor."""
    positive = range(1, isqrt(cap) + 1)
    nonzero = list(positive)
    if signed:
        nonzero += [-a for a in positive]
    ratio = [Counter() for _ in range(cap + 1)]
    if order is None:  # Delete the site: numerator is 1.
        ratio[0][0] = 1
    else:
        for a in [0, *nonzero]:
            ratio[a*a][a] += a**order
    for energy in range(1, cap + 1):
        for a in nonzero:
            if a*a <= energy:
                for u, weight in ratio[energy-a*a].items():
                    ratio[energy][u+a] -= weight
    return tuple((d, u, weight) for d, row in enumerate(ratio)
                 for u, weight in row.items() if weight)


def modified_count(read, energy, residue, prime, factors, signed=False):
    """read(e,s) is solely an unmarked histogram query."""
    terms = Counter({(0, 0): 1})
    for site_value, order in factors:
        new_terms = Counter()
        for (used, shift), count in terms.items():
            for d, u, weight in digit_ratio(energy-used, order, signed):
                key = (used+d, (shift+site_value*u) % prime)
                new_terms[key] += count * weight
        terms = new_terms
    return sum(weight*read(energy-d, (residue-shift) % prime)
               for (d, shift), weight in terms.items() if weight)


def unmarked_table(sites, prime, cap, signed=False):
    rows = [Counter() for _ in range(cap+1)]
    rows[0][0] = 1
    for site in sites:
        following = [Counter() for _ in rows]
        for e, row in enumerate(rows):
            limit = isqrt(cap-e)
            for a in range(-limit if signed else 0, limit+1):
                for key, count in row.items():
                    following[e+a*a][(key+site*a) % prime] += count
        rows = following
    return rows


def compare_directly():
    sites, prime, cap = (1, 3, 9), 41, 10
    comparisons = 0
    for signed in (False, True):
        rows = unmarked_table(sites, prime, cap, signed)
        @cache
        def read(e, s):
            return rows[e][s]
        for orders in [(None, 1, 2), (2, None, 0), (0, 3, 1)]:
            factors = [(a, m) for a, m in zip(sites, orders) if m != 0]
            reference = Counter()
            limit = isqrt(cap)
            for word in product(range(-limit if signed else 0, limit+1), repeat=len(sites)):
                e = sum(a*a for a in word)
                if e > cap:
                    continue
                weight = 1
                for a, m in zip(word, orders):
                    weight *= (a == 0) if m is None else a**m
                reference[e, sum(a*v for a, v in zip(word, sites)) % prime] += weight
            for e in range(cap+1):
                for s in range(prime):
                    got = modified_count(read, e, s, prime, factors, signed)
                    assert got == reference[e, s]
                    comparisons += 1
    return comparisons


def recover_collision():
    n, prime, omega, cap = 16, 1153, 194, 2
    sites = [pow(omega, i, prime) for i in range(n)]
    rows = unmarked_table(sites, prime, cap)
    @cache
    def read(e, s):
        return rows[e][s]
    def at(s, *marks):
        factors = [(sites[0], None)] + [(sites[i], m) for i, m in Counter(marks).items()]
        return modified_count(read, cap, s, prime, factors)
    # This small-fixture scan independently checks the readout; the general
    # state-preparation algorithm obtains the matching residue by interval mass.
    key = next(s for s in range(prime) if at(s) >= 2)
    words = set()
    for i in range(1, n):
        first = at(key, i)
        if first:
            row = [at(key, i, j) for j in range(1, n)]
            assert all(v % first == 0 for v in row)
            words.add((0, *(v//first for v in row)))
    assert len(words) == at(key) == 2
    a, b = words
    diff = tuple(x-y for x, y in zip(a, b))
    assert sum(x*x for x in diff) == 4
    assert sum(x*v for x, v in zip(diff, sites)) % prime == 0
    for k in (1, 2, 3):
        assert all(sum(sign*v for sign, v in zip(signs, values)) % prime
                   for values in combinations(sites, k) for signs in product((-1, 1), repeat=k))
    supports = sorted(tuple(i for i,v in enumerate(w) if v) for w in words)
    return key, supports, read.cache_info().currsize


if __name__ == "__main__":
    print("Direct signed and nonnegative marked-bin comparisons:", compare_directly())
    key, supports, reads = recover_collision()
    print(f"n=16: selected key {key}, supports {supports}, energy 4, {reads} distinct unmarked queries")
