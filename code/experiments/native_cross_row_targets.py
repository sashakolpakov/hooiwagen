"""Measure the affine cross-row bank on the native grade 1+at-most-4 branch."""

from collections import defaultdict
from itertools import combinations
from math import log2


def small_words(dimension):
    """All signed words of l1 length at most two, in sparse coordinates."""
    yield ()
    for i in range(dimension):
        for sign in (-1, 1):
            yield ((i, sign),)
            yield ((i, 2 * sign),)
    for i, j in combinations(range(dimension), 2):
        for sign_i in (-1, 1):
            for sign_j in (-1, 1):
                yield ((i, sign_i), (j, sign_j))


def evaluate(word, site, prime):
    return sum(c * pow(site, i, prime) for i, c in word) % prime


def combine(left, right):
    result = dict(left)
    for i, c in right:
        result[i] = result.get(i, 0) + c
    return tuple(sorted((i, c) for i, c in result.items() if c))


def mixed_candidates(dimension, theta, omega, prime):
    # A signed root rotation normalizes the grade-one component to b=1.
    records = [(word, evaluate(word, theta, prime)) for word in small_words(dimension)]
    by_residue = defaultdict(list)
    for word, key in records:
        by_residue[key].append(word)
    candidates = set()
    matches = 0
    for left, key in records:
        for right in by_residue.get((-omega - key) % prime, ()):
            matches += 1
            word = combine(left, right)
            if sum(c * c for _, c in word) <= 4:
                assert (evaluate(word, theta, prime) + omega) % prime == 0
                candidates.add(word)
    return sorted(candidates), len(records), matches


def cross_sites(word, dimension, theta, omega, prime, cap):
    # d*omega*theta^h is the rotated b term. The additive term is e*omega^l.
    first = {
        d * omega * pow(theta, h, prime) % prime: (d, h)
        for d in range(1, cap + 1)
        for h in range(2 * dimension)
    }
    offset = {
        e * pow(omega, ell, prime) % prime: (e, ell)
        for e in range(1, cap + 1)
        for ell in range(4 * dimension)
    }
    offset[0] = (0, 0)
    hits = {}
    probes = 0
    for j in range(1, 2 * dimension, 2):
        value = evaluate(word, pow(theta, j, prime), prime)
        for c in range(1, cap + 1):
            for key, (d, h) in first.items():
                probes += 1
                rest = (c * value - key) % prime
                if rest in offset:
                    e, ell = offset[rest]
                    assert (
                        c * value
                        - d * omega * pow(theta, h, prime)
                        - e * pow(omega, ell, prime)
                    ) % prime == 0
                    hits[j] = (c, d, h, e, ell)
                    break
            if j in hits:
                break
    return hits, probes


def main():
    n, prime, omega = 128, 6394600193, 2277866849
    m, theta = n // 2, omega * omega % prime
    assert pow(omega, n, prime) == prime - 1
    words, records, matches = mixed_candidates(m, theta, omega, prime)
    print(
        f"normalized mixed branch: records={records}, lookups={records}, "
        f"matches={matches}, distinct affordable words={len(words)}"
    )
    assert len(words) == 1
    (word,) = words
    energy = 1 + sum(c * c for _, c in word)
    print(f"a={word}, b=1, physical energy={energy}")
    assert energy == 5
    orbit = {omega * pow(theta, h, prime) % prime for h in range(2 * m)}
    zero = [
        j
        for j in range(1, 2 * m, 2)
        if evaluate(word, pow(theta, j, prime), prime) in orbit
    ]
    print(f"zero offset and unit slopes: sites={zero}")
    assert zero == [1]
    threshold = 1
    while prime ** (2 * threshold) <= 16**m:
        threshold += 1
    assert threshold == 4
    cap_sequence = (1, 2, 4, 8, 16, 32)
    for cap in cap_sequence:
        hits, probes = cross_sites(word, m, theta, omega, prime, cap)
        print(
            f"K={cap}: {probes} dictionary probes, sites={list(hits)}, "
            f"enough={len(set(hits) | {1}) >= threshold}"
        )
    assert sorted(hits) == [1, 5, 17, 47, 53, 65, 87, 93]
    print(f"certified (c,d,h,e,l) at final sites: {hits}")
    theta_bound = lambda z: 1 + 2 * z / (1 - z**3)
    exponents = [
        log2(theta_bound(3 / 8)) / 8 + 0.067310 * log2(8 / 3),
        0.19 * log2(theta_bound(1 / 4)) + 0.067310 * log2(4),
        0.5 * log2(theta_bound(1 / 22)) + 0.041 * log2(22),
    ]
    print("ball exponents:", [round(value, 8) for value in exponents])
    assert all(value < limit for value, limit in zip(exponents, (0.201, 0.248, 0.246)))


if __name__ == "__main__":
    main()
