"""Verify the complete first shells in FULL_CONDUCTOR_MINIMA_ON_SPLIT_PRIMES.md."""

from collections import Counter
from itertools import combinations
from math import isqrt


def is_prime(value):
    return value >= 2 and all(value % d for d in range(2, isqrt(value) + 1))


def has_odd_profile_coefficient(exponents, degree):
    coefficients = Counter()
    for j in exponents:
        for k in exponents:
            t = (j - k) % (2 * degree)
            coefficients[t % degree] += 1 if t < degree else -1
    return any(t % 2 and c for t, c in coefficients.items())


def normalized_words(roots, root_indices, prime, weight):
    degree = len(roots) // 2
    for initial in combinations(range(1, 2 * degree), weight - 2):
        last = root_indices.get((-1 - sum(roots[i] for i in initial)) % prime)
        if last is None or last <= initial[-1]:
            continue
        word = (0, *initial, last)
        if len({i % degree for i in word}) == weight:
            yield word


def verify(degree, prime, root, grade, witness):
    assert degree & (degree - 1) == 0 and grade in (3, 4)
    assert is_prime(prime) and pow(root, degree, prime) == prime - 1
    assert prime ** (4 * grade) < 2**degree
    roots = [1]
    for _ in range(1, 2 * degree):
        roots.append(roots[-1] * root % prime)
    root_indices = {value: index for index, value in enumerate(roots)}
    assert len(root_indices) == 2 * degree
    for weight in range(3, grade):
        assert not any(normalized_words(roots, root_indices, prime, weight))
    winning = set(normalized_words(roots, root_indices, prime, grade))
    assert witness in winning and len(winning) == grade
    assert all(has_odd_profile_coefficient(w, degree) for w in winning)
    print(f"n={degree} p={prime} minimum={grade} "
          f"root_orbits={len(winning) // grade} profile_degree={degree // 2}")


if __name__ == "__main__":
    verify(512, 285697, 12151, 3, (0, 8, 689))
    verify(512, 134275073, 119534847, 4, (0, 34, 71, 262))
    verify(1024, 1054721, 93996, 3, (0, 17, 192))
    verify(1024, 1073750017, 180790047, 4, (0, 3, 1400, 1468))
