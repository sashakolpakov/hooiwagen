"""Check monomial-anchor isolation against complete four-dimensional source balls.

Run with python3 experiments/one_place_orbit_parity.py (standard library).
"""

from collections import Counter
from itertools import product
from math import isqrt


def norm(word):
    return sum(x * x for x in word)


def evaluate(word, root, prime):
    return sum(x * pow(root, j, prime) for j, x in enumerate(word)) % prime


def fixture(bound, hash_prime, hash_root):
    n = 4
    native_prime, native_root = 17, 2
    assert pow(native_root, n, native_prime) == native_prime - 1
    assert pow(hash_root, n, hash_prime) == hash_prime - 1
    weight, cap = bound + 1, 2 * bound + 1
    radius = isqrt(cap)
    source = [
        x for x in product(range(-radius, radius + 1), repeat=n)
        if norm(x) <= cap and evaluate(x, native_root, native_prime) == 0
    ]
    population = Counter(
        evaluate(x, hash_root, hash_prime)
        for x in source if 0 < norm(x) <= bound
    )
    anchors = [u for u in product(range(-1, 2), repeat=n) if weight * norm(u) <= cap]
    homogeneous_grades = Counter(
        norm(x) for x in source if evaluate(x, hash_root, hash_prime) == 0
    )
    homogeneous = homogeneous_grades.total()
    assert (homogeneous - 1) % (2 * n) == 0

    observed = []
    mixed_targets = 0
    for b in range(hash_prime):
        anchored_grades = Counter(
            norm(x) + weight * norm(u) for x in source for u in anchors
            if norm(x) + weight * norm(u) <= cap
            and (evaluate(x, hash_root, hash_prime) -
                 b * evaluate(u, hash_root, hash_prime)) % hash_prime == 0
        )
        count = anchored_grades.total()
        assert (count - 1) % (2 * n) == 0
        difference = (count - 1) // (2 * n) - (homogeneous - 1) // (2 * n)
        assert difference - (b == 0) == population[b]
        combined = sum(a * z for i, a in anchored_grades.items()
                       for j, z in homogeneous_grades.items() if i + j <= cap)
        mixed = combined - count - homogeneous + 1
        assert mixed % ((2 * n) ** 2) == 0
        mixed_targets += mixed > 0
        bit = ((combined - 1) // (2 * n) - (b == 0)) % 2
        assert bit == population[b] % 2
        observed.append(bit)
    singleton_targets = sum(count == 1 for count in population.values())
    print(f"p={hash_prime}, root={hash_root}, B={bound}: {population.total()} nonzero words, "
          f"{singleton_targets} singleton targets, {sum(observed)} odd targets "
          f"out of {hash_prime}, homogeneous ball {homogeneous}, "
          f"targets with mixed words {mixed_targets}")


if __name__ == "__main__":
    for bound in (4, 5, 8):
        fixture(bound, 73, 10)
    for bound in (8, 12, 20):
        fixture(bound, 17, 8)
