"""Exact finite checks of the scalar orbit test for one split-place equation.

Run with Python 3: python3 experiments/split_check_orbit_symmetry.py
The transfer counts coefficient words. A second search constructs every actual
squared-length-three vector and partitions these vectors into scalar orbits.
"""

from itertools import combinations, product
from math import isqrt


def signed_axes(columns, prime):
    axes = {}
    for index, column in enumerate(columns, 1):
        for sign in (-1, 1):
            axes[sign * column % prime] = sign * index
    assert len(axes) == 2 * len(columns), "nonzero, distinct signed axes required"
    return axes


def act(word, multiplier, columns, axes, prime):
    images = []
    for axis in word:
        residue = columns[abs(axis) - 1] * (1 if axis > 0 else -1)
        images.append(axes[residue * multiplier % prime])
    return tuple(sorted(images, key=abs))


def stabilizer(row, roots, axes, prime):
    multipliers = set()
    inverse = pow(row[0], -1, prime)
    for weight in row:
        candidate = weight * inverse % prime
        if all(candidate * value % prime in axes for value in axes):
            multipliers.update(candidate * root % prime for root in roots)
    return multipliers


def triples(columns, prime):
    hits = set()
    for i, j, k in combinations(range(len(columns)), 3):
        for a, b, c in product((-1, 1), repeat=3):
            if (a * columns[i] + b * columns[j] + c * columns[k]) % prime == 0:
                hits.add((a * (i + 1), b * (j + 1), c * (k + 1)))
    return hits


def orbit_representatives(words, roots, columns, axes, prime):
    remaining = words.copy()
    representatives = set()
    while remaining:
        word = next(iter(remaining))
        orbit = {act(word, root, columns, axes, prime) for root in roots}
        assert len(orbit) == len(roots) and orbit <= remaining
        remaining.difference_update(orbit)
        representatives.add(min(orbit))
    return representatives


def transfer(columns, prime, cap):
    table = [[0] * prime for _ in range(cap + 1)]
    table[0][0] = 1
    for column in columns:
        new = [[0] * prime for _ in range(cap + 1)]
        for energy, old in enumerate(table):
            limit = isqrt(cap - energy)
            for digit in range(-limit, limit + 1):
                bucket = new[energy + digit * digit]
                shift = digit * column % prime
                for residue, count in enumerate(old):
                    bucket[(residue + shift) % prime] += count
        table = new
    return [bucket[0] for bucket in table]


def replay(degree, prime, omega, row, expected_orbits, expected_group, shells=None):
    roots = {pow(omega, power, prime) for power in range(2 * degree)}
    assert pow(omega, degree, prime) == prime - 1 and len(roots) == 2 * degree
    columns = [weight * pow(omega, j, prime) % prime for weight in row
               for j in range(degree)]
    axes = signed_axes(columns, prime)
    group = stabilizer(row, roots, axes, prime)
    words = triples(columns, prime)
    reps = orbit_representatives(words, roots, columns, axes, prime)
    assert len(reps) == expected_orbits and len(group) == expected_group
    print(f"n={degree} p={prime} row={row} stabilizer={len(group)} "
          f"minimum=3 words={len(words)} scalar_orbits={len(reps)}")

    if len(group) // len(roots) % 2 == 0:
        beta = next(u for u in group if u not in roots and u * u % prime in roots)
        assert pow(beta, 2 * degree, prime) == prime - 1
        pairs = set()
        for word in reps:
            image = act(word, beta, columns, axes, prime)
            other = min(act(image, root, columns, axes, prime) for root in roots)
            assert other in reps and other != word
            pairs.add(frozenset((word, other)))
        assert len(pairs) * 2 == len(reps)
        print(f"  independent pairs of shortest scalar orbits={len(pairs)}")

    if shells is not None:
        measured = transfer(columns, prime, len(shells) - 1)
        assert measured == shells and measured[3] == len(words)
        assert all(count % len(roots) == 0 for count in measured[1:])
        bits = [(sum(measured[1:k + 1]) // len(roots)) % 2
                for k in range(1, len(measured))]
        print(f"  shell counts={measured} prefix bits={bits}")


if __name__ == "__main__":
    replay(32, 257, 81, (1, 9), 20, 128,
           [1, 0, 0, 1280, 39680, 951040, 18685696, 309512064])
    replay(32, 257, 81, (1, 3), 20, 64,
           [1, 0, 0, 1280, 39872, 950592, 18675968, 309534336])
    replay(32, 449, 24, (1,), 1, 64)
    replay(64, 65537, 2469, (1,), 1, 128)
