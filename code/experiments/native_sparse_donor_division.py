"""Blind signed-trinomial division in the original degree-32 native lattice."""

from itertools import combinations, combinations_with_replacement, product
from math import isqrt

import numpy as np
from flint import fmpz
from folded_anchor_windows import native_basis, reduce_rows
from native_cube_midpoint_pivot import rotate
from native_resolvent_pair_intersection import OMEGA, N, P, energy

ORDER = 3


def donor_bank():
    basis = reduce_rows(native_basis(N, P, OMEGA), 0.99)
    cap = min(map(energy, basis))
    donor_cap = 3 * cap // 2
    unique_donors = {}

    def add(word, description):
        if 0 < energy(word) <= donor_cap:
            key = min(tuple(rotate(word, j)) for j in range(2 * N))
            unique_donors.setdefault(key, (word, description))

    for i, word in enumerate(basis):
        add(tuple(word), (i, -1, 0))
    attempts = len(basis)
    for i, j in combinations_with_replacement(range(len(basis)), 2):
        for shift in range(2 * N):
            word = tuple(a + b for a, b in zip(basis[i], rotate(basis[j], shift)))
            add(word, (i, j, shift))
            attempts += 1
    return cap, donor_cap, list(unique_donors.values()), attempts


def divisors():
    # Rotation and a sign can put one term at position zero with coefficient +1.
    # Some other equivalent factors can remain. Every written trial is charged.
    for size in range(1, ORDER + 1):
        for sites in combinations(range(1, N), size - 1):
            for signs in product((-1, 1), repeat=size - 1):
                yield ((0, 1), *zip(sites, signs))


def split_prime():
    # All tested factors have nonzero norm of magnitude at most 3^(N/2).
    # A larger auxiliary split prime therefore has no singular divisor trial.
    bound = ORDER ** (N // 2)
    prime = (bound // (2 * N) + 1) * (2 * N) + 1
    while not fmpz(prime).is_prime():
        prime += 2 * N
    # The matrix products below use exact signed 64-bit arithmetic on this fixture.
    assert N * prime**2 < (1 << 63)
    for base in range(2, prime):
        root = pow(base, (prime - 1) // (2 * N), prime)
        if pow(root, N, prime) == prime - 1:
            return prime, root
    raise AssertionError("split prime must have a primitive root of order 2N")


def multiply(word, divisor):
    return tuple(
        sum(sign * rotated for rotated, (_, sign) in zip(row, divisor))
        for row in zip(*(rotate(word, place) for place, _ in divisor))
    )


def search():
    cap, donor_cap, bank, attempts = donor_bank()
    prime, generator = split_prime()
    radius = isqrt(cap)
    inv_degree = pow(N, -1, prime)
    roots = tuple(pow(generator, 2 * j + 1, prime) for j in range(N))
    eval_matrix = np.array(
        [[pow(root, j, prime) for j in range(N)] for root in roots], dtype=np.int64
    )
    first_column = np.array([inv_degree] * N, dtype=np.int64)
    inv_transform = np.array(
        [
            [inv_degree * pow(root, -j, prime) % prime for j in range(1, N)]
            for root in roots
        ],
        dtype=np.int64,
    )
    evaluations = np.array([word for word, _ in bank], dtype=np.int64) @ eval_matrix.T
    evaluations %= prime
    forms = tuple(divisors())
    membership_weights = tuple(pow(OMEGA, j, P) for j in range(N))
    words_by_size = [set() for _ in range(ORDER)]
    witness = None
    first_survivors = energy_survivors = exact_checks = 0
    for factor in forms:
        values = [
            sum(sign * int(row[place]) for place, sign in factor) % prime
            for row in eval_matrix
        ]
        inverses = np.array([pow(v, -1, prime) for v in values], dtype=np.int64)
        quotient_values = evaluations * inverses % prime
        constants = quotient_values @ first_column % prime
        constants = (constants + prime // 2) % prime - prime // 2
        eligible = np.flatnonzero(np.abs(constants) <= radius)
        first_survivors += len(eligible)
        tails = quotient_values[eligible] @ inv_transform % prime
        tails = (tails + prime // 2) % prime - prime // 2
        bounded = np.flatnonzero((np.abs(tails) <= radius).all(axis=1))
        for index in bounded:
            donor_index = int(eligible[index])
            word = (int(constants[donor_index]), *map(int, tails[index]))
            q = energy(word)
            if not 0 < q <= cap:
                continue
            energy_survivors += 1
            exact_checks += 1
            donor, description = bank[donor_index]
            if multiply(word, factor) != donor:
                continue
            if sum(a * b for a, b in zip(word, membership_weights)) % P:
                continue
            canonical = min(tuple(rotate(word, j)) for j in range(2 * N))
            words_by_size[len(factor) - 1].add(canonical)
            if witness is None or q < witness[0]:
                witness = (q, energy(donor), description, factor, word)
    results = (
        cap,
        donor_cap,
        attempts,
        len(bank),
        prime,
        len(forms),
        len(forms) * len(bank),
        first_survivors,
        energy_survivors,
        exact_checks,
    )
    print(
        "LLL cap, donor cutoff, attempts, donors, auxiliary prime, factors, "
        f"total pairs, pivot survivors, energy survivors, exact checks {results}"
    )
    print(
        "Original attainable energies by divisor support",
        [sorted(map(energy, block)) for block in words_by_size],
    )
    print("Best witness", witness)
    assert results == (199, 298, 33824, 386, 43047617, 1923, 742278, 43676, 9, 9)
    assert witness is not None
    assert witness[:3] == (190, 292, (12, 19, 56))
    assert [min(map(energy, block), default=cap) for block in words_by_size] == [
        199,
        199,
        190,
    ]


if __name__ == "__main__":
    search()
