"""Certify a native first shell and an everywhere locally soluble scalar below it.

The lower-field ideal-order certificate uses just a resultant and a Hensel lift.
The search through energy six uses the existing exact conductor fiber pricer.
"""
from itertools import combinations, product

import numpy as np
from flint import fmpz_mat, fmpz_poly

from extension_fiber_pricing import BoundedCVP, evaluate, prime64


DEGREE = 128
LOWER_DEGREE = 32
PRIME = 5233184513
ROOT = 3567123032

# Coefficients of a generator of the seventeenth power of the designated
# lower-field prime. The replay verifies this certificate without class tables.
GENERATOR = (
    65157, 113188, -80397, -42162, -38779, 40258, 102843, -64808,
    -45769, -55879, 6498, 78918, -45164, -60514, -5846, 37591,
    40784, -23626, -64791, 2565, 49601, 75440, -77033, -51980,
    40446, 43310, 93565, -104650, 14437, -12274, 76485, 113433,
)


def certify_scalar(lower_root):
    m = LOWER_DEGREE
    x = fmpz_poly([0, 1])
    cyclotomic = x**m + 1
    profile = fmpz_poly([5])
    for lag, sign in ((1, -1), (3, 1), (10, 1)):
        profile += sign * (x**lag - x**(m-lag))
    assert int(profile[0]) == 5 and int(profile(lower_root)) % PRIME == 0
    assert cyclotomic.resultant(profile) == PRIME**2
    # The columns are multiplication by h in the orthonormal power basis.
    columns = [(profile*x**j) % cyclotomic for j in range(m)]
    gram = fmpz_mat([[col[i] for col in columns] for i in range(m)])
    assert gram == gram.transpose()
    for k in range(1, m + 1):
        minor = fmpz_mat([[gram[i, j] for j in range(k)] for i in range(k)])
        assert minor.det() > 0


def certify_ideal_power(lower_root):
    m = LOWER_DEGREE
    lifted = lower_root
    modulus = PRIME
    for _ in range(1, 17):
        next_modulus = modulus * PRIME
        derivative = m * pow(lifted, m-1, PRIME) % PRIME
        error = (pow(lifted, m, next_modulus) + 1) % next_modulus
        assert error % modulus == 0
        digit = -(error // modulus) * pow(derivative, -1, PRIME) % PRIME
        lifted += digit * modulus
        modulus = next_modulus
    assert pow(lifted, m, modulus) == modulus-1
    assert evaluate(GENERATOR, lifted, modulus) == 0
    x = fmpz_poly([0, 1])
    assert (x**m + 1).resultant(fmpz_poly(list(GENERATOR))) == modulus


def certify_first_shell():
    m = DEGREE // 2
    correction = BoundedCVP(m, PRIME, ROOT**2 % PRIME)
    assert correction.price(0, 6) is None
    counts = []
    for energy in (1, 2, 3):
        reps = correction.orbit_representatives(energy)
        for _, residue in reps:
            assert correction.price(-ROOT * residue % PRIME, 6-energy) is None
        counts.append(len(reps))
    assert counts == [1, 63, 2604]
    word = [0] * DEGREE
    for j in (0, 27, 40, 118, 120, 126):
        word[j] = 1
    word[48] = -1
    assert sum(x*x for x in word) == 7
    assert evaluate(word, ROOT, PRIME) == 0
    x = fmpz_poly([0, 1])
    norm = int((x**DEGREE + 1).resultant(fmpz_poly(word)))
    assert norm % PRIME == 0 and (norm // PRIME) % PRIME != 0
    print(f"minimum 7; excluded cap 6 with 1 pure and {sum(counts)} mixed prices")
    print(f"winning word has absolute norm {norm} and p-valuation 1")


def canonical_rotation(word):
    rotations = []
    for _ in word:
        rotations.extend((word, tuple(-c for c in word)))
        word = (-word[-1],) + word[:-1]
    return min(rotations)


def check_every_minimum():
    # Every energy-seven word has a unit digit. Rotate and sign it to x[0]=1.
    # The six remaining units at distinct sites split into two disjoint triples.
    powers = np.array([pow(ROOT, j, PRIME) for j in range(DEGREE)], dtype=np.int64)
    sites = np.array(list(combinations(range(1, DEGREE), 3)), dtype=np.int16)
    triples = np.concatenate([sites * np.array(signs, dtype=np.int16)
                              for signs in product((-1, 1), repeat=3)])
    values = np.sum(np.sign(triples) * powers[np.abs(triples)], axis=1) % PRIME
    order = values.argsort()
    ordered = values[order]
    targets = (-1-values) % PRIME
    lo = np.searchsorted(ordered, targets)
    hi = np.searchsorted(ordered, targets, side="right")
    anchored = set()
    for i in np.flatnonzero(lo < hi):
        for j in order[lo[i]:hi[i]]:
            six = tuple(map(int, triples[i])) + tuple(map(int, triples[j]))
            if len({abs(k) for k in six}) == 6:
                anchored.add(tuple(sorted(six)))
    # The other digit pattern has one digit of magnitude two and three units.
    # After the same pin, two unit sites and the double site remain.
    pairs = {}
    for i, j in combinations(range(1, DEGREE), 2):
        for a, b in product((-1, 1), repeat=2):
            residue = (a*int(powers[i]) + b*int(powers[j])) % PRIME
            pairs.setdefault(residue, []).append((a*i, b*j))
    for i in range(1, DEGREE):
        for sign in (-1, 1):
            target = (-1 - 2*sign*int(powers[i])) % PRIME
            assert all(i in (abs(a), abs(b)) for a, b in pairs.get(target, ()))
    orbits = set()
    for six in anchored:
        word = [0] * DEGREE
        word[0] = 1
        for k in six:
            word[abs(k)] = 1 if k > 0 else -1
        assert evaluate(word, ROOT, PRIME) == 0
        orbits.add(canonical_rotation(tuple(word)))
    assert len(anchored) == 70 and len(orbits) == 10
    x = fmpz_poly([0, 1])
    for word in orbits:
        norm = int((x**DEGREE + 1).resultant(fmpz_poly(list(word))))
        assert norm % PRIME == 0 and (norm // PRIME) % PRIME != 0
    print("all 10 signed-rotation orbits of minima have p-valuation exactly 1")


def main():
    assert prime64(PRIME) and pow(ROOT, DEGREE, PRIME) == PRIME-1
    assert 2**(DEGREE//4) <= PRIME < 2**(DEGREE//4+1)
    lower_root = pow(ROOT, DEGREE//LOWER_DEGREE, PRIME)
    certify_scalar(lower_root)
    certify_ideal_power(lower_root)
    certify_first_shell()
    check_every_minimum()
    print("positive scalar of trace average 5, real norm p, ideal power 17 verified")


if __name__ == "__main__":
    main()
