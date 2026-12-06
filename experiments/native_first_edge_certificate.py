"""Verify native split-prime examples where every minimum has first-edge ratio > sqrt(e).

Run with Python and python-flint. The degree-64 input came from a scan of split
primes. The degree-128 input was selected retrospectively by screening four-
and five-term polynomials at the complex embeddings, then factoring the norms
of promising words. With NumPy sampling seed 123, the 92nd five-term batch
contained 1+X+X^10+X^14+X^106. Its norm has prime factors 257, 40193,
5726209 and 6394600193. The last is in the target interval and the chosen
root is a zero of the word. These examples make no frequency claim.

The certificate below uses only the displayed instances, integer enumeration
and exact resultants. The supplied representative is checked after the search.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial

from flint import fmpz, fmpz_poly


def signed_parts(powers, prime, size):
    """Group increasing signed supports away from the pinned site by residue."""
    groups = {}
    for sites in combinations(range(1, len(powers)), size):
        for signs in product((-1, 1), repeat=size):
            record = tuple(zip(sites, signs))
            residue = sum(sign * powers[site] for site, sign in record) % prime
            groups.setdefault(residue, []).append(record)
    assert sum(map(len, groups.values())) == 2**size * comb(len(powers) - 1, size)
    return groups


def pinned_shells(n, prime, root):
    """List every native word through five up to pinning a unit coefficient to +1."""
    powers = [pow(root, i, prime) for i in range(n)]
    parts = [signed_parts(powers, prime, size) for size in range(3)]
    shells = []
    for energy in range(1, 6):
        left_size = (energy - 1) // 2
        right_size = energy - 1 - left_size
        matches = set()
        for residue, left_group in parts[left_size].items():
            right_group = parts[right_size].get((-1 - residue) % prime, ())
            for left in left_group:
                for right in right_group:
                    if not left or not right or left[-1][0] < right[0][0]:
                        matches.add(((0, 1),) + left + right)

        # At four a single double has no unit coefficient to pin. At five
        # a mixed word has exactly one unit coefficient, which can be pinned.
        if energy == 4:
            assert all(2 * value % prime for value in powers)
        if energy == 5:
            for i in range(1, n):
                for digit in (-2, 2):
                    if (1 + digit * powers[i]) % prime == 0:
                        matches.add(((0, 1), (i, digit)))
        shells.append(matches)
    return shells


def coefficients(n, support):
    word = [0] * n
    for i, digit in support:
        word[i] = digit
    return tuple(word)


def verify(n, prime, root, support, expected_norm, expected_child):
    assert fmpz(prime).is_prime() and pow(root, n, prime) == prime - 1
    shells = pinned_shells(n, prime, root)
    counts = list(map(len, shells))
    assert counts == [0, 0, 0, 0, 5] and support in shells[-1]
    word = coefficients(n, support)
    shift = word
    orbit = set()
    for _ in range(2 * n):
        orbit.add(shift)
        shift = (-shift[-1],) + shift[:-1]
    assert len(orbit) == 2 * n and shift == word
    assert {coefficients(n, entry) for entry in shells[-1]} == {
        v for v in orbit if v[0] == 1
    }

    # The even coefficients of f*fbar form A*Abar+B*Bbar for f=A(X²)+X B(X²).
    # A signed rotation leaves f*fbar unchanged, so this prices the whole orbit.
    x = fmpz_poly([0, 1])
    f = fmpz_poly(list(word))
    fbar = fmpz_poly([word[0]] + [-a for a in word[:0:-1]])
    profile = (f * fbar) % (x**n + 1)
    m = n // 2
    child = int((x**m + 1).resultant(fmpz_poly([profile[2*j] for j in range(m)])))
    norm = abs(int((x**n + 1).resultant(f)))
    assert (norm, child) == (expected_norm, expected_child)
    assert child**2 * 32**m > norm**2 * 87**m
    print(f"PASS n={n} p={prime} pinned={counts} minima={len(orbit)} "
          f"delta^{m}={child}/{norm}")


if __name__ == "__main__":
    # Bound the series for e by a geometric tail starting at 1/7!.
    assert sum(Fraction(1, factorial(i)) for i in range(7)) + Fraction(
        8, 7 * factorial(7)
    ) < Fraction(87, 32)
    verify(64, 620161, 485473,
           ((0, 1), (4, 1), (15, -1), (24, 1), (46, 1)),
           2962643671937, 35827381298702339329)
    assert 2**32 < 6394600193 < 2**33
    verify(128, 6394600193, 2277866849,
           ((0, 1), (1, 1), (10, 1), (14, 1), (106, 1)),
           378237111323794174433537, 373481947529429498680049902698141931009)
