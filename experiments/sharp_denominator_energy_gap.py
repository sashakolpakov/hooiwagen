"""Exact finite checks for SHARP_DENOMINATOR_ENERGY_GAP.md. Standard Python."""

from itertools import product
from math import isqrt

from single_check_ternary_shell import jacobi_coefficients


def shift(word):
    return (-word[-1],) + word[:-1]


def image_order(columns, modulus):
    """Generate the finite additive group directly, without assuming a field."""
    zero = (0,) * len(columns[0])
    group = {zero}
    for column in columns:
        if tuple(a % modulus for a in column) in group:
            continue
        multiples = [tuple((i * a) % modulus for a in column) for i in range(modulus)]
        group = {tuple((a + b) % modulus for a, b in zip(t, u))
                 for t in group for u in multiples}
    return len(group)


def check_word(tracks, modulus):
    n = len(tracks[0])
    columns = []
    rotated = list(tracks)
    for _ in range(n):
        columns.append(tuple(x for track in rotated for x in track))
        rotated = [shift(track) for track in rotated]
    index = image_order(columns, modulus)
    total_sq = sum(x*x for row in tracks for x in row)
    if 1 < index <= 2**n:
        assert index ** (4 * total_sq) >= 2 ** (n * modulus**2)
    if index == 1:
        return False, False
    h = 1
    while h <= n:
        e = n // h
        lower_index = image_order(columns[::e], modulus)
        blocks = sum(any(track[j] % modulus for track in tracks for j in range(i, n, e))
                     for i in range(e))
        assert lower_index ** e <= index ** blocks
        h *= 2
    in_range = index <= 2**n
    equality = in_range and index ** (4 * total_sq) == 2 ** (n * modulus**2)
    return in_range, equality


def small_words():
    for n, modulus in ((4, 2), (4, 3), (4, 4), (4, 5), (4, 6), (8, 2)):
        checked = equal = 0
        digits = range(-(modulus // 2), (modulus - 1) // 2 + 1)
        for word in product(digits, repeat=n):
            counted, tight = check_word([word], modulus)
            checked += counted
            equal += tight
        print(f"n={n}, modulus={modulus}: {checked} in range, {equal} equalities")
    multi = 0
    for word in product((-1, 0), repeat=8):
        counted, _ = check_word([word[:4], word[4:]], 2)
        multi += counted
    print(f"n=4, two tracks mod 2: {multi} in range")


def sharp_examples():
    for n in (2, 4, 8, 16, 32, 64, 128):
        d = 1
        while d <= n:
            word = [int(j % d == 0) for j in range(n)]
            xd = list(word)
            for _ in range(d):
                xd = shift(tuple(xd))
            assert [a - b for a, b in zip(word, xd)] == [2] + [0] * (n - 1)
            # The integral denominator generator acts by 1-X^d, with d
            # independent negacyclic cycles of determinant 2 apiece.
            assert sum(c*c for c in word) * d == n
            d *= 2
    print("Exact sharp examples through n=128 for every dyadic d dividing n")


def switch_example():
    n, p, omega = 1024, 12289, 1945
    assert all(p % k for k in range(2, isqrt(p)+1))
    assert pow(omega, n, p) == p - 1
    added = (1025, 1253)
    powers = [pow(omega, k, p) for k in range(2*n)]
    positions = {v: i for i, v in enumerate(powers)}
    inverse = pow(added[0], -1, 2*n)
    triples = []
    # Divide a signed triple by one of its terms. Fix that term to 1 and
    # derive the third exponent from the first check by discrete log lookup.
    for i in range(1, 2*n):
        value = (-1 - powers[added[0]*i % (2*n)]) % p
        if value not in positions:
            continue
        j = inverse * positions[value] % (2*n)
        if not i < j or len({0, i % n, j % n}) != 3:
            continue
        if (1 + powers[added[1]*i % (2*n)] + powers[added[1]*j % (2*n)]) % p == 0:
            triples.append((0, i, j))
    assert (0, 1177, 1446) in triples
    shell = {tuple(sorted((k+t) % (2*n) for k in tri))
             for tri in triples for t in range(2*n)}
    # 4 E log_2(p^2)<n at E=3, proved using only integers.
    assert p**24 < 2**n
    a = jacobi_coefficients(n, p, omega)
    assert sum(c*c for c in a) == p
    vector = [0] * n
    for i in (0, 1177, 1446):
        for j, c in enumerate(a):
            k = (i+j) % (2*n)
            vector[k % n] += c if k<n else -c
    assert sum(c*c for c in vector) == 3*p
    checks = set(range(1, n, 2))
    for u in added:
        checks.remove(2*n - u)
        checks.add(u)
    assert all(sum(c * powers[(u*j) % (2*n)] for j,c in enumerate(vector)) % p == 0
               for u in checks)
    # At a primitive root no distinct signed basis vectors have opposite
    # evaluations, excluding every integer word of squared length 1 or 2.
    print(f"n={n}, p={p}, added roots {added}: {len(shell)} shortest words, q={3*p}, "
          f"{len(checks)} checks on one Jacobi witness")


if __name__ == "__main__":
    small_words()
    sharp_examples()
    switch_example()
