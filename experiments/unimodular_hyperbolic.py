"""Exact finite checks of the E8 hyperbolic bases and Sidon projections.

The four-square routine below is exhaustive only for the small fixtures.
The construction's general expected-time bound uses Pollack--Treviño.
"""

from itertools import combinations, product
from math import gcd, isqrt

EDGES = [(i, i + 1) for i in range(6)] + [(2, 7)]
PAIR_MASKS = [5, 9, 18, 19, 33, 52, 85, 253]


def half_norm(x):
    return sum(c * c for c in x) - sum(x[i] * x[j] for i, j in EDGES)


def pairing(x, y):
    return half_norm([a + b for a, b in zip(x, y)]) - half_norm(x) - half_norm(y)


def two_basis(bits):
    basis = [[(mask >> i) & 1 for i in range(8)] for mask in PAIR_MASKS]
    for j in range(1, bits):
        step = 1 << j
        corrections = [[0] * 8 for _ in range(8)]
        for i, x in enumerate(basis):
            corrections[i ^ 1][i] = (half_norm(x) // step) % 2
            for k in range(i + 1, 8):
                error = pairing(x, basis[k]) - int((i ^ 1) == k)
                corrections[i ^ 1][k] = (error // step) % 2
        basis = [[(entry + step * sum(corrections[k][i] * basis[k][row]
                                     for k in range(8))) % (2 * step)
                  for row, entry in enumerate(x)] for i, x in enumerate(basis)]
    return basis


def four_squares(n):
    sums = {}
    for i in range(isqrt(n) + 1):
        for j in range(isqrt(n - i * i) + 1):
            sums[i * i + j * j] = (i, j)
    for q, pair in sums.items():
        if n - q in sums:
            return pair + sums[n - q]
    raise AssertionError("missing four-square representation")


def odd_basis(m):
    a, b, c, d = four_squares(m - 1)
    C = [[a, -b, -c, -d], [b, a, -d, c], [c, d, a, -b], [d, -c, b, a]]
    inv2 = pow(2, -1, m)
    result = []
    for i in range(4):
        unit = [int(j == i) for j in range(4)]
        col = [row[i] for row in C]
        for ordinary in (unit + col, [inv2 * x for x in unit + [-v for v in col]]):
            # Simple roots e_i-e_(i+1) for i<7 and (-1,-1,-1,1,1,1,1,1)/2.
            last = sum(ordinary)
            residual = [v - last * (-inv2 if j < 3 else inv2)
                        for j, v in enumerate(ordinary)]
            result.append([sum(residual[:j + 1]) % m for j in range(7)] + [last % m])
    return result


def hyperbolic_basis(modulus):
    power = modulus & -modulus
    odd = modulus // power
    if odd == 1:
        return two_basis(power.bit_length() - 1)
    if power == 1:
        return odd_basis(odd)
    small = two_basis(power.bit_length() - 1)
    large = odd_basis(odd)
    inverse = pow(power, -1, odd)
    return [[x + power * (((y - x) * inverse) % odd) for x, y in zip(a, b)]
            for a, b in zip(small, large)]


def cartan():
    H = [[2 * int(i == j) for j in range(8)] for i in range(8)]
    for i, j in EDGES:
        H[i][j] = H[j][i] = -1
    return H


def determinant(matrix):
    """Integer determinant by fraction-free elimination."""
    A = [row[:] for row in matrix]
    sign, previous = 1, 1
    for i in range(len(A) - 1):
        k = next((k for k in range(i, len(A)) if A[k][i]), None)
        if k is None:
            return 0
        if k != i:
            A[k], A[i] = A[i], A[k]
            sign *= -1
        pivot = A[i][i]
        for j in range(i + 1, len(A)):
            for k in range(i + 1, len(A)):
                num = A[j][k] * pivot - A[j][i] * A[i][k]
                assert num % previous == 0
                A[j][k] = num // previous
        previous = pivot
    return sign * A[-1][-1]


def check_modulus(m):
    E = hyperbolic_basis(m)
    G = cartan()
    assert gcd(determinant(E), m) == 1
    # Construct the entire exact Gram matrix independently of the lifting formulas.
    GE = [[sum(a * b for a, b in zip(row, col)) for row in G] for col in E]
    gram = [[sum(a * b for a, b in zip(x, gy)) for gy in GE] for x in E]
    for i in range(8):
        assert gram[i][i] % (2 * m) == 0
        for j in range(i + 1, 8):
            assert (gram[i][j] - int(j == (i ^ 1))) % m == 0
    # On each Boolean word in the computed basis compare the exact half-norm
    # with that of four abstract hyperbolic planes modulo m.
    for coeffs in product((0, 1), repeat=8):
        z = [sum(c * x[j] for c, x in zip(coeffs, E)) for j in range(8)]
        abstract = sum(coeffs[i] * coeffs[i + 1] for i in range(0, 8, 2))
        assert (half_norm(z) - abstract) % m == 0


def check_twisted_support():
    # K=2, prime=3 in the Erdos--Turan construction; negation on wrapping.
    taps, length, m = (0, 7, 13), 32, 6
    least = [length, length]
    cases = 0
    for size in (1, 2):
        for indices in combinations(range(length), size):
            for values in product(range(1, m), repeat=size):
                cases += 1
                for sign in (1, -1):
                    output = [0] * length
                    for position, v in zip(indices, values):
                        for tap in taps:
                            wrap, target = divmod(position + sign * tap, length)
                            output[target] += -v if wrap % 2 else v
                    count = sum(bool(x % m) for x in output)
                    assert count >= size * (4 - size)
                    least[size - 1] = min(least[size - 1], count)
    return cases, least


def main():
    assert determinant(cartan()) == 1
    moduli = [1, 2, 4, 8, 64, 3, 5, 9, 15, 21, 45, 6, 72, 1440, (1 << 16) * 1009]
    for m in moduli:
        check_modulus(m)
    print(f"Verified {len(moduli)} moduli, through {max(moduli)}; "
          f"{256 * len(moduli)} independent half-norm tests.")
    cases, least = check_twisted_support()
    print(f"Verified both shifts on {cases} support-one/two words over Z/6; "
          f"least output supports {least}.")


if __name__ == "__main__":
    main()
