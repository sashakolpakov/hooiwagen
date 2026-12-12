"""Run with python3 experiments/unimodular_native_lift.py (requires python-flint).

Checks the physical rational lattice at a small test size, exhausts a finite
Sidon support test, and certifies the full input cap using sparse matrices at
a larger size. The last check uses the support proof, not sphere enumeration
in the enlarged dimension.
"""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from flint import fmpq_mat, fmpz_mat


def prime(x):
    return x >= 2 and all(x % d for d in range(2, isqrt(x) + 1))


def sidon(cap):
    ell = next(i for i in range(max(3, cap + 1), 2 * cap + 4) if prime(i))
    taps = [2 * ell * j + j * j % ell for j in range(cap + 1)]
    t = 1 << (2 * max(taps)).bit_length()
    differences = {(i - j) % t for i in taps for j in taps if i != j}
    assert len(differences) == cap * (cap + 1)
    return t, taps


def shift(vector):
    return [-vector[-1]] + vector[:-1]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def local(n, p, omega):
    """Return two discriminant generators in physical coordinates scaled by p."""
    assert prime(p) and n & (n - 1) == 0 and pow(omega, n, p) == p - 1
    k = [pow(omega, j, p) for j in range(n)]
    e0 = [1] + [0] * (n - 1)
    plus = [p * x for x in e0]
    assert dot(k, k) % p == 0
    offset = -((dot(k, k) // p) * pow(2, -1, p)) % p
    minus = [x + p * offset * y for x, y in zip(k, e0)]

    def in_p(scaled):
        return all(x % p == 0 for x in scaled) and dot(scaled, k) % (p * p) == 0

    for v, eigenvalue in [(plus, omega), (minus, pow(omega, -1, p))]:
        assert not in_p(v) and in_p([p * x for x in v])
        assert in_p([x - eigenvalue * y for x, y in zip(shift(v), v)])
        assert dot(v, v) % (p * p) == 0
    assert dot(plus, minus) % (p * p) == p
    return k, plus, minus


def shifted_blocks(block, exponent, t):
    """One Y^exponent action, including the original signed shift on wrapping."""
    wraps, slot = divmod(exponent, t)
    for _ in range(wraps % (2 * len(block))):
        block = shift(block)
    return slot, block


def dense_lift():
    n, p, omega, cap = 2, 5, 2, 1
    k, plus, minus = local(n, p, omega)
    t, taps = sidon(cap)
    size = 2 * n * t
    rows = []

    def put(row, lane, block, exponent, sign=1):
        slot, values = shifted_blocks(block, exponent, t)
        start = (lane * t + slot) * n
        for i, v in enumerate(values):
            row[start + i] += sign * v

    for lane, slot, i in product(range(2), range(t), range(n)):
        block = [0] * n
        block[i] = p
        if i:
            block[0] = -p * k[i]
        else:
            block[0] = p * p
        row = [0] * size
        put(row, lane, block, slot)
        rows.append(row)
    for slot in range(t):
        u = [0] * size
        v = [0] * size
        put(u, 0, plus, slot)
        put(v, 1, minus, slot)
        for j in taps:
            put(u, 1, plus, slot + j)
            put(v, 0, minus, slot - j, -1)
        rows.extend([u, v])

    hnf = fmpz_mat(rows).hnf()
    basis = fmpz_mat([[hnf[i, j] for j in range(size)] for i in range(size)])
    assert all(hnf[i, j] == 0 for i in range(size, len(rows)) for j in range(size))
    assert abs(basis.det()) == p ** size  # index p^(2t) over the unscaled P blocks
    numerator = basis * basis.transpose()
    assert all(int(x) % (p * p) == 0 for x in numerator.entries())
    gram = fmpz_mat(size, size, [int(x) // (p * p) for x in numerator.entries()])
    assert gram.det() == 1
    rotated = []
    for row in basis.tolist():
        y = [0] * size
        for lane, slot in product(range(2), range(t)):
            start = (lane * t + slot) * n
            put(y, lane, row[start:start + n], slot + 1)
        rotated.append(y)
    action = fmpq_mat(rotated) * basis.inv()
    assert all(x.denominator == 1 for x in action.entries())
    action = fmpz_mat(size, size, [int(x.numerator) for x in action.entries()])
    identity = fmpz_mat(size, size)
    for i in range(size):
        identity[i, i] = 1
    assert action * gram * action.transpose() == gram and action ** (n * t) == -identity
    dense_word_cost = Fraction(dot(rows[size], rows[size]), p * p)
    assert dense_word_cost == 3 and original_counts(k, p, 5)[1:] == [0, 0, 0, 0, 4]
    print(f"dense test K={cap}: integer dimension {size}, extension index {p}^{2*t}, "
          f"Gram determinant 1, integral isometry of order {2*n*t}; "
          f"extra word costs {dense_word_cost} (native minimum 5)")


def apply_taps(entries, taps, t, twist, p):
    result = {}
    for i, x in entries.items():
        for j in taps:
            wraps, slot = divmod(i + j, t)
            result[slot] = (result.get(slot, 0) + x * pow(twist, wraps, p)) % p
    return {i: x for i, x in result.items() if x}


def exhaustive_support():
    p, omega, cap = 5, 2, 2
    t, taps = sidon(cap)
    checks = 0
    for twist in (omega, pow(omega, -1, p)):
        for direction in (1, -1):
            signed_taps = [direction * j for j in taps]
            for s in range(1, cap + 1):
                for support in combinations(range(t), s):
                    for values in product(range(1, p), repeat=s):
                        out = apply_taps(dict(zip(support, values)), signed_taps, t, twist, p)
                        assert len(out) >= s * (cap + 2 - s)
                        checks += 1
    print(f"finite-field test K={cap}, t={t}: {checks:,} input/shift pairs, "
          "both twists and both multiplier directions")


def original_counts(k, p, bound):
    """Integer DP with original coefficient costs, all residues, and all ties."""
    ways = [[0] * p for _ in range(bound + 1)]
    ways[0][0] = 1
    for weight in k:
        new = [[0] * p for _ in ways]
        for energy, row in enumerate(ways):
            limit = isqrt(bound - energy)
            for digit in range(-limit, limit + 1):
                dest = new[energy + digit * digit]
                for s, count in enumerate(row):
                    dest[(s + weight * digit) % p] += count
        ways = new
    return [row[0] for row in ways]


def full_cap():
    n, p, omega = 8, 17, 3
    k, plus, minus = local(n, p, omega)
    b = 1
    while (b + 1) ** n <= p:
        b += 1
    rounded = 1
    while rounded ** n < p ** 2:
        rounded += 1
    bound = n * b * b
    cap = bound * rounded
    t, taps = sidon(cap)
    # Matrix in bases (u_i,v_i) has systematic blocks I,I, hence dimension
    # 2t, half of 4t. Independently check every cross-pair, up to rotating
    # the u input to position zero. Y is unitary, and scales the u and v
    # coefficients by reciprocal factors on crossing a block boundary.
    adjoint_taps = [-j for j in taps]
    a0 = apply_taps({0: 1}, taps, t, omega, p)
    for i in range(t):
        reverse = apply_taps({i: 1}, adjoint_taps, t, pow(omega, -1, p), p)
        assert a0.get(i, 0) == reverse.get(0, 0)

    # Extract the systematic pivot coordinates after constructing the actual
    # physical sparse generator lifts. Checking their distinct pivots proves
    # the rank without writing the enlarged dense integer Gram.
    def projections(v):
        negative = v[0] % p
        rem = [a - negative * b for a, b in zip(v, minus)]
        assert all(a % p == 0 for a in rem)
        return dot(rem, k) // p % p, negative

    assert projections(plus) == (1, 0) and projections(minus) == (0, 1)
    assert projections(shift(minus)) == (0, pow(omega, -1, p))
    assert projections(shift(plus)) == (omega, 0)
    plus_spill = {w: projections(shifted_blocks(plus, w*t, t)[1])[1] for w in (0, 1)}
    minus_spill = {w: -projections(shifted_blocks(minus, w*t, t)[1])[0] for w in (-1, 0)}
    for i in range(t):
        # Restrict each actual graph column to the first-lane plus and the
        # second-lane minus coordinates. This submatrix must be the identity.
        u_column = {(0, i): projections(plus)[0]}
        v_column = {(1, i): projections(minus)[1]}
        for j in taps:
            wrap, slot = divmod(i + j, t)
            if plus_spill[wrap]:
                u_column[1, slot] = plus_spill[wrap]
            wrap, slot = divmod(i - j, t)
            if minus_spill[wrap]:
                v_column[0, slot] = minus_spill[wrap]
        assert u_column == {(0, i): 1} and v_column == {(1, i): 1}

    # A nonintegral dual coset has coordinates t*k/p modulo the unit cube.
    # Centering each independently finds its actual least squared length.
    def centered(a):
        return (a + p // 2) % p - p // 2

    least_dual = min([Fraction(1)] + [
        Fraction(sum(centered(i * x) ** 2 for x in k), p * p) for i in range(1, p)
    ])
    assert bound // least_dual <= cap
    assert all(s * (cap + 2 - s) > cap for s in range(1, cap + 1))
    counts = original_counts(k, p, bound)
    minimum = next(i for i in range(1, len(counts)) if counts[i])
    assert (minimum, counts[minimum], least_dual) == (3, 32, Fraction(12, 17))
    print(f"theorem cap n={n}, p={p}, B={bound}, K={cap}, t={t}: "
          f"dimension {2*n*t:,}, code dimension {2*t} of {4*t}, "
          f"least dual block cost {least_dual}")
    print(f"original full-cap counts {counts}; lifted squared minimum {minimum}, "
          f"{2*t*counts[minimum]:,} ties by the checked support bound")


if __name__ == "__main__":
    dense_lift()
    exhaustive_support()
    full_cap()
