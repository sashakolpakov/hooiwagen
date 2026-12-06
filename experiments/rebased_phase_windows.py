"""Finite checks for random 2-adic source rows and a native unimodular rebase.

Enumerate all normalized lifts relevant to the small saturated-plane tests.
The degree-eight rebase is a single seeded draw, with a separate check of
each new logarithm bit. This replay makes no shortest-word assertion.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random

from flint import fmpz_mat

from folded_anchor_windows import evaluate, native_basis
from odd_phase_digit_windows import automorphism, combine, supplier_log


def primitive_normal(v, w, modulus):
    normal = (v[1]*w[2]-v[2]*w[1], v[2]*w[0]-v[0]*w[2],
              v[0]*w[1]-v[1]*w[0])
    divisor = min(abs(c) & -abs(c) for c in normal if c)
    normal = tuple(c//divisor % modulus for c in normal)
    pivot = next(c for c in normal if c % 2)
    return tuple(c*pow(pivot, -1, modulus) % modulus for c in normal)


def lifts(parity, modulus):
    return product(*(range(x, modulus, 2) for x in parity))


def plane_counts(bits, dependent, delay=1):
    modulus = 1 << bits
    counts = Counter()
    for v in lifts((1, 0, 0), modulus):
        if dependent:
            # With w=e1 mod 2, erase w_1 by subtracting (w_1/v_1)v over
            # Z2. The last two coordinates are independent uniform evens.
            # Conditional on their minimum valuation delay, their divided
            # values exhaust the primitive pairs uniformly. The erased
            # multiple of v never affects the rational or saturated plane.
            transverse = ((a, b) for a, b in product(range(modulus), repeat=2)
                          if (a | b) & 1)
            for a, b in transverse:
                w = (v[0], v[1]+(a << delay), v[2]+(b << delay))
                counts[primitive_normal(v, w, modulus)] += 1
        else:
            for w in lifts((0, 1, 0), modulus):
                counts[primitive_normal(v, w, modulus)] += 1
    return counts


def expected_membership(y, bits, dependent):
    if not any(y):
        return Fraction(1)
    divisor = min(c & -c for c in y if c)
    precision = bits-(divisor.bit_length()-1)
    parity = tuple((c//divisor) % 2 for c in y)
    # A saturated two-plane contains 2^(2(j-1)) of the 2^(3(j-1))
    # primitive lifts of a fixed contained parity at precision j.
    in_fixed_plane = parity[2] == 0 and (not dependent or parity[1] == 0)
    if in_fixed_plane:
        binary_probability = Fraction(1)
    elif dependent:
        binary_probability = Fraction(1, 3)  # One of the three planes over fixed e1.
    else:
        binary_probability = Fraction(0)
    return binary_probability / (1 << (precision-1))


def probability_replay():
    for bits in (2, 3):
        modulus = 1 << bits
        for dependent in (False, True):
            counts = plane_counts(bits, dependent)
            if dependent:
                # Delay=h>=1 has probability 3/4^h. All h give literally
                # the same normals after division; exercise both h=1 and 3.
                assert counts == plane_counts(bits, True, delay=3)
            total = sum(counts.values())
            for y in product(range(modulus), repeat=3):
                hits = sum(multiplicity for normal, multiplicity in counts.items()
                           if sum(a*b for a, b in zip(y, normal)) % modulus == 0)
                assert Fraction(hits, total) == expected_membership(y, bits, dependent)
            e1 = (1, 0, 0)
            e3 = (0, 0, 1)
            print("modulus", modulus, "binary column rank", 1 if dependent else 2,
                  "normalized lifts", total, "distinct planes", len(counts),
                  "targets checked", modulus**3, "P(e1), P(e3)",
                  (expected_membership(e1, bits, dependent), expected_membership(e3, bits, dependent)))


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def reduced(matrix, modulus):
    return fmpz_mat([[int(c) % modulus for c in row] for row in matrix.tolist()])


def sl_lift(matrix, bits):
    """Lift a near-identity special-linear matrix by triangular elimination."""
    modulus = 1 << bits
    n = matrix.nrows()
    upper = [[int(c) % modulus for c in row] for row in matrix.tolist()]
    lower = identity(n)
    for j in range(n):
        inv = pow(upper[j][j], -1, modulus)
        for i in range(j+1, n):
            factor = upper[i][j]*inv % modulus
            lower[i][j] = factor
            upper[i] = [(a-factor*b) % modulus for a, b in zip(upper[i], upper[j])]
    diag = [upper[i][i] for i in range(n)]
    upper_unit = [[c*pow(pivot, -1, modulus) % modulus for c in row]
                  for row, pivot in zip(upper, diag)]
    cumulative = 1
    pairs = []
    for pivot in diag[:-1]:
        cumulative = cumulative*pivot % modulus
        pairs.append(cumulative)
    assert cumulative*diag[-1] % modulus == 1
    # The prefix products give adjacent diag(t,1/t) factors. Split edges
    # into two disjoint matchings, so each integral product uses four layers.
    layers = [fmpz_mat(lower)]
    for parity in (0, 1):
        block = identity(n)
        for i in range(parity, n-1, 2):
            t = pairs[i]
            inv = pow(t, -1, modulus**2)
            block[i][i], block[i][i+1] = t, modulus
            block[i+1][i], block[i+1][i+1] = (t*inv-1)//modulus, inv
        layers.append(fmpz_mat(block))
    layers.append(fmpz_mat(upper_unit))
    lift = fmpz_mat(identity(n))
    bound = 1
    for layer in layers:
        assert layer.det() == 1
        bound *= max(sum(abs(int(c)) for c in row) for row in layer.tolist())
        lift *= layer
    # The triangular row sums are at most n*modulus. In either matching
    # they are at most 2*modulus^2, independent of the number of pairs.
    assert bound <= 4 * n*n * modulus**6
    assert lift.det() == 1 and reduced(lift, modulus) == matrix
    assert max(abs(int(c)) for row in lift.tolist() for c in row) <= bound
    return lift, bound.bit_length()


def native_rebase():
    n, prime, root, bits = 8, 337, 191, 11
    modulus = 1 << bits
    rng = Random((prime << 16) + root)
    # First draw an arbitrary matrix congruent to I mod 2, then normalize
    # its last row. Both operations are done modulo 2^M.
    rows = [[int(i == j)+2*rng.randrange(modulus//2) for j in range(n)] for i in range(n)]
    inverse_det = pow(int(fmpz_mat(rows).det()), -1, modulus)
    rows[-1] = [x*inverse_det % modulus for x in rows[-1]]
    matrix = fmpz_mat(rows)
    assert matrix.det() % modulus == 1 and reduced(matrix, 2) == fmpz_mat(identity(n))
    lift, height_bound = sl_lift(matrix, bits)
    original = fmpz_mat(native_basis(n, prime, root))
    changed = lift*original
    assert abs(changed.det()) == prime
    assert all(evaluate(row, root, prime) == 0 for row in changed.tolist())
    height = max(abs(int(c)).bit_length() for row in lift.tolist() for c in row)
    # For a 2^j change of v, the next digit of log(h(v))/8 changes by
    # odd(delta_v - bar(delta_v)) mod 2; p is odd. All later bits of the
    # rebase can therefore be ignored when constructing this digit.
    base = [tuple(map(int, row)) for row in original.tolist()]
    comparisons = flips = 0
    for i in range(n):
        v = base[i]
        value = supplier_log(v, prime, bits)
        for j in range(1, bits):
            step = combine(*[((rows[i][s] >> j) & 1, word) for s, word in enumerate(base)])
            new_v = combine((1, v), (1 << j, step))
            new_value = supplier_log(new_v, prime, bits)
            changes = tuple(((b-a) % (1 << (j+1))) for a, b in zip(value, new_value))
            skew = combine((1, step), (-1, automorphism(step, -1)))
            predicted = tuple(((c % 2) << j) if k % 2 else 0 for k, c in enumerate(skew))
            assert changes == predicted
            flips += any(changes)
            comparisons += 1
            v, value = new_v, new_value
        assert value == supplier_log(tuple(map(int, changed.tolist()[i])), prime, bits)
    print("Native special-linear rebase dimension", n, "input modulus bits", bits,
          "lift height in bits", height, "four-layer bound in bits", height_bound,
          "determinant", int(lift.det()), "native index", prime,
          "log digit checks", comparisons, "nonzero increments", flips)


if __name__ == "__main__":
    probability_replay()
    native_rebase()
