"""Exact dyadic Smith counts and dependence of maximal fine angle reports."""

from math import comb
from random import Random

from flint import fmpz_mat, fmpz_poly


def move(word, exponent):
    result = [0] * len(word)
    for i, value in enumerate(word):
        wraps, j = divmod(i * exponent, len(word))
        result[j] = value if wraps % 2 == 0 else -value
    return tuple(result)


def multiply(a, b, modulus):
    n = len(a)
    c = fmpz_poly(list(a)) * fmpz_poly(list(b))
    return tuple(int(c[j] - c[j + n]) % modulus for j in range(n))


def mul_power(a, exponent, modulus):
    n = len(a)
    answer = (1,) + (0,) * (n - 1)
    while exponent:
        if exponent % 2:
            answer = multiply(answer, a, modulus)
        exponent //= 2
        if exponent:
            a = multiply(a, a, modulus)
    return answer


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def derivative(x, angle):
    return tuple(2 * a - b - c for a, b, c in zip(x, move(x, angle), move(x, 2 - angle)))


def unit_ratio(x, angle, modulus):
    """Return H(1+x) at a power-of-two coefficient modulus."""
    one = (1,) + (0,) * (len(x) - 1)
    u = add(one, x)
    a = multiply(u, u, modulus)
    b = multiply(move(u, angle), move(u, 2 - angle), modulus)
    assert sum(b) % 2 == 1
    inverse = mul_power(b, len(x) * modulus - 1, modulus)
    return multiply(a, inverse, modulus)


def pi_basis(word, digits=None):
    if digits is None:
        digits = len(word)
    return tuple(sum(value * comb(j, i) * (-1 if (j - i) % 2 else 1)
                     for j, value in enumerate(word) if j >= i) for i in range(digits))


def zero_pi(word, depth):
    n = len(word)
    values = pi_basis(word, min(n, depth))
    return all(value % (1 << ((depth - j + n - 1) // n)) == 0
               for j, value in enumerate(values))


def angles(n):
    for angle in range(5, 2 * n, 4):
        difference = angle - 1
        jump = difference & -difference
        if jump <= n // 2:
            yield angle, jump


def auto_matrix(n, exponent, basis):
    locations = {j: i for i, j in enumerate(basis)}
    rows = [[0] * len(basis) for _ in basis]
    for j in basis:
        wraps, position = divmod(j * exponent, n)
        rows[locations[position]][locations[j]] = -1 if wraps % 2 else 1
    return fmpz_mat(rows)


def identity(size):
    return fmpz_mat([[int(i == j) for j in range(size)] for i in range(size)])


def qmatrix(n, angle, basis):
    return 2 * identity(len(basis)) - auto_matrix(n, angle, basis) - auto_matrix(n, 2 - angle, basis)


def v2(x):
    return (x & -x).bit_length() - 1


def smith_controls(n):
    v = v2(n // 2)
    basis = list(range(n))
    for a, d in angles(n):
        c = v2(d) - 2
        rows = qmatrix(n, a, basis).snf()
        diagonal = [int(rows[j, j]) for j in range(n)]
        val = [v2(z) for z in diagonal if z]
        assert diagonal.count(0) == 2 ** (c + 1)
        assert val.count(2) == 2 ** (c + 1)
        assert val.count(1) == 2 ** (c + 2) * (v - c - 1)
        assert max(val) <= 2


def rational_mod(x, modulus):
    return int(x.p) * pow(int(x.q), -1, modulus) % modulus


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)


def enhanced_rank_control(n):
    basis = [j for j in range(n) if j not in (0, n // 2)]
    inverse = qmatrix(n, 5, basis).inv()
    low_reports, high_reports = [], []
    for angle, jump in angles(n):
        transform = qmatrix(n, angle, basis) * inverse
        columns = []
        for column in zip(*transform.tolist()):
            complete = [0] * n
            for j, x in zip(basis, column):
                complete[j] = rational_mod(x, 2)
            columns.append(pi_basis(complete, 2 * jump))
        rows = [sum((x % 2) << j for j, x in enumerate(row)) for row in zip(*columns)]
        (low_reports if jump == 4 else high_reports).extend(rows)
    expected = 6 if n == 8 else 7 if n == 16 else 8
    assert binary_rank(low_reports) == binary_rank(low_reports + high_reports) == expected
    assert binary_rank(high_reports) == (0 if n == 8 else 4)
    print(f"unit n={n} all_maximal_surplus_bits={expected} "
          f"higher_angle_joint_bits={binary_rank(high_reports)}")


def kernel_basis(columns, depth):
    n = len(columns)
    rows = list(zip(*(pi_basis(column) for column in columns)))
    moduli = [1 << max(0, (depth - j + n - 1) // n) for j in range(n)]
    common = max(moduli)
    lattice = [[common * int(i == j) for j in range(n)] for i in range(n)]
    for modulus, row in zip(moduli, rows):
        if modulus > 1:
            lattice.append([(common // modulus) * x for x in row])
    dual = fmpz_mat(lattice).hnf()
    source = (common * fmpz_mat(dual.tolist()[:n]).inv().transpose()).tolist()
    assert all(x.q == 1 for row in source for x in row)
    return [[int(x) for x in row] for row in source]


def apply(columns, row):
    return tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*columns))


def affine_columns(n, s, angle, modulus):
    pi = (1, 1) + (0,) * (n - 2)
    base = mul_power(pi, s, modulus)
    depth = 2 * s + 2 * ((angle - 1) & -(angle - 1))
    one = (1,) + (0,) * (n - 1)
    correction = subtract(subtract(unit_ratio(base, angle, modulus), one),
                          derivative(base, angle))
    if s % 2 == 0:
        assert zero_pi(correction, depth)
    assert zero_pi(add(correction, correction), depth)
    columns = []
    for i in range(n):
        v = move_by_monomial(base, i)
        direct = subtract(unit_ratio(v, angle, modulus), one)
        clean = derivative(v, angle) if s % 2 == 0 else add(derivative(v, angle), correction)
        assert zero_pi(subtract(clean, direct), depth)
        columns.append(clean)
    return base, columns


def move_by_monomial(word, power):
    if power == 0:
        return word
    return tuple(-x for x in word[-power:]) + word[:-power]


def ramified_controls(n, s_values):
    rng = Random(641 + n)
    for s in s_values:
        deep = 2 * s + 2 * n
        modulus = 1 << ((deep + n - 1) // n)
        _, standard = affine_columns(n, s, 5, modulus)
        kernel = kernel_basis(standard, 2 * s + 8)
        one = (1,) + (0,) * (n - 1)
        for angle, jump in angles(n):
            depth = 2 * s + 2 * jump
            base, columns = affine_columns(n, s, angle, modulus)
            for _ in range(3):
                u = tuple(rng.randrange(-3, 4) for _ in range(n))
                x = multiply(base, u, modulus)
                direct = subtract(unit_ratio(x, angle, modulus), one)
                assert zero_pi(subtract(direct, apply(columns, u)), depth)
            if kernel:
                assert all(zero_pi(apply(columns, row), depth) for row in kernel)
        if kernel and s == s_values[-1]:
            # Check the deeper involutive reading directly on a basis
            # of standard-compatible increments.
            for row in kernel:
                x = multiply(base, tuple(row), modulus)
                assert zero_pi(subtract(unit_ratio(x, 1 + n, modulus), one), deep)
    print(f"ramified n={n} depths={s_values} affine_from_s1=True "
          "all_fine_angles_determined=True")


def native_index_control():
    n, p, omega = 32, 5953, 2840
    fixed = {0, 5, 16, 19}
    f = tuple(int(j in fixed) for j in range(n))
    weights = [pow(omega, i, p) for i in range(n)]
    assert sum(weights[i] for i in fixed) % p == 0
    assert pow(omega, n, p) == p - 1
    assert all(w not in (1, p - 1) for w in weights[1:])
    for i in range(1, n):
        for j in range(i + 1, n):
            assert all((1 + a * weights[i] + b * weights[j]) % p
                       for a in (-1, 1) for b in (-1, 1))
    t = next(depth - 1 for depth in range(1, n) if not zero_pi(f, depth))
    assert t == 2
    s = 2 * n - t
    mod = 1 << ((2 * s + 2 * n + n - 1) // n)
    _, columns = affine_columns(n, s, 5, mod)
    coarse = kernel_basis(columns, 2 * s)
    finest = kernel_basis(columns, 2 * s + 8)
    for angle, jump in angles(n):
        _, high = affine_columns(n, s, angle, mod)
        assert all(zero_pi(apply(high, row), 2 * s + 2 * jump) for row in finest)
    coarse_index = abs(int(fmpz_mat(coarse).det()))
    finest_index = abs(int(fmpz_mat(finest).det()))
    assert coarse_index and finest_index // coarse_index <= 256
    print(f"native n={n} p={p} minimum=4 t={t} coarse_depth={2*s} "
          f"max_standard_depth={2*s+8} original_indices="
          f"{p}*2^{v2(coarse_index)}->{p}*2^{v2(finest_index)} "
          "all_higher_angles_same_index=True")


if __name__ == "__main__":
    for n in (8, 16, 32, 64):
        smith_controls(n)
        enhanced_rank_control(n)
        ramified_controls(n, (1, 2, 3, n // 2 - 1, n + 1))
    native_index_control()
