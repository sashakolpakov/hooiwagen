"""Lift a native signed orbit from only a fixed modular fourth tensor."""

from itertools import product
from math import comb, gcd, isqrt, lcm

from cubic_excess_tensor import energy, entries_through, orbit, translate
from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form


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


def binary_nullspace(rows, n):
    rows = list(rows)
    pivots = []
    rank = 0
    for i in range(n):
        choice = next((j for j in range(rank, len(rows)) if rows[j] >> i & 1), None)
        if choice is None:
            continue
        rows[rank], rows[choice] = rows[choice], rows[rank]
        for j in range(len(rows)):
            if j != rank and rows[j] >> i & 1:
                rows[j] ^= rows[rank]
        pivots.append(i)
        rank += 1
    return [
        (1 << i) | sum(1 << pivot for pivot, row in zip(pivots, rows) if row >> i & 1)
        for i in range(n) if i not in pivots
    ]


def binary_intersection(a, b, n):
    return binary_nullspace(binary_nullspace(a, n) + binary_nullspace(b, n), n)


def binary_word(row):
    return sum((int(x) & 1) << i for i, x in enumerate(row))


def bit_rotation(mask, shift, n):
    return ((mask << shift) | (mask >> (n - shift))) & ((1 << n) - 1)


def ramified_order(mask, n):
    for exponent in range(n):
        term = sum(comb(j, exponent) for j in range(exponent, n) if mask >> j & 1)
        if term % 2:
            return exponent
    return n


def tensor_generator(word, modulus):
    size = len(word)
    shifted = [translate(word, shift, 1) for shift in range(size)]
    return {
        pos: sum(rot[pos[0]] * rot[pos[1]] * rot[pos[2]] * rot[pos[3]] for rot in shifted) % modulus
        for pos in product(range(size), repeat=4)
    }


def integer_matrix(matrix):
    assert all(x.q == 1 for x in matrix)
    return matrix.applyfunc(int)


def mod_matrix(matrix, modulus):
    return matrix.applyfunc(lambda x: int(x) % modulus)


def image_data(tensor, n, modulus=4):
    def t(a, b, c, d):
        wrap, c = divmod(c, n)
        return (-1 if wrap % 2 else 1) * tensor[a, b, c, d]

    images = [
        Matrix([(t(0, 0, a, i) - t(0, d, d + a, i)) % modulus for i in range(n)])
        for a in range(n)
        for d in range(1, n)
    ]
    order = min(ramified_order(binary_word(row), n) for row in images)
    assert order < n // 2
    rotation = Matrix(n, n, lambda i, j: int(i == j + 1) - int(i == 0 and j == n - 1))
    pi_power = (eye(n) + rotation)**order
    pi_inverse = pi_power.inv()
    integer_matrix(2 * pi_inverse)
    return images, order, rotation, pi_power, pi_inverse


def read_parity(tensor, n):
    images, order, _, _, pi_inverse = image_data(tensor, n)
    original = [binary_word(integer_matrix(pi_inverse * row)) for row in images]
    # A basis-independent list of row generators can be retained.
    original = binary_nullspace(binary_nullspace(original, n), n)
    retained = original
    rank_path = [len(retained)]
    while len(retained) > 1:
        for shift in range(1, n):
            rotated = [bit_rotation(value, shift, n) for value in original]
            new = binary_intersection(retained, rotated, n)
            if 0 < len(new) < len(retained):
                retained = new
                rank_path.append(len(new))
                break
        else:
            raise AssertionError("support intersection stopped above dimension one")
    parity = retained[0]
    for _ in range(order):
        parity ^= bit_rotation(parity, 1, n)
    return parity, order, rank_path


def modular_inverse(a, modulus):
    n = a.rows
    rows = [[int(x) % modulus for x in row] for row in a.row_join(eye(n)).tolist()]
    for i in range(n):
        choice = next(j for j in range(i, n) if rows[j][i] % 2)
        rows[i], rows[choice] = rows[choice], rows[i]
        unit = pow(rows[i][i], -1, modulus)
        rows[i] = [unit * x % modulus for x in rows[i]]
        for j in range(n):
            if i != j and rows[j][i]:
                factor = rows[j][i]
                rows[j] = [(a - factor * b) % modulus for a, b in zip(rows[j], rows[i])]
    return Matrix([row[n:] for row in rows])


def rational_reconstruct(value, modulus, cap):
    a, b = value, modulus
    old_num, num = 0, 1
    old_den, den = 1, 0
    while b:
        quotient, a, b = a // b, b, a % b
        old_num, num = num, quotient * num + old_num
        old_den, den = den, quotient * den + old_den
        if not 0 < den <= cap or den % 2 == 0:
            continue
        physical_num = value * den - modulus * num
        if abs(physical_num) <= cap and gcd(physical_num, den) == 1:
            return physical_num, den
    raise AssertionError("bounded rational reconstruction failed")


def lift_word(tensor, n, grade, power, prime, root, use_rational_reconstruction=False):
    _, order, rotation, pi_power, pi_inverse = image_data(tensor, n)
    q = 1 << power
    cap = isqrt(grade)
    assert q > 2 * cap
    grade_shift = (grade & -grade).bit_length() - 1
    grade_unit = grade >> grade_shift
    outer_q = q << (grade_shift + 2)
    norm_q = 4 * q
    inverse_e = pow(grade_unit, -1, norm_q)
    c = Matrix(n, n, lambda i, j: (
        (sum(tensor[i, j, k, k] for k in range(n)) % outer_q) >> grade_shift
    ) * inverse_e % norm_q)
    m = Matrix(n, n, lambda i, j: tensor[0, 0, i, j] % norm_q)
    c = mod_matrix(integer_matrix(pi_inverse * c * pi_inverse.T), q)
    m = mod_matrix(integer_matrix(pi_inverse * m * pi_inverse.T), q)
    diagonalized = mod_matrix(m * modular_inverse(c, q), q)
    for _ in range(power):
        diagonalized = mod_matrix(diagonalized * diagonalized, q)
    assert mod_matrix(diagonalized * diagonalized, q) == diagonalized
    rotated = [mod_matrix(rotation**d * diagonalized * rotation**(-d), q) for d in range(n)]
    assert all(mod_matrix(diagonalized * e - e * diagonalized, q).is_zero_matrix for e in rotated)
    retained = diagonalized
    rank = binary_rank([binary_word(row) for row in retained.tolist()])
    rank_path = [rank]
    while rank > 1:
        for e in rotated[1:]:
            new = mod_matrix(retained * e, q)
            new_rank = binary_rank([binary_word(row) for row in new.tolist()])
            if 0 < new_rank < rank:
                retained = new
                rank = new_rank
                rank_path.append(rank)
                break
        else:
            raise AssertionError("lifted support intersection stopped")
    generator = next(retained[:, j] for j in range(n) if binary_word(retained[:, j]))
    direction = mod_matrix(pi_power * generator, q)
    pivot = next(i for i in range(n) if direction[i] % 2)
    inverse = pow(int(direction[pivot]), -1, q)
    if use_rational_reconstruction:
        assert q > 2 * grade
        ratios = [rational_reconstruct(int(val) * inverse % q, q, cap) for val in direction]
        denominator = lcm(*(pair[1] for pair in ratios))
        primitive = tuple(a * (denominator // b) for a, b in ratios)
        common = gcd(*primitive)
        primitive = tuple(a // common for a in primitive)
        if sum(x * pow(root, i, prime) for i, x in enumerate(primitive)) % prime:
            primitive = tuple(prime * d for d in primitive)
        assert energy(primitive) == grade
        assert sum(x * pow(root, i, prime) for i, x in enumerate(primitive)) % prime == 0
        return [primitive], order, rank_path, outer_q
    candidates = []
    for digit in range(-cap, cap + 1):
        if not digit % 2:
            continue
        word = tuple((int(val) * digit * inverse + q // 2) % q - q // 2 for val in direction)
        if energy(word) == grade and sum(x * pow(root, i, prime) for i, x in enumerate(word)) % prime == 0:
            candidates.append(word)
    return candidates, order, rank_path, outer_q


def lifted_intersection(first, second, modulus):
    dual_left = integer_matrix(modulus * first.inv().T)
    dual_right = integer_matrix(modulus * second.inv().T)
    scaled_sum = hermite_normal_form(dual_left.row_join(dual_right))
    return integer_matrix(modulus * scaled_sum.inv().T)


def lift_ternary_mod8(tensor, n):
    images, order, rotation, pi_power, pi_inverse = image_data(tensor, n, modulus=8)
    normalized = [integer_matrix(pi_inverse * image) for image in images]
    modulus = 4
    original = hermite_normal_form(Matrix.hstack(modulus * eye(n), *normalized))
    retained = original
    rank = binary_rank([binary_word(row) for row in retained.tolist()])
    path = [rank]
    while rank > 1:
        for shift in range(1, n):
            new = lifted_intersection(retained, rotation**shift * original, modulus)
            new_rank = binary_rank([binary_word(row) for row in new.tolist()])
            if 0 < new_rank < rank:
                retained = new
                rank = new_rank
                path.append(rank)
                break
        else:
            raise AssertionError("ternary lifted intersection stopped")
    chosen = next(retained[:, j] for j in range(n) if binary_word(retained[:, j]))
    direction = pi_power * chosen
    pivot = next(i for i in range(n) if direction[i] % 2)
    inv = pow(int(direction[pivot]), -1, modulus)
    candidate = tuple((int(x) * inv + 2) % modulus - 2 for x in direction)
    return candidate, order, path


def ternary_control(n, p, omega, cap):
    audited = {
        f for f in entries_through(n, cap)
        if any(f) and sum(x * pow(omega, i, p) for i, x in enumerate(f)) % p == 0
    }
    grade = min(map(energy, audited))
    audited = {f for f in audited if energy(f) == grade}
    assert all(max(map(abs, f)) == 1 for f in audited)
    restored = set()
    for original in sorted(audited):
        if original in restored:
            continue
        candidate, v, path = lift_ternary_mod8(tensor_generator(original, 8), n)
        assert candidate in orbit(original)
        restored.update(orbit(candidate))
        print(f"ternary modulo8 p={p} grade={grade} ramified_order={v} rank_path={path}")
    assert restored == audited


def control(n, p, omega, cap):
    audited = {
        f for f in entries_through(n, cap)
        if any(f) and sum(x * pow(omega, i, p) for i, x in enumerate(f)) % p == 0
    }
    grade = min(map(energy, audited))
    audited = {f for f in audited if energy(f) == grade}
    decodings = set()
    for audited_word in sorted(audited):
        if audited_word in decodings:
            continue
        power = (2 * isqrt(grade)).bit_length()
        extra = (grade & -grade).bit_length() + 1
        modulus = 1 << (power + extra)
        tensor = tensor_generator(audited_word, modulus)
        parity, order, finite_path = read_parity({key: val % 4 for key, val in tensor.items()}, n)
        decoded, order2, path, checked_modulus = lift_word(tensor, n, grade, power, p, omega)
        assert decoded and checked_modulus == modulus and order == order2 and finite_path == path
        assert any(parity == binary_word(f) for f in orbit(audited_word))
        assert set(decoded) <= orbit(audited_word)
        larger_power = (2 * grade).bit_length()
        high_tensor = tensor_generator(audited_word, 1 << (larger_power + extra))
        ratios, _, _, _ = lift_word(
            high_tensor, n, grade, larger_power, p, omega, use_rational_reconstruction=True
        )
        assert set(ratios) <= orbit(audited_word)
        for f in decoded:
            decodings.update(orbit(f))
        print(f"p={p} grade={grade} modulus={modulus} ramified_order={order} "
              f"rank_path={path} verified_line_words={len(decoded)}")
    assert decodings == audited
    print(f"p={p} all-rotation audit={len(audited)}")


if __name__ == "__main__":
    control(8, 337, 191, 6)
    control(8, 449, 349, 7)
    control(8, 881, 767, 7)
    ternary_control(8, 353, 36, 6)
    ternary_control(8, 881, 767, 7)
