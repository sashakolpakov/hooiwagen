"""Exact logarithmic inversion of a dyadic signed-rotation ratio."""

from itertools import product
from math import isqrt

from flint import fmpq_poly, fmpz_mat, fmpz_poly
from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form


def v2(number):
    assert number
    return (number & -number).bit_length() - 1


def automorphism(word, exponent):
    n = len(word)
    result = [0] * n
    for j, value in enumerate(word):
        wrap, position = divmod(exponent * j, n)
        result[position] = (-value if wrap % 2 else value)
    return tuple(result)


class Ring:
    def __init__(self, n, bits):
        self.n = n
        self.bits = bits
        self.q = 1 << bits
        self.one = (1,) + (0,) * (n - 1)
        self.zeta = (0, 1) + (0,) * (n - 2)
        self.pi = (1, 1) + (0,) * (n - 2)

    def reduce(self, word):
        return tuple(int(item) % self.q for item in word)

    def mul(self, a, b):
        product_poly = fmpz_poly(list(a)) * fmpz_poly(list(b))
        return tuple(int(product_poly[i] - product_poly[i + self.n]) % self.q for i in range(self.n))

    def pow(self, a, exponent):
        exponent %= self.q * self.n
        result = self.one
        while exponent:
            if exponent % 2:
                result = self.mul(result, a)
            a = self.mul(a, a)
            exponent //= 2
        return result


def scaled_log(unit, n, bits):
    """Compute 2^denlog * log(unit) mod 2^(bits+denlog)."""
    assert bits >= 2 and sum(unit) % 2 == 1
    logn = n.bit_length() - 1
    denlog = logn + 1
    stop = 2 * n * (bits + logn + 4)
    extra = max(0, stop.bit_length() - 1 - denlog)
    ring = Ring(n, bits + denlog + extra)
    modulus = 1 << (bits + denlog)
    base = ring.reduce(tuple(a - b for a, b in zip(unit, ring.one)))
    power = ring.one
    acc = [0] * n
    for j in range(1, stop):
        power = ring.mul(power, base)
        va = v2(j)
        odd_inverse = pow(j >> va, -1, modulus)
        if j % 2 == 0:
            odd_inverse = -odd_inverse
        if va <= denlog:
            coeffs = power
            odd_inverse <<= denlog - va
        else:
            power_loss = va - denlog
            assert all(x % (1 << power_loss) == 0 for x in power)
            coeffs = [x >> power_loss for x in power]
        acc = [(u + odd_inverse * v) % modulus for u, v in zip(acc, coeffs)]
    return tuple(acc), denlog


def linear_congruence(rows, target, bits):
    """One solution of A x=h mod 2^bits, allowing arbitrary Smith defects."""
    values = [list(row) for row in rows]
    h = list(target)
    q = 1 << bits
    width = len(values[0])
    live_rows = set(range(len(values)))
    live_cols = set(range(width))
    history = []
    while live_rows and live_cols:
        entry = min(
            ((v2(values[i][j]), i, j) for i in live_rows for j in live_cols if values[i][j]),
            default=None
        )
        if entry is None:
            break
        v, i, j = entry
        if h[i] % (1 << v):
            raise ValueError("incompatible logarithm congruence")
        q_reduced = q >> v
        inverse = pow(values[i][j] >> v, -1, q_reduced)
        coefficient = {k: (inverse * (values[i][k] >> v)) % q_reduced
                       for k in live_cols if k != j}
        offset = inverse * (h[i] >> v) % q_reduced
        history.append((j, offset, coefficient, q_reduced))
        live_rows.remove(i)
        live_cols.remove(j)
        for r in live_rows:
            pivot = values[r][j]
            for k in live_cols:
                values[r][k] = (values[r][k] - pivot * coefficient[k]) % q
            h[r] = (h[r] - pivot * offset) % q
    if any(h[r] for r in live_rows):
        raise ValueError("incompatible logarithm congruence")
    result = [0] * width
    for j, offset, coefficient, qr in reversed(history):
        result[j] = (offset - sum(value * result[k] for k, value in coefficient.items())) % qr
    assert all(sum(a * b for a, b in zip(row, result)) % q == t for row, t in zip(rows, target))
    return result


def complementary_exponent(n):
    return next(j for j in range(n // 2) if pow(5, j, 2 * n) == 2 * n - 3)


def trace_zero_inverse(n):
    m = n // 2
    b = complementary_exponent(n)
    table = [i for i in range(n) if i not in (0, m)]
    cols = []
    for i in table:
        result = [2 * int(i == j) for j in range(n)]
        for t in range(1, b):
            e = pow(5, t, 2 * n)
            wrap, j = divmod(e * i, n)
            result[j] += -1 if wrap % 2 else 1
        assert result[0] == result[m] == 0
        cols.append(Matrix([result[j] for j in table]))
    matrix = Matrix.hstack(*cols)
    inverse2 = 2 * matrix.inv()
    assert all(x.q % 2 for x in inverse2)
    return table, inverse2


def galois_norm(ring, value):
    result = ring.one
    for j in range(ring.n // 2):
        result = ring.mul(result, automorphism(value, pow(5, j, 2 * ring.n)))
    return result


def log_quotient(reading, n, bits):
    """Return sigma(f)/f modulo 2^(bits-1), up to signed rotation."""
    assert bits >= 3
    k = bits - 1
    logh, denlog = scaled_log(reading, n, bits)
    bigq = 1 << (bits + denlog)
    index, inverse2 = trace_zero_inverse(n)
    lifted_inverse = [[int(x.p) * pow(int(x.q), -1, bigq) % bigq for x in row]
                      for row in inverse2.tolist()]
    target = [0] * n
    if logh[0] or logh[n // 2]:
        raise ValueError("the logarithm must be trace zero")
    for i, row in zip(index, lifted_inverse):
        doubled = -sum(a * logh[j] for a, j in zip(row, index)) % bigq
        if doubled % 2:
            raise ValueError("the divided logarithm has insufficient integrality")
        target[i] = doubled // 2

    ring = Ring(n, k)
    generators = []
    vectors = []
    power = ring.one
    for _ in range(1, 2 * n + 1):
        power = ring.mul(power, ring.pi)
        generator = ring.reduce(tuple(x + y for x, y in zip(ring.one, power)))
        generators.append(generator)
        log, scale = scaled_log(generator, n, k)
        assert scale == denlog
        vectors.append(log)
    rows = [list(a) for a in zip(*vectors)]
    exponents = linear_congruence(rows, target, k + denlog)
    result = ring.one
    for generator, exponent in zip(generators, exponents):
        if exponent:
            result = ring.mul(result, ring.pow(generator, exponent))
    # Choose the single torsion coset compatible with relative norm one.
    norm_residue = galois_norm(ring, result)
    norm_zeta = galois_norm(ring, ring.zeta)
    gluing = next((j for j in range(4) if ring.pow(norm_zeta, j) == norm_residue), None)
    if gluing is None:
        raise ValueError("the quotient has no norm-one normalization")
    result = ring.mul(result, ring.pow(ring.zeta, -gluing))
    assert galois_norm(ring, result) == ring.one
    return result


def read_ratio_from_word(f, bits):
    n = len(f)
    rotation = Matrix(n, n, lambda i, j: int(i == j + 1) - int(i == 0 and j == n - 1))
    pi = eye(n) + rotation
    u = Matrix(f)
    valuation = 0
    pinv = pi.inv()
    while sum(map(int, u)) % 2 == 0:
        u = pinv * u
        assert all(a.q == 1 for a in u)
        valuation += 1
    ring = Ring(n, bits)
    normalized = ring.reduce(tuple(u))
    pi_ratio = ring.reduce((1, -1, 1, -1, 1) + (0,) * (n - 5))
    y = ring.mul(ring.pow(pi_ratio, valuation),
                 ring.mul(automorphism(normalized, 5), ring.pow(normalized, -1)))
    b = complementary_exponent(n)
    result = ring.pow(y, -2)
    for j in range(1, b):
        result = ring.mul(result, ring.pow(automorphism(y, pow(5, j, 2 * n)), -1))
    return result, y, valuation


def gaussian_mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def gaussian_gcd(a, b):
    while b != (0, 0):
        norm = sum(x * x for x in b)
        numerator = gaussian_mul(a, (b[0], -b[1]))
        rounded = tuple((2 * x + norm) // (2 * norm) for x in numerator)
        amended = gaussian_mul(rounded, b)
        a, b = b, tuple(x - y for x, y in zip(a, amended))
    return a


def quotient_kernel_basis(y, bits):
    n = len(y)
    ring = Ring(n, bits)
    basis = eye(n)
    cols = []
    for j in range(n):
        column = tuple(int(x) for x in basis[:, j])
        change = automorphism(column, 5)
        product = ring.mul(y, column)
        cols.append(Matrix([(a - b) % ring.q for a, b in zip(change, product)]))
    rows = Matrix.hstack(*cols)
    dual_center = hermite_normal_form((ring.q * basis).row_join(rows.T))
    primal = ring.q * dual_center.inv().T
    assert all(x.q == 1 for x in primal)
    return primal


def quotient_kernel_words(y, prime, root, bits, cap):
    n = len(y)
    q = 1 << bits
    primal = quotient_kernel_basis(y, bits)
    inner = primal.inv() * (q * eye(n))
    assert all(x.q == 1 for x in inner)
    height = hermite_normal_form(Matrix([[int(x) for x in row] for row in inner.tolist()]))
    count = abs(int(inner.det()))
    basis = [list(map(int, primal[:, j])) for j in range(n)]
    accepted = []
    weights = [pow(root, j, prime) for j in range(n)]
    for digits in product(*(range(int(height[j, j])) for j in range(n))):
        word = tuple((sum(a * col[i] for a, col in zip(digits, basis)) + q // 2) % q - q // 2
                     for i in range(n))
        cost = sum(v * v for v in word)
        if 0 < cost <= cap and sum(a * b for a, b in zip(word, weights)) % prime == 0:
            accepted.append(word)
    return count, accepted


def gaussian_line_word(y, prime, root, bits):
    n = len(y)
    Ring(n, bits)
    half = n // 2
    primal = quotient_kernel_basis(y, bits).T
    shortened = tuple(map(int, fmpz_mat([[int(x) for x in row] for row in primal.tolist()]).lll().tolist()[0]))
    packets = [(shortened[j], shortened[j + half]) for j in range(half)]
    common = (0, 0)
    for element in packets:
        common = gaussian_gcd(common, element)
    divisor = sum(x * x for x in common)
    coefficients = []
    for element in packets:
        numerator = gaussian_mul(element, (common[0], -common[1]))
        assert all(x % divisor == 0 for x in numerator)
        coefficients.append(tuple(x // divisor for x in numerator))
    values = tuple(u[j] for j in (0, 1) for u in coefficients)
    if sum(x * pow(root, j, prime) for j, x in enumerate(values)) % prime:
        residue_i = pow(root, half, prime)
        factor = gaussian_gcd((prime, 0), (-residue_i, 1))
        assert sum(v * v for v in factor) == prime
        coefficients = [gaussian_mul(a, factor) for a in coefficients]
        values = tuple(u[j] for j in (0, 1) for u in coefficients)
    assert sum(x * pow(root, j, prime) for j, x in enumerate(values)) % prime == 0
    return values


def control(p, root, word, bits):
    n = len(word)
    assert sum(x * pow(root, j, p) for j, x in enumerate(word)) % p == 0
    ratio, expected, valuation = read_ratio_from_word(word, bits)
    decoded = log_quotient(ratio, n, bits)
    ring = Ring(n, bits - 1)
    expected = ring.reduce(expected)
    orbit = [ring.mul(expected, ring.pow(ring.zeta, 4 * i)) for i in range(n // 2)]
    assert decoded in orbit
    print(f"n={n} p={p} valuation={valuation} ratio_bits={bits} recovered_bits={bits-1} "
          f"rotation={orbit.index(decoded)} unit_generators={2*n}")
    budget = sum(x * x for x in word)
    low_bits = max(2, (2 * isqrt(budget)).bit_length())
    low_reading, _, _ = read_ratio_from_word(word, low_bits + 1)
    low_quotient = log_quotient(low_reading, n, low_bits + 1)
    count, low_words = quotient_kernel_words(low_quotient, p, root, low_bits, budget)
    assert count == ((1 << (2 * low_bits)) * (n // 2)**2) >> bool(valuation)
    assert low_words and min(sum(x * x for x in w) for w in low_words) == budget
    print(f"n={n} p={p} short_reading_bits={low_bits+1} exact_kernel={count} "
          f"native_outputs={len(low_words)}")
    lower = (1 << (n + 1)) * n * budget**2
    precision = 2
    while (1 << (2 * precision)) <= lower:
        precision += 1
    high_ratio, _, _ = read_ratio_from_word(word, precision + 1)
    y = log_quotient(high_ratio, n, precision + 1)
    candidate = gaussian_line_word(y, p, root, precision)
    assert sum(d * d for d in candidate) == budget
    print(f"n={n} p={p} full_word_bits={precision+1} native_energy={budget}")


def other_pair_factor(n):
    m = n // 2
    known = {1, complementary_exponent(n)}
    group = [pow(5, i, 2 * n) for i in range(m)]
    u, v = next(
        (j, group.index((2 - group[j]) % (2 * n)))
        for j in range(1, m, 2)
        if {j, group.index((2 - group[j]) % (2 * n))} != known
    )
    original = fmpq_poly([2] + [1] * (complementary_exponent(n) - 1))
    alternate = fmpq_poly([int(i < u) + int(i < v) for i in range(max(u, v))])
    period = fmpq_poly([1] * m)
    common, inverse, _ = original.xgcd(period)
    assert common == 1
    map_poly = alternate * inverse % period
    assert all(coefficient.q % 2 for coefficient in map_poly.coeffs())
    return u, v, map_poly.coeffs()


def multiplicative_map(value, coeffs, n, bits):
    ring = Ring(n, bits)
    result = ring.one
    exponent_period = n * ring.q
    for j, coefficient in enumerate(coeffs):
        exponent = int(coefficient.p) * pow(int(coefficient.q), -1, exponent_period)
        result = ring.mul(result, ring.pow(automorphism(value, pow(5, j, 2 * n)), exponent))
    return result


def partial_window_join():
    n, p, root, half_bits = 32, 5953, 2840, 12
    word = tuple(int(i in (0, 5, 16, 19)) for i in range(n))
    bits = 2 * half_bits
    ring = Ring(n, bits)
    coarse_q = 1 << half_bits
    reading, expected_y, _ = read_ratio_from_word(word, bits)
    anchor = tuple(x % coarse_q for x in reading)
    u, v, coeffs = other_pair_factor(n)
    alt = multiplicative_map(reading, coeffs, n, bits)
    base_alt = multiplicative_map(anchor, coeffs, n, bits)
    directly = ring.one
    for count in (u, v):
        for exponent in range(count):
            directly = ring.mul(directly, ring.pow(automorphism(expected_y, pow(5, exponent, 2 * n)), -1))
    assert alt == directly

    def normalized_difference(value, base):
        raw = ring.mul(value, ring.pow(base, -1))
        output = [(x - y) % ring.q for x, y in zip(raw, ring.one)]
        assert all(x % coarse_q == 0 for x in output)
        return tuple(x // coarse_q for x in output)

    left = normalized_difference(reading, anchor)
    right = normalized_difference(alt, base_alt)
    columns = []
    for i in range(n):
        e = tuple(int(j == i) for j in range(n))
        col = [0] * n
        for j, coefficient in enumerate(coeffs):
            factor = int(coefficient.p) * pow(int(coefficient.q), -1, coarse_q) % coarse_q
            for r, x in enumerate(automorphism(e, pow(5, j, 2 * n))):
                col[r] = (col[r] + factor * x) % coarse_q
        columns.append(col)
    rows = []
    target = []
    for i in range(n):
        if i % 2 == 0:
            rows.append([int(i == j) for j in range(n)])
            target.append(left[i])
        else:
            rows.append([col[i] for col in columns])
            target.append(right[i])
    assert Matrix(rows).det() % 2
    unknown = linear_congruence(rows, target, half_bits)
    result = ring.mul(anchor, tuple(x + coarse_q * y for x, y in zip(ring.one, unknown)))
    assert result == reading
    y = log_quotient(result, n, bits)
    decoded = gaussian_line_word(y, p, root, bits - 1)
    assert sum(x * x for x in decoded) == 4
    print(f"partial windows n={n} p={p} second_exponents=({u},{v}) "
          f"individual_free_bits={n*half_bits//2} joint_free_bits=0 recovered_energy=4")


if __name__ == "__main__":
    control(337, 191, (-2, 1, 0, 0, 1, 0, 0, 0), 4)
    control(881, 767, (-1, -1, 0, 1, -1, -1, 1, -1), 5)
    control(5953, 2840, tuple(int(i in (0, 5, 16, 19)) for i in range(32)), 4)
    partial_window_join()
