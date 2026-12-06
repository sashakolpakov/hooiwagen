"""Recover all degree-bounded keys mod ell**t from an ordinary product mod ell**(2*t).

The forward operation uses a polynomial at the higher precision.  The inverse
requires an input odd prime ell, a unit gamma and ord_ell(gamma**2)>degree.
The exhaustive forward oracle in audit_small is independent of the inverse.
"""

from collections import Counter, defaultdict
from itertools import product
from random import Random
from secrets import randbelow


def coded_product(coefficients, gamma, modulus):
    out = [0] * (2 * len(coefficients) - 1)
    rotated = [a * pow(gamma, j, modulus) % modulus for j, a in enumerate(coefficients)]
    for i, a in enumerate(coefficients):
        for j, b in enumerate(rotated):
            out[i + j] += a * b
    return tuple(z % modulus for z in out)


def valuation(x, prime, limit):
    if x == 0:
        return limit
    j = 0
    while x % prime == 0:
        x //= prime
        j += 1
    return j


def pencil_matrix(z, degree, gamma, modulus):
    # Row k is the coefficient of T**k in Z(T)V(gamma**2 T)-Z(gamma T)V(T).
    powers = [pow(gamma, i, modulus) for i in range(2 * degree + 1)]
    rows = []
    for k in range(3 * degree + 1):
        row = []
        for j in range(degree + 1):
            i = k - j
            coeff = z[i] * (powers[2 * j] - powers[i]) if 0 <= i < len(z) else 0
            row.append(coeff % modulus)
        rows.append(row)
    return rows


def normalized_pencil(z, degree, prime, gamma, modulus, work):
    rows = pencil_matrix(z, degree, gamma, modulus)
    pivot_columns = []
    for j in range(degree + 1):
        rank = len(pivot_columns)
        p = next((i for i in range(rank, len(rows)) if rows[i][j] % prime), None)
        if p is None:
            continue
        pivot_columns.append(j)
        rows[rank], rows[p] = rows[p], rows[rank]
        inv = pow(rows[rank][j], -1, modulus)
        rows[rank] = [x * inv % modulus for x in rows[rank]]
        for i, row in enumerate(rows):
            if i != rank and row[j]:
                multiplier = row[j]
                rows[i] = [
                    (x - multiplier * y) % modulus for x, y in zip(row, rows[rank])
                ]
        work["unit pivots"] += 1
    if len(pivot_columns) == degree + 1:
        return None, "field pencil has trivial kernel"
    if len(pivot_columns) != degree:
        raise AssertionError("order bound implies pencil has nullity at most one")
    free = next(j for j in range(degree + 1) if j not in pivot_columns)
    result = [0] * (degree + 1)
    result[free] = 1
    for i, j in enumerate(pivot_columns):
        result[j] = -rows[i][free] % modulus
    if any(sum(x * a for x, a in zip(row, result)) % modulus for row in rows):
        return None, "normalized pencil fails at higher precision"
    return tuple(result), "normalized"


def root_mod_prime(a, prime, work):
    if pow(a, (prime - 1) // 2, prime) != 1:
        return None
    if prime % 4 == 3:
        return pow(a, (prime + 1) // 4, prime)
    odd, twos = prime - 1, 0
    while odd % 2 == 0:
        odd //= 2
        twos += 1
    # A uniformly sampled nonzero field element is a nonsquare with probability 1/2.
    # Try 2 first so that the small exhaustive replay is deterministic.
    nonresidue = 2
    while pow(nonresidue, (prime - 1) // 2, prime) == 1:
        work["nonresidue search misses"] += 1
        nonresidue = 1 + randbelow(prime - 1)
    c = pow(nonresidue, odd, prime)
    x = pow(a, (odd + 1) // 2, prime)
    b = pow(a, odd, prime)
    while b != 1:
        u, j = b, 0
        while u != 1:
            u = u * u % prime
            j += 1
        h = pow(c, 1 << (twos - j - 1), prime)
        x = x * h % prime
        c = h * h % prime
        b = b * c % prime
        twos = j
    return x


def square_root(a, prime, precision, work):
    root = root_mod_prime(a % prime, prime, work)
    if root is None:
        return None
    k = 1
    while k < precision:
        k = min(2 * k, precision)
        modulus = prime**k
        root = (root - (root * root - a) * pow(2 * root, -1, modulus)) % modulus
        work["Hensel doublings"] += 1
    return root


def inverse(z, degree, prime, t, gamma, work):
    if prime < 3 or prime % 2 == 0 or t < 1 or degree < 0 or len(z) != 2 * degree + 1:
        raise ValueError("invalid input dimensions, prime or precision")
    if gamma % prime == 0 or any(
        pow(gamma, 2 * i, prime) == 1 for i in range(1, degree + 1)
    ):
        raise ValueError("gamma is not a unit of sufficient squared order")
    low_mod, high_mod = prime**t, prime ** (2 * t)
    z = tuple(a % high_mod for a in z)
    v = min(valuation(a, prime, 2 * t) for a in z)
    if v == 2 * t:
        return {(0,) * (degree + 1)}, "zero"
    if v % 2:
        return set(), "odd product valuation"
    w = v // 2
    precision = 2 * (t - w)
    modulus = prime**precision
    primitive_product = tuple(a // prime**v for a in z)
    shape, reason = normalized_pencil(
        primitive_product, degree, prime, gamma, modulus, work
    )
    if shape is None:
        return set(), reason
    template = coded_product(shape, gamma, modulus)
    j = next(i for i, a in enumerate(template) if a % prime)
    a = primitive_product[j] * pow(template[j], -1, modulus) % modulus
    if a % prime == 0 or any(
        (a * x - y) % modulus for x, y in zip(template, primitive_product)
    ):
        return set(), "product is not a unit multiple of template"
    root = square_root(a, prime, precision, work)
    if root is None:
        return set(), "nonsquare scalar despite compatible pencil"
    answers = set()
    for sign in (1, -1):
        lifted = tuple(sign * prime**w * root * x for x in shape)
        if coded_product(lifted, gamma, high_mod) != z:
            raise AssertionError("computed lift did not reproduce original product")
        answers.add(tuple(x % low_mod for x in lifted))
    return answers, "roots"


def audit_small():
    # All 625 higher-precision keys; all 15,625 possible product inputs.
    prime, t, degree, gamma = 5, 1, 1, 2
    low_mod, high_mod = prime**t, prime ** (2 * t)
    oracle = defaultdict(set)
    for key in product(range(high_mod), repeat=degree + 1):
        z = coded_product(key, gamma, high_mod)
        oracle[z].add(tuple(x % low_mod for x in key))
    outcomes, work = Counter(), Counter()
    for z in product(range(high_mod), repeat=2 * degree + 1):
        keys, status = inverse(z, degree, prime, t, gamma, work)
        assert keys == oracle.get(z, set())
        outcomes[status] += 1
    print(
        "exhaustive ell=5 t=1 d=1", dict(sorted(outcomes.items())), "costs", dict(work)
    )


def higher_precisions():
    prime, t, degree = 107, 32, 8
    gamma = next(
        g
        for g in range(2, prime)
        if all(pow(g, 2 * j, prime) != 1 for j in range(1, degree + 1))
    )
    high_mod, low_mod = prime ** (2 * t), prime**t
    work = Counter()
    random = Random(20261204)
    trials = 0
    for w in (0, 1, t // 2, t - 1, t):
        for pivot in (0, 3, degree):
            raw = [random.randrange(high_mod) for _ in range(degree + 1)]
            for j in range(pivot):
                raw[j] *= prime
            raw[pivot] = 1 + prime * raw[pivot]
            key = tuple(prime**w * x for x in raw)
            got, _ = inverse(
                coded_product(key, gamma, high_mod), degree, prime, t, gamma, work
            )
            assert got == {tuple(sign * x % low_mod for x in key) for sign in (1, -1)}
            trials += 1
    # Multiplication of a genuine primitive product by -1 preserves every
    # linear pencil row; -1 is a nonsquare in F_107.
    key = [3, 0, 4, 5, 0, 0, 1, 0, 2]
    decoy = tuple(-a for a in coded_product(key, gamma, high_mod))
    result, reason = inverse(decoy, degree, prime, t, gamma, work)
    assert not result and reason == "nonsquare scalar despite compatible pencil"
    print(
        f"high precision ell={prime} gamma={gamma} t={t} d={degree} "
        f"product bits={high_mod.bit_length()} positive trials={trials} decoy={reason}; costs={dict(work)}"
    )


def short_order_collision():
    prime, t, gamma = 7, 3, -1
    modulus = prime ** (2 * t)
    p, q = (1, 1), (1, -1)
    assert coded_product(p, gamma, modulus) == coded_product(q, gamma, modulus)
    assert p != q and p != tuple(-x for x in q)
    try:
        inverse(coded_product(p, gamma, modulus), 1, prime, t, gamma, Counter())
    except ValueError:
        print(
            "short order: 1+T and 1-T both produce 1-T^2; inverse guard rejects gamma=-1"
        )
    else:
        raise AssertionError("short squared order was accepted")


def compatible_wrong_shape():
    # gamma mod 7 has order 3.  Its Teichmueller lift below still has order 3
    # mod 49.  With d=2 the order hypothesis holds, yet Z(T)=1+T**3
    # passes the constant-shape linear pencil without being a constant product.
    prime, t, degree, gamma = 7, 1, 2, 30
    assert pow(gamma, 3, 49) == 1
    result, status = inverse((1, 0, 0, 1, 0), degree, prime, t, gamma, Counter())
    assert not result and status == "product is not a unit multiple of template"
    print(
        "sufficient order, wrong shape: 1+T^3 passes constant pencil but fails product verification"
    )


if __name__ == "__main__":
    audit_small()
    higher_precisions()
    compatible_wrong_shape()
    short_order_collision()
