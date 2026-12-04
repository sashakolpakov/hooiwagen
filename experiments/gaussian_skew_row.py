"""Price one supplied affine row on two Galois ratios via an integer lattice.

The fixture uses a known minimum and an independent foreign word to build
the row. The selector receives only that modular row, the native data and
cap. Exhaustive physical enumeration is used for the independent check.
"""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from dyadic_quartic_inverse import inverse, multiply, phi, rotate, sigma
from flint import fmpz_mat
from gaussian_resultant_lifts import gaussian_i_mod
from reflected_quartic_pair import evaluate, norm_to_half

N, P, OMEGA, CAP = 8, 97, 8, 4
B = N // 2
ONE = (1,) + (0,) * (N - 1)
ZERO = (0,) * N


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def subtract(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def exterior_pair(x, y):
    return (
        subtract(multiply(x[1], y[2]), multiply(x[2], y[1])),
        subtract(multiply(x[2], y[0]), multiply(x[0], y[2])),
        subtract(multiply(x[0], y[1]), multiply(x[1], y[0])),
    )


def conjugate_tuple(w):
    return (w, sigma(w, 5), sigma(w, 25))


def project(x, t):
    modulus, root = 5**t, gaussian_i_mod(t)
    return tuple((a + root * b) % modulus for a, b in zip(x[:B], x[B:], strict=True))


def unit_divide(x, divisor, t):
    modulus = 5**t
    cols = []
    v = divisor
    for _ in range(B):
        cols.append(project(v, t))
        v = rotate(v)
    matrix = fmpz_mat(cols).transpose()
    det = int(matrix.det())
    if det % 5 == 0:
        return None
    # Matrix inversion is exact over Q; its determinant clears denominators.
    integer_inv = fmpz_mat(as_rows(matrix.inv() * det))
    rhs = fmpz_mat([[r] for r in project(x, t)])
    out = integer_inv * rhs
    return (
        tuple(int(out[j, 0]) * pow(det, -1, modulus) % modulus for j in range(B))
        + (0,) * B
    )


def gram_schmidt(rows):
    orthogonal, squared, coefficients = [], [], []
    for row in rows:
        current = list(map(Fraction, row))
        mu = []
        for earlier, norm in zip(orthogonal, squared, strict=True):
            multiplier = dot(row, earlier) / norm
            mu.append(multiplier)
            current = [
                a - multiplier * b for a, b in zip(current, earlier, strict=True)
            ]
        norm = dot(current, current)
        assert norm > 0
        squared.append(norm)
        orthogonal.append(current)
        coefficients.append(mu)
    return squared, coefficients


def sphere(rows, bound):
    lengths, mu = gram_schmidt(rows)
    coefficients = [0] * len(rows)

    def visit(j, left):
        if j < 0:
            yield tuple(dot(col, coefficients) for col in zip(*rows, strict=True))
            return
        center = -sum(
            (coefficients[i] * mu[i][j] for i in range(j + 1, len(rows))), Fraction(0)
        )
        numerator, denominator = center.as_integer_ratio()
        # |denominator * x - numerator|² <= (left/length) denominator²
        square = left * denominator**2 / lengths[j]
        width = isqrt(square.numerator // square.denominator)
        for x in range(
            -((width - numerator) // denominator),
            (numerator + width) // denominator + 1,
        ):
            coefficients[j] = x
            yield from visit(j - 1, left - lengths[j] * (x - center) ** 2)

    yield from visit(len(rows) - 1, Fraction(bound))


def as_rows(matrix):
    return [[int(x) for x in row] for row in matrix.tolist()]


def cheap_prefix(c, t, tuple_bound):
    # The modular condition is u2 = c[0]u0 + c[1]u1 mod lambda^t.
    basis = []
    for pos, field_coeff in enumerate(c):
        mono, coeff = ONE, field_coeff
        for _ in range(N):
            basis.append((*mono, *ZERO, *coeff) if pos == 0 else (*ZERO, *mono, *coeff))
            mono, coeff = rotate(mono), rotate(coeff)
    scale = ONE
    for _ in range(t):
        scale = multiply(scale, (2, 0, 0, 0, 1, 0, 0, 0))
    for _ in range(N):
        basis.append((*ZERO, *ZERO, *scale))
        scale = rotate(scale)
    lattice = fmpz_mat(basis)
    assert abs(int(lattice.det())) == 5 ** (B * t)
    reduced = lattice.lll(delta=0.75, eta=0.501)
    rows = as_rows(reduced)
    lengths, mu = gram_schmidt(rows)
    # Check exact LLL size reduction with 1/2 and the 3/4 Lovasz inequality.
    assert all(abs(q) <= Fraction(1, 2) for entry in mu for q in entry)
    assert all(
        lengths[i] >= (Fraction(3, 4) - mu[i][i - 1] ** 2) * lengths[i - 1]
        for i in range(1, len(lengths))
    )
    stop = max(
        (j + 1 for j, length in enumerate(lengths) if length <= tuple_bound), default=0
    )
    return [tuple(tuple(row[i : i + N]) for i in (0, N, 2 * N)) for row in rows[:stop]]


def solve(c, t, word_bound):
    short = cheap_prefix(c, t, 3 * word_bound)
    if not short:
        return set(), (0, 0, 0, 0)
    direction = None
    for left, right in combinations(short, 2):
        d = exterior_pair(left, right)
        if any(any(z) for z in d):
            direction = d
            break
    if direction is None:
        # A K-line has a two-coordinate annihilator.
        a = short[0]
        i = next(j for j, value in enumerate(a) if any(value))
        j = (i + 1) % 3
        d = [ZERO, ZERO, ZERO]
        d[i], d[j] = a[j], tuple(-q for q in a[i])
        direction = tuple(d)

    def relation(z):
        return add(
            add(multiply(direction[0], z[0]), multiply(direction[1], z[1])),
            multiply(direction[2], z[2]),
        )

    assert all(not any(relation(row)) for row in short)
    cols = []
    mono = ONE
    for _ in range(N):
        cols.append(relation(conjugate_tuple(mono)))
        mono = rotate(mono)
    hermite, transformation = fmpz_mat(cols).hnf(transform=True)
    kernel = [
        a
        for a, b in zip(as_rows(transformation), as_rows(hermite), strict=True)
        if not any(b)
    ]
    assert len(kernel) <= 4
    kernel = as_rows(fmpz_mat(kernel).lll()) if kernel else []
    found, tags, passed = set(), 0, 0
    for w in sphere(kernel, word_bound) if kernel else []:
        if not any(w):
            continue
        tags += 1
        if evaluate(w, OMEGA, P) != 0:
            continue
        a, b = norm_to_half(norm_to_half(w))
        field_norm = a * a + b * b
        root = isqrt(isqrt(field_norm))
        if root**4 != field_norm:
            continue
        # All original integral quartic tags have fourth-power absolute norm.
        if any(
            project(
                subtract(
                    conjugate_tuple(w)[2],
                    add(multiply(c[0], w), multiply(c[1], conjugate_tuple(w)[1])),
                ),
                t,
            )
        ):
            continue
        passed += 1
        found.update(inverse(w, CAP, P, OMEGA)[0])
    return found, (len(short), len(kernel), tags, passed)


def physical_words():
    for e in range(1, CAP + 1):
        for sites in combinations(range(N), e):
            for signs in product((-1, 1), repeat=e):
                word = [0] * N
                for i, s in zip(sites, signs, strict=True):
                    word[i] = s
                yield tuple(word)
        if e == 4:
            for j in range(N):
                for s in (-2, 2):
                    word = [0] * N
                    word[j] = s
                    yield tuple(word)


def main():
    physical = list(physical_words())
    native = [x for x in physical if evaluate(x, OMEGA, P) == 0]
    seed = (1, 0, -1, 0, -1, 0, 0, -1)
    assert seed in native and any(project(phi(seed), 1))
    # ||W||_2 <= ||f||_1³ ||f||_2 and integer x² >= |x|.
    bound = min(CAP, isqrt(N * CAP)) ** 6 * CAP
    rank = 3 * N
    length_bound = rank * 2**rank * (3 * bound)
    t = 1
    while 5 ** (2 * B * t) <= length_bound**rank:
        t += 1
    reference = (1, -1, 0, 1, 1, 0, 0, 0)
    assert evaluate(reference, OMEGA, P) != 0 and any(project(phi(reference), 1))
    d = exterior_pair(conjugate_tuple(phi(seed)), conjugate_tuple(phi(reference)))
    c = [unit_divide(tuple(-v for v in value), d[2], t) for value in d[:2]]
    assert all(x is not None for x in c)
    print("n,p,Gaussian depth, ambient rank:", N, P, t, rank)
    for label, coeffs in (
        ("supplied incident plane", c),
        ("foreign plane", [ONE, ONE]),
    ):
        found, stages = solve(coeffs, t, bound)
        truth = set()
        for x in native:
            w, u, v = conjugate_tuple(phi(x))
            if not any(
                project(
                    subtract(v, add(multiply(coeffs[0], w), multiply(coeffs[1], u))), t
                )
            ):
                truth.add(x)
        assert found == truth
        if label.startswith("supplied"):
            assert seed in found and stages[1] == 4
        print(
            label,
            "prefix rows / skew real dimension / bounded tags / exact inversions:",
            stages,
            "native words:",
            len(found),
        )
    print("Physical words and native words at cap:", len(physical), len(native))


if __name__ == "__main__":
    main()
