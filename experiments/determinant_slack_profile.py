"""Replay certified relative decoding on a deliberately inflated profile envelope."""

from fractions import Fraction
from math import isqrt

from deterministic_gram_lll import lll_basis, nearest_integer
from exact_svp import ldl
from flint import arb, ctx, fmpq, fmpq_mat, fmpq_poly, fmpz


def mul_matrix(value, field):
    n = field.degree()
    columns = [((value * fmpq_poly([0] * k + [1])) % field) for k in range(n)]
    return fmpq_mat([[p[j] for p in columns] for j in range(n)])


def gram(basis, metric):
    return basis.transpose() * metric * basis


def rational_rows(matrix):
    return tuple(
        tuple(
            Fraction(int(matrix[i, j].p), int(matrix[i, j].q))
            for j in range(matrix.ncols())
        )
        for i in range(matrix.nrows())
    )


def lll_on_gram(basis, metric):
    return basis * fmpq_mat(
        [list(row) for row in lll_basis(rational_rows(gram(basis, metric)))]
    )


def ideal_basis(root, prime, n, real=False):
    dim = n // 2 if real else n
    residues = [pow(root, col, prime) for col in range(dim)]
    if real:
        residues[1:] = [
            (value + pow(root, -col, prime)) % prime
            for col, value in enumerate(residues[1:], 1)
        ]
    basis = [[0] * dim for _ in range(n)]
    basis[0][0] = prime
    for col in range(1, dim):
        basis[0][col] = -residues[col]
        basis[col][col] = 1
        if real:
            basis[n - col][col] = -1
    return fmpq_mat(basis)


def nearest_plane(basis, metric, target):
    reduced = lll_on_gram(basis, metric)
    reduced_gram = gram(reduced, metric)
    rhs = reduced.transpose() * metric * target
    rcoords = rational_rows(reduced_gram.solve(rhs))
    lower, _ = ldl(rational_rows(reduced_gram))
    coords = [0] * reduced.ncols()
    for i in reversed(range(len(coords))):
        center = rcoords[i][0] + sum(
            lower[j][i] * (rcoords[j][0] - coords[j]) for j in range(i + 1, len(coords))
        )
        coords[i] = nearest_integer(center)
    return reduced * fmpq_mat([[v] for v in coords])


def embeds(poly, n):
    return [
        sum(arb(poly[j]) * (arb.pi() * fmpq(r * j, n)).cos() for j in range(n))
        for r in range(1, n, 2)
    ]


def vec(poly, n):
    return fmpq_mat([[poly[j]] for j in range(n)])


def vector_poly(vector):
    return fmpq_poly([vector[j, 0] for j in range(vector.nrows())])


def exact_sqrt(value):
    num, den = isqrt(int(value.p)), isqrt(int(value.q))
    assert num * num == value.p and den * den == value.q
    return fmpq(num, den)


def conjugate(poly, n):
    return fmpq_poly([poly[0]] + [-poly[n - j] for j in range(1, n)])


def evaluate(poly, root, prime):
    assert all(v.q == 1 for v in poly.coeffs())
    return (
        sum(int(val.p) * pow(root, j, prime) for j, val in enumerate(poly.coeffs()))
        % prime
    )


def run():
    n, p, omega, grade = 16, 11763130845074473217, 11760921391497905837, 243
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    m = n // 2
    cyclotomic = fmpq_poly([1] + [0] * (n - 1) + [1])
    # Literal upper envelope input. For this controlled test it was made by
    # inflating a known profile. The decoder below receives no physical word.
    w = fmpq_poly(
        [
            fmpq(1711, 5),
            fmpq(3, 4),
            0,
            fmpq(-77, 5),
            0,
            fmpq(-77, 5),
            0,
            0,
            0,
            0,
            0,
            fmpq(77, 5),
            0,
            fmpq(77, 5),
            0,
            fmpq(-3, 4),
        ]
    )
    assert w == conjugate(w, n)
    assert all(value > 0 for value in embeds(w, n))
    field_norm = exact_sqrt(cyclotomic.resultant(w))
    det_ratio = field_norm / p
    x = arb(det_ratio).log() / m
    g = (-x).exp()
    certified_radius = (x / 2).sqrt()
    gamma = fmpq(6, 5)
    assert gamma * certified_radius < g and 3 * certified_radius > g
    assert (-x).exp() > 1 - (-2 * x).exp()
    trace_slack = w[0] - grade
    assert trace_slack > fmpq(1, 2)

    inverse = mul_matrix(w, cyclotomic).inv()
    metric = inverse.transpose() * inverse
    basis = ideal_basis(omega, p, n, real=True)
    lift = nearest_plane(basis, metric, vec(w, n))
    h = vector_poly(lift)
    residual = vec(w, n) - lift
    relative_error = gram(residual, metric)[0, 0]
    assert 2 * arb(relative_error).sqrt() < g
    assert all(value > 0 for value in embeds(w - h, n))
    assert h == conjugate(h, n) and h[0] == grade
    assert evaluate(h, omega, p) == 0
    assert exact_sqrt(cyclotomic.resultant(h)) == p
    assert nearest_integer(Fraction(int(w[1].p), int(w[1].q))) != h[1]

    weighted_metric = mul_matrix(h, cyclotomic).inv()
    reduced = lll_on_gram(ideal_basis(omega, p, n), weighted_metric)
    assert gram(reduced, weighted_metric) == fmpq_mat(
        [[int(i == j) for i in range(n)] for j in range(n)]
    )
    generator = vector_poly(fmpq_mat([[reduced[j, 0]] for j in range(n)]))
    assert evaluate(generator, omega, p) == 0
    assert generator * conjugate(generator, n) % cyclotomic == h
    assert sum(coefficient * coefficient for coefficient in generator.coeffs()) == grade

    # Independent original minimum check from the certified unit cube. For any
    # quotient f/generator with at least two integral coordinates of squared
    # norm, the spectral lower bound already exceeds the original energy cap.
    assert all(2 * value > grade for value in embeds(h, n))
    print(f"n={n}, p={p}, omega={omega}, original grade={grade}")
    print(f"trace slack={trace_slack}, log determinant ratio / m={x.str(14)}")
    print(f"relative radius bound={certified_radius.str(14)}, nd={g.str(14)}")
    print(f"finite exact nearest-plane error^2={relative_error}")
    print(f"recovered exact profile coefficients={h.coeffs()}")
    print(f"recovered original word coefficients={generator.coeffs()}, weighted Gram=I")
    print("original grade is first nonzero; exactly 32 signed rotations")


if __name__ == "__main__":
    ctx.prec = 192
    run()
