"""Learn a finite Hermitian relation after the characteristic-zero span fills.

Requires python-flint and SymPy. No physical path list enters acquisition.
"""

from fractions import Fraction

from flint import fmpq_poly, fmpz_mat
from sympy import QQ, Poly, symbols

N = 8
M = N // 2
BASE = 2
PRIME = 257
DEPTH = 12
NOISE = 5**DEPTH
SCALE = 1 + 2 * M * NOISE


def local_i(depth):
    value = 2
    modulus = 5
    for _ in range(1, depth):
        digit = -(value * value + 1) // modulus * pow(2 * value, -1, 5) % 5
        value += digit * modulus
        modulus *= 5
    assert (value * value + 1) % modulus == 0
    return value


def module(rows, length, modulus):
    generators = list(rows)
    generators.extend(
        [modulus * int(i == j) for j in range(length)] for i in range(length)
    )
    hnf = fmpz_mat(generators).hnf()
    return [[int(hnf[i, j]) for j in range(length)] for i in range(length)]


def translate(row, delta, z, modulus):
    k, a, b, c, d, na, cross0, cross1, nb = row
    x, y, u, v = delta
    result = (
        k,
        a + k * x,
        b + k * y,
        c + k * u,
        d + k * v,
        na + 2 * (a * x - z * b * y) + k * (x * x - z * y * y),
        cross0 + a * u + c * x - z * (b * v + d * y) + k * (x * u - z * y * v),
        cross1 + b * u + c * y - a * v - d * x + k * (y * u - x * v),
        nb + 2 * (c * u - z * d * v) + k * (u * u - z * v * v),
    )
    return [v % modulus for v in result]


def graph_module(modulus, z):
    # Edges emit raw readings. All physical sums are scaled by 2*SCALE,
    # so a digit h_j contributes (2-X)(1-X²) h_j X^j integrally.
    active = (SCALE, -SCALE, SCALE - NOISE, NOISE - SCALE)
    inactive = (0, NOISE, -NOISE)
    origin = [[1] + [0] * 8]
    output = []
    paths = transfers = 0
    for parity in (0, 1):
        layer = {(False, False): (1, origin)}
        for j in range(N):
            on = j % 2 == parity
            unit = [0] * 4
            for shift, coeff in enumerate((2, -1, -2, 1)):
                site = j + shift
                unit[2 * (site % 2) + (site // 2) % 2] += coeff * pow(
                    z, site // 4, modulus
                )
            raw, counts = {}, {}
            for (shrunken, perturbed), (count, basis) in layer.items():
                for digit in active if on else inactive:
                    key = (
                        shrunken or (on and abs(digit) < SCALE),
                        perturbed or (not on and digit != 0),
                    )
                    counts[key] = counts.get(key, 0) + count
                    delta = [digit * v % modulus for v in unit]
                    raw.setdefault(key, []).extend(
                        translate(row, delta, z, modulus) for row in basis
                    )
                    transfers += len(basis)
            layer = {}
            for key, rows in raw.items():
                basis = [[x % modulus for x in row] for row in module(rows, 9, modulus)]
                layer[key] = counts[key], [row for row in basis if any(row)]
        for (shrunken, perturbed), (count, basis) in layer.items():
            if shrunken or not perturbed:
                paths += count
                output.extend(row[-4:] for row in basis)
    return module(output, 4, modulus), paths, transfers


def primitive_kernel(rows, modulus):
    # Unit pivots suffice on this measured module. Check every remaining
    # entry so that a nonzero torsion row cannot be silently discarded.
    work = [[x % modulus for x in row] for row in rows]
    pivots = []
    for col in range(4):
        j = len(pivots)
        r = next((r for r in range(j, len(work)) if work[r][col] % 5), None)
        if r is None:
            continue
        work[j], work[r] = work[r], work[j]
        inv = pow(work[j][col], -1, modulus)
        work[j] = [a * inv % modulus for a in work[j]]
        for r, old in enumerate(work):
            if r != j:
                work[r] = [(a - old[col] * b) % modulus for a, b in zip(old, work[j])]
        pivots.append(col)
    assert len(pivots) == 2 and not any(any(row) for row in work[2:])
    free = next(i for i in range(4) if i not in pivots)
    ans = [int(j == free) for j in range(4)]
    for i, pivot in enumerate(pivots):
        ans[pivot] = -work[i][free] % modulus
    assert all(sum(a * b for a, b in zip(r, ans)) % modulus == 0 for r in rows)
    return ans


def determinant_row(form, z, modulus):
    # Pairs represent O_F/P^T via Y²=z. The two cross readings are
    # actual coefficients of a*tau(b), without the trace factor 2.
    def mul(v, w):
        a, b = v
        c, d = w
        return ((a * c + z * b * d) % modulus, (a * d + b * c) % modulus)

    A, B0, B1, D = form
    B = (B0 * pow(2, -1, modulus) % modulus, B1 * pow(2 * z, -1, modulus) % modulus)
    conjugate = (B[0], -B[1])
    Y = (0, 1)
    y_conjugate = mul(Y, conjugate)
    U = tuple((-A * c - D * b) % modulus for c, b in zip(y_conjugate, B))
    square = mul(B, B)
    conjugate_square = mul(conjugate, conjugate)
    V0, V1 = mul(Y, tuple(a + b for a, b in zip(square, conjugate_square)))
    V = ((-z * A * A - D * D - V0) % modulus, -V1 % modulus)
    assert any(c % 5 for row in (U, V) for c in row)
    columns = [
        mul(w, ((1, 0), (0, 1), (z, 0), (0, z))[i]) for w in (U, V) for i in range(4)
    ]
    # Integral kernel of the two congruences, using zero HNF rows of
    # [columns ; modulus I_2] with the full unimodular transformation.
    matrix = fmpz_mat(columns + [(modulus, 0), (0, modulus)])
    hnf, transform = matrix.hnf(transform=True)
    raw = [
        [int(transform[i, j]) for j in range(2 * M)]
        for i in range(2 * M + 2)
        if not any(hnf[i, j] for j in range(2))
    ]
    return fmpz_mat(raw)


def recover_field_line(kernel, cap):
    rows = [[int(v) for v in r] for r in kernel.lll(gram="exact").tolist()]
    orthogonal, diag = [], []
    for row in rows:
        v = list(map(Fraction, row))
        for old, squared in zip(orthogonal, diag):
            scalar = sum(a * b for a, b in zip(v, old)) / squared
            v = [a - scalar * b for a, b in zip(v, old)]
        orthogonal.append(v)
        diag.append(sum(x * x for x in v))
    last = max(i for i, d in enumerate(diag) if d <= cap)
    assert last == M - 1
    X = fmpq_poly([0, 1])
    modulus = X**M + 1
    a0, b0 = fmpq_poly(rows[0][:M]), fmpq_poly(rows[0][M:])
    assert all(
        not ((a0 * fmpq_poly(r[M:]) - b0 * fmpq_poly(r[:M])) % modulus)
        for r in rows[: last + 1]
    )
    gcd, inv, _ = b0.xgcd(modulus)
    assert gcd == 1
    return (a0 * inv) % modulus


def factor_invariant(ratio):
    X, T = symbols("X T")
    field = QQ.alg_field_from_poly(Poly(X**M + 1, X), alias="Y")
    s = sum(
        (
            field.convert(QQ(int(v.numerator), int(v.denominator))) * field.unit**i
            for i, v in enumerate(ratio)
        ),
        field.zero,
    )
    polynomial = Poly.from_list([field.one, -s, field.unit], T, domain=field)
    _, factors = polynomial.factor_list()
    roots = []
    for factor, _ in factors:
        if factor.degree() == 1:
            a, b = factor.rep.to_list()
            roots.append(-b / a)
    assert len(roots) == 2 and -2 * field.one in roots and -field.unit / 2 in roots


def main():
    # Full rank at just one auxiliary residue already proves full rank over E.
    dense, count, _ = graph_module(13, 5)
    assert fmpz_mat(dense).det() == 1
    z = local_i(DEPTH)
    rows, same_count, calls = graph_module(NOISE, z)
    extra, same_again, _ = graph_module(5 * NOISE, local_i(DEPTH + 1))
    assert count == same_count == same_again
    smith = fmpz_mat(extra).snf()
    invariants = [int(smith[i, i]) for i in range(4)]
    assert invariants == [1, 1, NOISE, NOISE]
    form = primitive_kernel(rows, NOISE)
    kernel = determinant_row(form, z, NOISE)
    index = abs(int(kernel.det()))
    cap = 2 * M * M * 5**3
    assert index == NOISE**2 > cap**M
    ratio = recover_field_line(kernel, cap)
    factor_invariant(ratio)
    # Both named lines attain the known native minimum by the two rotations.
    for f in ([2, -1, 0, 0, 0, 0, 0, 0], [0, 2, -1, 0, 0, 0, 0, 0]):
        assert sum(v * (2**i) for i, v in enumerate(f)) % PRIME == 0
        assert sum(v * v for v in f) == 5
    print(
        f"{count} affordable signed paths; rational Hermitian rank 4; "
        f"{calls} finite-ring transfers at 5^{DEPTH}"
    )
    print(f"5-adic Smith invariants {invariants}; index {index} > {cap}^{M}")
    print(
        "four surviving integral directions span one invariant F-line; "
        "factorization returns -2, -Y/2, both attaining native energy five"
    )


if __name__ == "__main__":
    main()
