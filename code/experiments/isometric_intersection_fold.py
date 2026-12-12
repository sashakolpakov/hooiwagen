"""Exact conductor-intersection fold with an input-supplied nonisometric map."""

from fractions import Fraction
from math import isqrt

from flint import fmpq_mat, fmpq_poly, fmpz_mat
from rational_control_line_cuts import (
    audit,
    basis,
    dot,
    energy,
    evaluate,
    orthogonal_data,
    shift,
    standard,
    wedge,
)


def native_basis(n, p, omega):
    rows = [list(row) for row in standard(n)]
    inv = pow(pow(omega, n - 1, p), -1, p)
    for j in range(n - 1):
        rows[j][-1] = -pow(omega, j, p) * inv % p
    rows[-1][-1] = p
    return rows


def line_basis(h, p, omega):
    n = len(h)
    constraints = [(pow(omega, j, p), *wedge(h, e)) for j, e in enumerate(standard(n))]
    constraints.append((-p, *([0] * (n // 2))))
    hnf, left = fmpz_mat(constraints).hnf(transform=True)
    rows = [v[:n] for r, v in zip(basis(hnf), basis(left)) if not any(r)]
    assert len(rows) == n // 2
    return basis(fmpz_mat(rows).lll(delta=0.75, eta=0.51, gram="exact"))


def shortest(rows):
    diag, mu = orthogonal_data(rows)
    bound = min(map(energy, rows))
    best = None
    coeffs = [0] * len(rows)

    def visit(k, used):
        nonlocal best, bound
        if k < 0:
            if any(coeffs) and (best is None or used < bound):
                best = tuple(dot(coeffs, col) for col in zip(*rows))
                bound = energy(best)
            return
        center = sum(
            (coeffs[j] * mu[j][k] for j in range(k + 1, len(rows))), Fraction(0)
        )
        limit = Fraction(bound - used, diag[k]) * center.denominator**2
        if limit < 0:
            return
        lim = isqrt(limit.numerator // limit.denominator)
        lo = -((lim + center.numerator) // center.denominator)
        hi = (lim - center.numerator) // center.denominator
        for val in range(lo, hi + 1):
            coeffs[k] = val
            visit(k - 1, used + diag[k] * (val + center) ** 2)

    visit(len(rows) - 1, Fraction(0))
    assert best is not None
    return best


def sigma(poly, n):
    return fmpq_poly([(-1) ** j * poly[j] for j in range(n)])


def child_test(n, p, omega):
    assert pow(omega, n, p) == p - 1
    m = n // 2
    original = native_basis(n, p, omega)
    reduced = basis(fmpz_mat(original).lll(delta=0.75, eta=0.51, gram="exact"))
    cap = min(map(energy, reduced))
    h = next(row for row in reduced if energy(row) > cap)
    modulo = fmpq_poly([1] + [0] * (n - 1) + [1])
    gen = fmpq_poly(list(h))
    gcd, inv, _ = sigma(gen, n).xgcd(modulo)
    assert gcd == 1
    c = gen * inv % modulo
    assert c * sigma(c, n) % modulo == 1

    def image(word):
        poly = c * sigma(fmpq_poly(list(word)), n) % modulo
        return [poly[j] for j in range(n)]

    c_energy = sum(c[j] ** 2 for j in range(n))
    assert c_energy != 1
    transform = fmpq_mat([image(row) for row in original]) * fmpq_mat(original).inv()
    numer, denom = transform.numer_denom()
    congruence = basis(numer) + [
        tuple(-int(denom) * v for v in row) for row in standard(n)
    ]
    hnf, left = fmpz_mat(congruence).hnf(transform=True)
    intersection = [v[:n] for r, v in zip(basis(hnf), basis(left)) if not any(r)]
    index = abs(int(fmpz_mat(intersection).det()))

    lower = line_basis(h, p, omega)
    uc = shortest(lower)
    d_rows = [
        tuple(map(sum, zip(*(shift(row, 2 * j) for j in range(m // 2)))))
        for row in lower
    ]
    u = shortest(d_rows)
    assert image(u) == list(u)
    corrected = []
    for j in range(2 * m):
        total = tuple(a + b for a, b in zip(u, shift(u, 2 * j + 1)))
        twice = tuple(a + b for a, b in zip(total, shift(total, m)))
        if any(v % 2 for v in twice):
            continue
        z = tuple(v // 2 for v in twice)
        if evaluate(z, omega, p):
            continue
        mate = image(z)
        if any(v.denominator != 1 for v in mate):
            continue
        mate = tuple(map(int, mate))
        if evaluate(mate, omega, p):
            continue
        corrected.append((energy(z), energy(mate), z))
    target, paired, word = min(corrected)
    assert image(image(word)) == list(word)
    # Unrestricted enumeration comes strictly after constructing the target.
    truth = audit(n, p, omega, cap)
    ground_energy = min(map(energy, truth))
    assert target == ground_energy == cap and paired == target + 2
    assert energy(uc) == energy(u) == target + 1 and index >= 1
    print(
        f"n={n} p={p} source={energy(h)} q(T1)={c_energy} "
        f"intersection index={index} C={energy(uc)} D={energy(u)} "
        f"corrected={target} mate={paired} original minimum count={len(truth)}"
    )
    print(f"  source {h}, recovered {word}, mate {tuple(map(int, image(word)))}")
    return target, paired, index


if __name__ == "__main__":
    child_test(4, 97, 64)
    child_test(8, 17, 3)
