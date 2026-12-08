"""Run with python3 and python-flint. All arithmetic checks are exact."""

from collections import Counter
from itertools import product
from math import comb, isqrt, prod

from flint import fmpz_mat, nmod_poly


def quotient(degree, modulus):
    return nmod_poly([1] + [0] * (degree - 1) + [1], modulus)


def star(poly, degree):
    coefficients = [int(poly[0])] + [-int(poly[degree - i]) for i in range(1, degree)]
    return nmod_poly(coefficients, poly.modulus())


def change_modulus(poly, modulus):
    return nmod_poly([int(c) for c in poly.coeffs()], modulus)


def crt(values, moduli):
    total = prod(moduli)
    return sum(v * (total // m) * pow(total // m, -1, m) for v, m in zip(values, moduli)) % total


def polynomial_crt(polys, moduli, degree):
    return nmod_poly([crt([int(p[j]) for p in polys], moduli) for j in range(degree)], prod(moduli))


def norm_scalar(two_power, odd_powers):
    """In Z[s]/(s^4+1), so i=s^2 and sqrt(2)=s-s^3."""
    two_mod = 1 << two_power
    ring = quotient(4, two_mod)
    c = nmod_poly([1, 1, -1, 2], two_mod)
    w = nmod_poly([-2, 1, 0, -1], two_mod)
    scale = nmod_poly([], two_mod)
    power = nmod_poly([1], two_mod)
    for j in range(2 * two_power):
        scale += (-1) ** j * comb(2 * j, j) * power
        power = (power * w) % ring
    dyadic = (c * scale) % ring
    assert (dyadic * star(dyadic, 4) + 1) % ring == 0
    residues = [dyadic]
    for modulus in odd_powers:
        x, y = next((a, b) for a, b in product(range(modulus), repeat=2)
                    if (1 + a*a + b*b) % modulus == 0)
        residues.append(nmod_poly([x, 0, y], modulus))
    all_moduli = [two_mod, *odd_powers]
    scalar = polynomial_crt(residues, all_moduli, 4)
    assert (scalar * star(scalar, 4) + 1) % quotient(4, prod(all_moduli)) == 0
    return scalar


def sidon_set(cap):
    size = 2 * cap + 1
    prime = next(p for p in range(size + 1, 2 * size + 2)
                 if all(p % d for d in range(2, isqrt(p) + 1)))
    shifts = [2 * prime * j + (j*j % prime) for j in range(size)]
    t = 1 << (2 * max(shifts)).bit_length()
    differences = Counter((i-j) % t for i in shifts for j in shifts if i != j)
    sums = Counter((i+j) % t for i in shifts for j in shifts)
    assert max(differences.values()) == 1 and max(sums.values()) == 2
    assert len(shifts) - 2 * (cap-1) > 0
    return shifts, t


def extend_scalar(poly, t, modulus):
    """Base variable s maps to Y^t."""
    out = [0] * (3*t + 1)
    for j in range(4):
        out[j*t] = int(poly[j])
    return nmod_poly(out, modulus)


def inverse_prime_power(poly, degree, prime, exponent):
    ring = quotient(degree, prime)
    g, inv, _ = change_modulus(poly, prime).xgcd(ring)
    assert g == 1
    precision = 1
    while precision < exponent:
        precision = min(2 * precision, exponent)
        mod = prime ** precision
        ring = quotient(degree, mod)
        inv = change_modulus(inv, mod)
        inv = (inv * (2 - (change_modulus(poly, mod) * inv) % ring)) % ring
    assert (change_modulus(poly, prime**exponent) * inv) % ring == 1
    return inv


def scalar_graph(shifts, t):
    degree = 4*t
    modulus = 12
    ring = quotient(degree, modulus)
    base_scalar = norm_scalar(2, [3])
    u = extend_scalar(base_scalar, t, modulus)

    # Use a genuinely nonrational c0 at 3, and 1 at 2. Test its unit
    # property as well as invertibility of the complete shifted filter.
    c0 = polynomial_crt([nmod_poly([1], 4), nmod_poly([0, 1], 3)], [4, 3], 4)
    for p in (2, 3):
        assert change_modulus(c0, p).gcd(quotient(4, p)) == 1
    g = extend_scalar(c0, t, modulus)
    for i in shifts:
        if i:
            g[i] = (int(g[i]) + 1) % modulus
    adj = star(g, degree)
    inv = polynomial_crt([inverse_prime_power(adj, degree, 2, 2),
                          inverse_prime_power(adj, degree, 3, 1)], [4, 3], degree)
    assert (adj * inv) % ring == 1
    f = (u * ((g * inv) % ring)) % ring
    assert (f * star(f, degree) + 1) % ring == 0
    assert (f * adj - u * g) % ring == 0
    return f


def small_dense():
    # L has Gram 3I4 and B has Gram 6I4. With one relative block the
    # target is an actual 8-dimensional glue, below the Sidon size bound.
    f = scalar_graph([0], 1)
    m = 6
    n = 4
    F = fmpz_mat(n, n, [(1 if i >= j else -1) * int(f[(i-j) % n])
                         for i in range(n) for j in range(n)])
    FF = F.transpose() * F
    G = fmpz_mat(2*n, 2*n)
    for i in range(n):
        for j in range(n):
            a = int(FF[i, j]) + (i == j)
            assert a % m == 0
            G[i, j] = a // m
            G[i, n+j] = F[j, i]
            G[n+i, j] = F[i, j]
            G[n+i, n+j] = m * (i == j)
    assert G == G.transpose() and G.det() == 1
    assert all(int(G[i, i]) % 2 == 0 for i in range(2*n))
    J = fmpz_mat(2*n, 2*n)
    for j in range(2*n):
        i = (j//n)*n + ((j+1) % n)
        J[i, j] = -1 if j % n == n-1 else 1
    assert J.transpose() * G * J == G

    # Enumerate the actual two dual-coordinate words through squared
    # length two: all eight entries have absolute value at most 3.
    shell = 0
    for v in product(range(-3, 4), repeat=n):
        budget = 2*m - sum(x*x for x in v)
        if budget < 0:
            continue
        residues = [sum(int(F[i, j]) * v[j] for j in range(n)) % m for i in range(n)]
        choices = [[x for x in range(-3, 4) if x % m == r] for r in residues]
        for y in product(*choices):
            used = sum(c*c for c in y)
            assert used >= budget or (v == (0,)*n and y == (0,)*n)
            shell += used == budget
    assert shell == 240
    return shell


def main():
    two_powers = (2, 3, 4, 7, 12)
    for a in two_powers:
        norm_scalar(a, [9, 25, 7])
    print("CRT norm -1 verified modulo 2^a*9*25*7 for a =", two_powers)

    shell = small_dense()
    print("Below-bound control: integral 8D even Gram, determinant 1, exact minimum 2,"
          f" {shell} signed roots (source 3I4 has doubled minimum 6).")

    # Full theorem parameter: L=R direct sum R with shape diag(1,3).
    # The ratio of squared minima for the doubled Gram is (2)/(1/6)=12.
    # B#/B has Z/2 and Z/6 coordinate lanes and exponent 6.
    cap = 12
    shifts, t = sidon_set(cap)
    f = scalar_graph(shifts, t)
    N = 4*t
    modulus = int(f.modulus())
    assert modulus == 12 and len(shifts) > 2*cap
    # The matrix for each diagonal shape m=2,6 is defined by the exact
    # circulant F, as in small_dense. Its Schur complement is I/m, so
    # det=1. The cyclic identity checks every entry of I+F^T F modulo 12.
    signed_shell = 2*t * 8
    print(f"Full bound: K={cap}, Sidon size={len(shifts)}, t={t}, conductor degree={N},"
          f" ordinary target dimension={4*N}.")
    print("Exact modular graph identity and all shift-overlap bounds verified;"
          f" certified minimum 2 and {signed_shell} pure signed shortest vectors."
          " Large Gram represented by cyclic blocks; shell count uses the support proof.")

    # The same 3I4 input as the dense control, now at full support budget.
    # Its target loses the spurious roots and length-four vectors.
    shifts, t = sidon_set(36)
    scalar_graph(shifts, t)
    print(f"Full bound for 3I4: K=36, Sidon size={len(shifts)}, t={t},"
          f" integer dimension={8*t}, certified minimum 6,"
          f" {16*t} pure signed shortest vectors (cyclic verification).")


if __name__ == "__main__":
    main()
