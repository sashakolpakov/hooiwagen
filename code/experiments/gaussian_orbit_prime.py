"""Invert a supplied local orbit polynomial at a 121-bit Gaussian place."""

from math import gcd

from dyadic_quartic_inverse import phi, sigma
from flint import fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx
from multiplicative_gaussian_replay import (
    energy,
    evaluate,
    gaussian_gcd,
    gaussian_quotient,
    rotate,
)
from reflected_quartic_pair import orbit_polynomial


def fixture_prime(n, threshold):
    # A fixed finite replay of the residue and gcd predicates.
    ell = threshold + (-3 - threshold) % (2 * n)
    tries = 0
    while True:
        tries += 1
        if gcd(ell + 3, 3 ** (n // 2) - 1) == 2 * n and fmpz(ell).is_prime():
            return ell, tries
        ell += 2 * n


def centered_digit(residue, prime):
    c, d = prime
    real, imag, norm = gaussian_quotient((residue, 0), prime)
    u, v = ((2 * value + norm) // (2 * norm) for value in (real, imag))
    return residue - u * c + v * d, -u * d - v * c


def decode(coefficients, n, ell, B, i0, prime, polys):
    """Return all bounded words compatible with the supplied irreducible."""
    b = n // 2
    N = ell**b - 1
    k = ell + 3
    g = gcd(k, N)
    assert 4 * B < ell and g == 2 * n
    A = pow(k // g, -1, N // g)
    roots = polys(list(coefficients)).roots()
    assert len(roots) == len(coefficients) - 1
    w = min((r for r, _ in roots), key=lambda r: tuple(map(int, r.to_list())))
    if w and w ** (N // g) != 1:
        return set(), set()
    reduced = polys.gen() ** g - w**A
    preimages = reduced.roots()
    assert len(preimages) == (g if w else 1)
    by_key, by_polynomial = set(), set()
    for x, _ in preimages:
        assert x**k == w
        for j in range(len(roots)):
            residues = tuple(map(int, x.to_list()))
            digits = [centered_digit(t, prime) for t in residues]
            assert [(a + i0 * d) % ell for a, d in digits] == list(residues)
            word = tuple(a for a, _ in digits) + tuple(d for _, d in digits)
            if energy(word) <= B:
                by_polynomial.add(word)
                if j == 0:
                    by_key.add(word)
            x = x**ell
    print(
        "factored degrees and numbers of distinct roots",
        [(len(coefficients) - 1, len(roots)), (g, len(preimages))],
    )
    return by_key, by_polynomial


def main():
    n, p, omega = 8, 17, 3
    b = n // 2
    ell, tries = fixture_prime(n, 2**120)
    i0 = pow(2, (ell - 1) // 4, ell)
    assert (i0 * i0 + 1) % ell == 0
    prime = gaussian_gcd((ell, 0), (-i0, 1))
    assert energy(prime) == ell and (prime[0] + i0 * prime[1]) % ell == 0
    base = fmpz_mod_poly_ctx(ell)
    modulus = base([-i0] + [0] * (b - 1) + [1])
    assert modulus.is_irreducible()
    polys = fq_default_poly_ctx(fq_default_ctx(modulus=modulus, var="a"))
    print(
        "ell, candidate primes or composites tested, Gaussian factor", ell, tries, prime
    )
    small = (-1, -1, 0, 0, -1, 0, 0, 0)
    s, t = 2**55 + 11, 2**54 - 17
    large = tuple(s * x + t * y for x, y in zip(small, rotate(small, b), strict=True))
    for f in (small, large):
        B = energy(f)
        assert B and evaluate(f, omega, p) == 0
        # Only the fixture supplies this polynomial. The decoder gets the
        # coefficients, cap, place and field; it has no physical source word.
        full = base([(u + i0 * v) % ell for u, v in orbit_polynomial(phi(f), b)])
        _, factors = full.factor()
        assert len(factors) == 1
        factor, multiplicity = factors[0]
        coeffs = tuple(map(int, factor))
        print(
            "supplied local irreducible in ascending powers, multiplicity",
            coeffs,
            multiplicity,
        )
        key, words = decode(coeffs, n, ell, B, i0, prime, polys)
        expected = {
            rotate(sigma(f, pow(-3, j, 2 * n)), k)
            for j in range(b)
            for k in range(2 * n)
        }
        assert words == expected
        assert len(key) == 2 * n and key == {rotate(min(key), k) for k in range(2 * n)}
        native = {x for x in words if evaluate(x, omega, p) == 0}
        assert f in native and all(energy(x) == B for x in words)
        print(
            "energy, largest input coefficient bits, one key, full orbit, native",
            B,
            max(abs(x).bit_length() for x in f),
            len(key),
            len(words),
            len(native),
        )


if __name__ == "__main__":
    main()
