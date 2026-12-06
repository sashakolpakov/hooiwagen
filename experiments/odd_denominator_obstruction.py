"""Certify odd-index examples where inverse prime ideals acquire extra minima."""

from fractions import Fraction

from sympy import Poly, expand, invert, isprime, resultant, symbols


def inverse_prime_shell(degree, prime, root):
    """Center every coset modulo Z^degree, grouping signed rotations."""
    assert isprime(prime) and pow(root, degree, prime) == prime - 1
    ratio = pow(root, -1, prime)
    seen = {0}
    best = None
    best_count = 0
    for rep in range(1, prime):
        if rep in seen:
            continue
        # The vector rep*(1,ratio,...,ratio^(n-1))/p is sent, modulo
        # the integer lattice, to root times itself by negacyclic shift.
        residue = rep
        norm_numerator = 0
        for _ in range(degree):
            assert residue not in seen and prime - residue not in seen
            seen.update((residue, prime - residue))
            norm_numerator += min(residue, prime - residue)**2
            residue = residue * ratio % prime
        if best is None or norm_numerator < best:
            best = norm_numerator
            best_count = 0
        if norm_numerator == best:
            best_count += 2 * degree
    assert len(seen) == prime
    # The denominator prime (p, zeta-root) has norm p. Hence these p
    # distinct cosets exhaust the inverse ideal modulo the power basis.
    nonintegral_minimum = Fraction(best, prime**2)
    minimum = min(nonintegral_minimum, 1)
    count = best_count if nonintegral_minimum == minimum else 0
    if minimum == 1:
        count += 2 * degree
    return minimum, count, nonintegral_minimum


def certify(degree, polynomial, expected_prime, expected_energy, expected_count):
    x = polynomial.gens[0]
    modulus = Poly(x**degree + 1, x)
    prime = abs(int(resultant(polynomial, modulus, x)))
    assert prime == expected_prime and isprime(prime)
    root = next(r for r in range(1, prime)
                if pow(r, degree, prime) == prime - 1 and polynomial.eval(r) % prime == 0)
    minimum, count, nonintegral = inverse_prime_shell(degree, prime, root)
    assert (minimum, count) == (expected_energy, expected_count)
    inverse = invert(polynomial, modulus)
    if expected_energy == 1:
        reverse = Poly(expand(x**polynomial.degree() * polynomial.as_expr().subs(x, 1/x)), x)
        # The two principal ideals are coprime at every conductor.
        assert -Poly(x, x) * polynomial + Poly(1 - x, x) * reverse == Poly(1, x)
        witness = (reverse * inverse).rem(modulus)
    else:
        witness = inverse
    assert sum(c**2 for c in witness.all_coeffs()) == minimum
    print(f"n={degree} denominator_norm={prime} root={root} "
          f"least_nonintegral_squared_norm={nonintegral} "
          f"squared_minimum={minimum} signed_minimizers={count}")


if __name__ == "__main__":
    x = symbols("x")
    plastic = Poly(x**3 - x - 1, x)
    certify(16, plastic, 97, 1, 64)
    certify(32, plastic, 7937, 1, 128)
    certify(16, Poly(x**4 - x**3 + 1, x), 193, Fraction(173, 193), 32)
