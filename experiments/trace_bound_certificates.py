"""Check the Laguerre determinant inequalities and the independent degree-64 shell."""

from decimal import Decimal, ROUND_CEILING, localcontext
from math import isqrt


def determinant_log_upper(k, a, ratio_numerator, ratio_denominator=1, root=1):
    """Upper bound on log (1) for c=(numerator/denominator)^(1/root)."""
    with localcontext() as ctx:
        ctx.prec = 40
        ctx.rounding = ROUND_CEILING
        s = k + a
        # Decimal.ln is correctly rounded to nearest. Expand by one ulp.
        log_upper = lambda i: Decimal(i).ln().next_plus()
        log_lower = lambda i: Decimal(i).ln().next_minus()
        log_c = (log_upper(ratio_numerator) - log_lower(ratio_denominator)) / root
        total = Decimal(0)
        for i in range(1, s + 1):
            count = max(k + 1 - i, 0) + min(k + 1, s + 1 - i)
            total += count * log_upper(i)
        return log_upper(k + 1) + s * (1 + log_c - log_lower(s)) + total / (k + 1)


def prime_factors(n):
    factors = []
    divisor = 2
    while divisor * divisor <= n:
        if n % divisor == 0:
            factors.append(divisor)
            while n % divisor == 0:
                n //= divisor
        divisor += 1
    if n > 1:
        factors.append(n)
    return factors


def check_split_ideal(n, p, generator):
    assert all(p % i for i in range(2, isqrt(p) + 1))
    assert all(pow(generator, (p - 1) // q, p) != 1 for q in prime_factors(p - 1))
    orbit_count = (p - 1) // (2 * n)
    r = pow(generator, orbit_count, p)
    assert pow(r, n, p) == p - 1
    inverse_root = pow(r, -1, p)
    weights = [pow(inverse_root, j, p) for j in range(n)]
    best = None
    first = 1
    for _ in range(orbit_count):
        # Each nonzero class of P^{-1}/O has numerator
        # first * (1,r^{-1},...,r^{1-n}) modulo p in the power basis.
        squared = 0
        for weight in weights:
            residue = first * weight % p
            centered = min(residue, p - residue)
            squared += centered * centered
        if best is None or squared < best:
            best = squared
        first = first * generator % p
    assert best > p * p
    print(f"degree={n} nonzero_coset_orbits={orbit_count} "
          f"least_outside_squared={best}/{p*p} minimum_squared_scaled={p} "
          f"minimum_count={2*n}")


if __name__ == "__main__":
    p = 43_050_881
    for k, a, numerator, denominator, root in (
        (96, 32, 3, 2, 1),
        (768, 256, 17, 10, 1),
        (24576, 8192, p, 1, 32),
    ):
        bound = determinant_log_upper(k, a, numerator, denominator, root)
        assert bound < 0
        with localcontext() as ctx:
            ctx.rounding = ROUND_CEILING
            rounded = bound.quantize(Decimal("0.001"))
        print(f"k={k} a={a} determinant_log_at_most={rounded}")
    check_split_ideal(64, p, 3)
