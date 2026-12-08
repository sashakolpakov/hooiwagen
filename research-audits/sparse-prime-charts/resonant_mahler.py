"""Certify the primitive trinomial signature table (SymPy and Python-FLINT)."""

from math import gcd
from itertools import combinations, product

from flint import arb, ctx, fmpz_poly
from sympy import Poly, cyclotomic_poly, resultant, symbols


TEMPLATE_HIGH = {(0, 1, 4), (1, 1, 2), (1, 1, 4), (1, 2, 1)}
CUTOFF = 2048


def signatures():
    for a in range(5):
        for b in range(max(1, a), 9 - a):
            if gcd(a, b) != 1:
                continue
            for q in (1, 2, 4, 8, 16):
                if (a + b) * max(1, q // 2) > 8:
                    continue
                if a == 0 and q <= 2:  # Two physical coefficient sites coincide.
                    continue
                yield a, b, q


def bezout(a, b):
    r = 0 if b == 1 else pow(a, -1, b)
    return r, (1 - a * r) // b


def integer_norm_polynomial(a, b, q):
    x, y = symbols("x y")
    r, t = bezout(a, b)
    shape = y ** (r % q) + x**b + y ** (t % q) * x ** (a + b)
    poly = Poly(resultant(cyclotomic_poly(q, y), shape, y), x)
    return fmpz_poly([int(poly.nth(i)) for i in range(poly.degree() + 1)])


def squared_limit(a, b, q):
    poly = integer_norm_polynomial(a, b, q)
    roots = [(abs(z), power) for z, power in poly.complex_roots()]
    measure = arb(abs(int(poly[poly.degree()])))
    for modulus, power in roots:
        measure *= modulus.max(arb(1)) ** power
    degree = max(1, q // 2)
    return (measure**2).root(degree), [z for z, _ in roots]


def actual_norm(n, a, b, q, k):
    r, t = bezout(a, b)
    shift = 2 * n // q
    exponents = [((k * r) % q) * shift, b, ((k * t) % q) * shift + a + b]
    coeff = [0] * n
    for exponent in exponents:
        quot, i = divmod(exponent, n)
        coeff[i] += (-1) ** quot
    if sum(abs(c) == 1 for c in coeff) != 3:
        return None
    poly = fmpz_poly(coeff)
    return abs(int(poly.resultant(fmpz_poly([1] + [0] * (n - 1) + [1]))))


def check_physical_supports():
    relations = [(u, v) for u in range(-8, 9) for v in range(-8, 9)
                 if 0 < max(abs(u), abs(v), abs(u + v)) <= 8]
    for n in (4, 8, 16, 32, 64):
        modulus = fmpz_poly([1] + [0] * (n - 1) + [1])
        counts = [0, 0, 0]  # <1.995, [1.995,2], >2
        counts_by_signature = {key: 0 for key in TEMPLATE_HIGH}
        for a, b in combinations(range(1, n), 2):
            if gcd(n, gcd(a, b)) > 1:
                continue
            failed = [(u, v) for u, v in relations if (u * a + v * b) % n == 0]
            for s, t in product((1, -1), repeat=2):
                signed_a, signed_b = a + n * (s == -1), b + n * (t == -1)
                poly = fmpz_poly([1])
                poly[a], poly[b] = s, t
                norm = abs(int(poly.resultant(modulus)))
                group = (0 if norm**2 * 200**n < 399**n
                         else 2 if norm**2 > 2**n else 1)
                counts[group] += 1
                if not failed:
                    assert group == 0
                if n >= 64:
                    signatures_seen = set()
                    for u, v in failed:
                        div = gcd(u, v)
                        u, v = u // div, v // div
                        row = sorted((u, v, -u - v))
                        if row[1] < 0:
                            row = sorted(-z for z in row)
                        q = 2 * n // gcd(2 * n, u * signed_a + v * signed_b)
                        key = (row[1], row[2], q)
                        assert group == (2 if key in TEMPLATE_HIGH else 0)
                        signatures_seen.add(key)
                    if group == 2:
                        assert len(signatures_seen) == 1
                        counts_by_signature[signatures_seen.pop()] += 1
        if n == 64:
            assert counts_by_signature == {
                (0, 1, 4): 3*n, (1, 1, 2): 3*n//2, (1, 1, 4): 3*n, (1, 2, 1): 3*n}
        print(f"all signed primitive supports n={n}: {counts}")


def main():
    ctx.prec = 160
    assert len(list(signatures())) == 29
    near = arb(399) / 200
    small_exceptions = []
    for a, b, q in signatures():
        limit, moduli = squared_limit(a, b, q)
        high = (a, b, q) in TEMPLATE_HIGH
        d = max(1, q // 2)
        overhead = arb(2) ** (2 * (a + b) * d)
        if (a, b, q) == (0, 1, 4):
            assert integer_norm_polynomial(a, b, q) == fmpz_poly([1, 2, 2])
        elif high:
            assert limit > arb(52) / 25
            assert all(z < arb(9) / 10 or z > arb(10) / 9 for z in moduli)
            assert (arb(9) / 10) ** (CUTOFF // d) < arb(1) / 2
            assert limit**CUTOFF > arb(2) ** CUTOFF * overhead
        else:
            assert limit < arb(1988) / 1000
            assert limit**CUTOFF * overhead < near**CUTOFF
        print(f"({a},{b},{q})  {float(limit):.10f}  "
              f"{'boundary' if (a,b,q)==(0,1,4) else 'high' if high else 'low'}")
        n = 16
        while n < CUTOFF:
            for k in range(1, q + 1):
                if gcd(k, q) != 1:
                    continue
                norm = actual_norm(n, a, b, q, k)
                if norm is None:
                    continue
                above = norm * norm > 2**n
                below = norm * norm * 200**n < 399**n
                if (high and not above) or (not high and not below):
                    small_exceptions.append((n, a, b, q, k, norm, above, below))
            n *= 2
    print(f"classified {len(list(signatures()))} signatures; "
          f"analytic cutoff n={CUTOFF}; exceptional finite parameter tuples:")
    for row in small_exceptions:
        print(row)
    print(f"{len(small_exceptions)} finite parameter tuples")
    check_physical_supports()


if __name__ == "__main__":
    main()
