"""Recover an affine short lift using cross-ratios with both native evaluation sites omitted."""

from itertools import combinations, product
from math import isqrt

from flint import fmpq_poly, fmpz
from scaled_conductor_products import (
    ONE,
    ZERO,
    Y,
    compose,
    evaluate,
    interlace,
    inverse,
    local_lattice,
    norm,
    square_root,
)


def cross_ratio(a, b, c, d, p):
    """The projectivity sending a,b,c to infinity, zero, one evaluated at d."""
    num = (d - b) * (c - a) % p
    den = (d - a) * (c - b) % p
    assert den and num and den != num
    return num * pow(den, -1, p) % p


def observations(n, p, omega):
    # These two tables are computed only from the evaluation sites and written integer maps.
    table = {}
    for base, (a, b, c, d) in ((1, (19, 71, 11, 13)), (3, (17, 37, 23, 31))):
        for i in range(1, n // 4):
            t = pow(omega, base * pow(5, i, 2 * n) % (2 * n), p)
            table[t] = (a * t + b) * pow((c * t + d) % p, -1, p) % p
        if base == 3:
            bad = pow(omega, base * pow(5, 4, 2 * n) % (2 * n), p)
            table[bad] = (table[bad] + 7919) % p
    assert omega not in table and (-omega) % p not in table
    assert all((-t) % p not in table for t in table)
    return table


def lift_candidates(table, m, p, bound, stats):
    """Try every set of T starts, keeping a determinant-certified local lift if available."""
    mod = Y**m + 1
    starts = {}
    for t in table:
        sites = [pow(t, 5**j, p) for j in range(4)]
        if all(x in table for x in sites):
            vals = [table[x] for x in sites]
            assert len(set(vals)) == 4
            starts[t * t % p] = cross_ratio(*vals, p)
    t_min = next(k for k in range(1, m + 1) if p**k > bound**m)
    stats["starts"], stats["required"] = len(starts), t_min
    candidates = {}
    for selected in combinations(starts, t_min):
        stats["branches"] += 1
        rows = local_lattice(list(selected), [starts[t] for t in selected], m, p).lll(
            delta=0.99, eta=0.51, gram="exact"
        )
        for row in rows.tolist():
            a, b = (fmpq_poly(list(map(int, h))) for h in (row[:m], row[m:]))
            if not b or not a:
                continue
            volume = (
                a * compose(a, 2 * m - 1, mod) + b * compose(b, 2 * m - 1, mod)
            ) % mod
            if p ** (2 * t_min) > bound**m * norm(volume, mod):
                value = a * inverse(b, mod) % mod
                candidates[tuple(value)] = value
                stats["certificates"] += 1
                break
    return candidates.values()


def matmul(a, b, mod):
    return tuple(
        (a[2 * i] * b[j] + a[2 * i + 1] * b[2 + j]) % mod
        for i in range(2)
        for j in range(2)
    )


def field_quotients(v, m):
    mod = Y**m + 1
    if not v or v == ONE:
        return []
    # G maps infinity,zero,one to zero,one,v.  Multiply in the order G,sigma(G),...
    g = (ZERO, v, ONE - v, v)
    result = (ONE, ZERO, ZERO, ONE)
    for j in range(m // 2):
        result = matmul(
            result, tuple(compose(c, pow(5, j, 2 * m), mod) for c in g), mod
        )
    a, b, c, d = result
    if not c or (a + d) % mod or not b:
        return []
    root = square_root(((d - a) ** 2 + 4 * b * c) % mod, m)
    if not root:
        return []
    fixed_plus = (a - d + root) * inverse(2 * c, mod) % mod
    fixed_minus = (a - d - root) * inverse(2 * c, mod) % mod
    if not fixed_plus or not fixed_minus:
        return []
    # Lambda(z)=(z-fixed_plus)/(z-fixed_minus). The two choices exchange J mates.
    quotient = fixed_minus * inverse(fixed_plus, mod) % mod
    return [Y**2 * quotient % mod, Y**2 * inverse(quotient, mod) % mod]


def integers_in_gaussian_disk(cap):
    return [
        (x, y, x * x + y * y)
        for x, y in product(range(-isqrt(cap), isqrt(cap) + 1), repeat=2)
        if 0 < x * x + y * y <= cap
    ]


def small_shapes(m, cap):
    # Here each nonzero Gaussian numerator and denominator costs at least one.
    assert 1 <= cap <= 2
    yield ONE
    if cap >= 2:
        for i, j in combinations(range(m), 2):
            for a, b in product((-1, 1), repeat=2):
                yield a * Y**i + b * Y**j
    for i in range(m):
        for k in (-1, 1):
            if i or k != 1:
                yield k * Y**i


def main():
    from collections import Counter

    n = 32
    m, omega = n // 2, 30
    p = omega**n + 1
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    cap, target = 5, (2 - omega) % p
    mod = Y**m + 1
    table = observations(n, p, omega)
    stats = Counter()
    witnesses = set()
    for value in lift_candidates(table, m, p, 2 * cap**4, stats):
        stats["field values"] += 1
        for v in field_quotients(value, m):
            stats["transport quotients"] += 1
            exponent = next(
                (i for i in range(2 * m) if Y ** ((-4 * i) % (2 * m)) % mod == v), None
            )
            if exponent is None:
                # A true branch need not have a monomial gauge on arbitrary inputs.
                stats["nonmonomial quotients"] += 1
                continue
            for x, y, aa in integers_in_gaussian_disk(cap - 1):
                for u, w, bb in integers_in_gaussian_disk(cap - aa):
                    # Field line b/a=Y^exponent (u+iw)/(x+iy).
                    # Coprime Gaussian pairs include every affordable scale.
                    denom = x + y * Y ** (m // 2)
                    num = (u + w * Y ** (m // 2)) * Y**exponent % mod
                    stats["gaussian trials"] += 1
                    for t in small_shapes(m, cap // (aa + bb)):
                        stats["physical trials"] += 1
                        z = interlace(denom * t % mod, num * t % mod)
                        if evaluate(z, omega, p) == target:
                            assert sum(q * q for q in z) <= cap
                            witnesses.add(tuple(map(int, z)))
    assert stats["branches"] == stats["certificates"] == 28
    assert stats["field values"] == 23 and stats["transport quotients"] == 2
    assert stats["nonmonomial quotients"] == 0
    assert witnesses == {(2, -1)}
    # Native kernel is (30-X)R, index p. Every nonzero kernel difference has
    # length at least 29, so no second lift through squared length five exists.
    assert (omega - 1) ** 2 > 4 * cap
    full = fmpq_poly(list(next(iter(witnesses)))) + omega - 2
    assert evaluate(full, omega, p) == 0 and sum(c * c for c in full) == omega**2 + 1
    assert 2 * (omega - 1) ** 2 > omega**2 + 1
    print(
        f"n={n}, omitted both native evaluation sites and every opposite pair; {len(table)} written observations"
    )
    print(dict(stats))
    print(
        f"affine residue {target - p}, sole lift {witnesses}, assembled minimum {full}"
    )


if __name__ == "__main__":
    main()
