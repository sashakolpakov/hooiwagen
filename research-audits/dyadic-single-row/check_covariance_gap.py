"""Exact tensor certificate on the previously enumerated degree-32 ideal."""

from fractions import Fraction


def mul(f, g):
    n = len(f)
    out = [0] * n
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            k = i + j
            out[k % n] += a * b * (1 if k < n else -1)
    return out


def star(f):
    return [f[0]] + [-v for v in f[:0:-1]]


def price(f):
    return sum(a * a for a in f)


def nearest_parity(x, parity):
    # Round (x-parity)/2 to the nearest integer, rounding ties upwards.
    return 2 * ((x - parity + 1) // 2) + parity


def main():
    n, p, r = 32, 193, 94
    mod = p * p
    root, = [r + p * j for j in range(p) if pow(r + p * j, n, mod) == mod - 1]
    roots = [pow(root, j, mod) for j in range(1, 2 * n, 2)]
    assert len({z % p for z in roots}) == n
    inv_r = pow(root, -1, mod)
    inv_n = pow(n, -1, mod)
    c = []
    for j in range(n):
        pos = inv_n * pow(root, -j, mod) % mod
        neg = inv_n * pow(inv_r, -j, mod) % mod
        c.append((pos + p * (int(j == 0) - pos - neg)) % mod)
    for z in roots:
        residue = sum(v * pow(z, j, mod) for j, v in enumerate(c)) % mod
        assert residue == (1 if z == root else 0 if z == inv_r else p)

    u = [Fraction(v, mod) for v in c]
    assert all(v % mod == 0 for v in mul(c, star(c)))
    # The supplied previous enumeration gives mu(P/bar P)=3.
    bound = 3 * mod
    a, q = 2**26, 2**96
    scale = 1 + a * a
    delta = 2 * a * n + n * n
    threshold = Fraction(scale * (2 * bound + 1), 2)
    assert a >= 16 * n * (bound + 2)
    assert q * q > p * p * (1 + a + n) ** 2 * threshold
    assert q > threshold and 4 * delta * (bound + 2) < scale
    h = [nearest_parity(q * v, int(i == 0)) + (a if i == 0 else 0)
         for i, v in enumerate(u)]
    rho = [v - q * b for v, b in zip(h, u)]
    fake = mod * (1 + price(rho))
    assert fake.denominator == 1
    assert max(abs(v - (a if i == 0 else 0)) for i, v in enumerate(rho)) <= 1
    assert all(Fraction(mod * z).denominator == 1 for z in mul(rho, star(rho)))

    # A known integral ternary belongs to P, hence to P/bar P.
    f = [int(i == 0) - int(i == 2) + int(i == 8) for i in range(n)]
    assert sum(v * pow(r, i, p) for i, v in enumerate(f)) % p == 0
    x = [p * v for v in f]
    y = mul(rho, x)
    assert all(z.denominator == 1 for z in y)
    assert all((v - w) % q == 0 for v, w in zip(y, mul(h, x)))
    upper = price(x) + price(y)
    lower = (scale - delta) * bound
    assert fake < lower <= upper < threshold
    print(f"n={n} p={p} root mod p^2={root} reciprocal={inv_r}")
    print(f"a={a} Q={q} distinct CRT sites={len(roots)}")
    print(f"rank-one locally realized tensor trace={fake}")
    print(f"certified graph minimum interval=[{lower}, {upper}]")
    print(f"tensor trace below 2Q; check row denominator={mod}; "
          f"all {n} free-tensor Hermitian-square divisibility tests pass")


if __name__ == "__main__":
    main()
