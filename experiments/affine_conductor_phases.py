"""Affine calibration and reciprocal conductor-phase replay for the input ideal (30-X)."""

from math import gcd

from flint import fmpq_poly, fmpz
from scaled_conductor_products import (
    ZERO,
    Y,
    compose,
    decompose,
    evaluate,
    hilbert90,
    interlace,
    inverse,
    local_lattice,
    norm,
    square_root,
)


def integrate(y0, m, ex, order):
    mod = Y**m + 1
    orbit = [compose(y0, pow(ex, j, 2 * m), mod) for j in range(order)]
    if sum(orbit, ZERO):
        return None
    z = -sum((j * x for j, x in enumerate(orbit)), ZERO) / len(orbit)
    assert z - compose(z, ex, mod) == y0
    return z


def run(concentrated=False):
    n, w = 32, 30
    p, B = w**n + 1, w**2 + 1
    assert fmpz(p).is_prime()
    mod = Y**n + 1
    sites = [pow(w, j, p) for j in range(1, 2 * n, 2)]
    j, k = (4, 2) if concentrated else (1, 1)
    ej, ek = pow(5, j, 2 * n), pow(5, k, 2 * n)
    dj, dk = 2 * gcd(n // 2, j), 2 * gcd(n // 2, k)
    table = {}
    for index, t in zip(range(1, 2 * n, 2), sites):
        if (w + t) % p == 0:  # a true projective pole
            continue
        r = (w - t) * pow(w + t, -1, p) % p
        scale, offset = (5581, 839527) if index % 4 == 1 else (9173, 6041)
        table[t] = (scale * r + offset) % p
    if concentrated:
        keep = {pow(w, t * pow(25, i, 2 * n), p) for t in (1, 3) for i in range(n // 4)}
        table = {root: key for root, key in table.items() if root in keep}
        table[pow(-w, ek, p)] = 75914933
    else:
        del table[sites[1]]
        table[sites[3]] = 75914933
    signal_bound = 2 * B ** (3 if j == k else 4)
    t_min = next(t for t in range(1, n + 1) if p**t > signal_bound**n)
    quotients = set()
    branches = certified = 0

    def corners(t):
        return t, pow(t, ej, p), pow(t, ek, p), pow(t, ej * ek, p)

    for bad in table:
        starts = [t for t in table if all(s in table and s != bad for s in corners(t))]
        if len(starts) < t_min:
            continue
        ratios = []
        for t in starts:
            a, b, c, d = (table[s] for s in corners(t))
            assert (c - d) % p
            ratios.append((a - b) * pow(c - d, -1, p) % p)
        branches += 1
        reduced = local_lattice(starts, ratios, n, p).lll(
            delta=0.99, eta=0.51, gram="exact"
        )
        for row in reduced.tolist():
            a, b = [fmpq_poly(list(map(int, s))) for s in (row[:n], row[n:])]
            if not a or not b:
                continue
            energy = (
                a * compose(a, 2 * n - 1, mod) + b * compose(b, 2 * n - 1, mod)
            ) % mod
            if p ** (2 * len(starts)) > signal_bound**n * norm(energy, mod):
                quotients.add(tuple(a * inverse(b, mod) % mod))
                certified += 1
                break
    words, bits = set(), []
    for v in quotients:
        y0 = hilbert90(fmpq_poly(list(v)), ek, n)
        if y0 is None:
            continue
        uj, uk = Y ** (n // dj), Y ** (n // dk)
        huge = (2 + uk) ** 45 * inverse((3 + 2 * uk) ** 24 % mod, mod) % mod
        r0 = integrate(y0 * huge % mod, n, ej, n // dj)
        if r0 is None:
            continue
        r0 += ((29 + uj) ** 45 / 2**157) % mod
        other = compose(r0, n + 1, mod)
        A, H = r0 * other % mod, r0 + other
        dh = H - compose(H, ej, mod)
        if not dh:
            continue
        x = -(A - compose(A, ej, mod)) * inverse(dh, mod) % mod
        c = (A + x * H + x * x) % mod
        if compose(x, ej, mod) != x or compose(c, ej, mod) != c or not c:
            continue
        root = square_root(c, n)
        if root is None:
            continue
        bits.append(
            max(
                max(abs(int(u.numerator)).bit_length(), int(u.denominator).bit_length())
                for u in r0
            )
        )
        for sign in (1, -1):
            alpha = sign * inverse(root, mod)
            if compose(alpha, ek, mod) != alpha:
                continue
            phase = alpha * (r0 + x) % mod
            assert phase * compose(phase, n + 1, mod) % mod == 1
            representative = 1 + phase
            aa, bb = decompose(representative)
            if not bb:
                continue
            ratio = aa * inverse(bb, Y ** (n // 2) + 1) % (Y ** (n // 2) + 1)
            generator = interlace(ratio, fmpq_poly([1]))
            generator *= generator.denom()
            value = tuple(map(int, generator))
            if sum(x * x for x in value) == B and evaluate(generator, w, p) == 0:
                words.add(value)
    assert words
    # det(w-X)=w^n+1=p, and every native (w-X)u with q(u)>=2
    # costs at least 2(w-1)^2>B. This certifies the original first shell.
    assert 2 * (w - 1) ** 2 > B
    print("input degree, prime, cap, lags, fixed degrees", n, p, B, (j, k), (dj, dk))
    print(
        "crossings needed, erasure branches, certified, quotients",
        t_min,
        branches,
        certified,
        len(quotients),
    )
    print("maximum coefficient bit heights of chosen affine gauges", bits)
    print("verified minimum representatives", sorted(words))


if __name__ == "__main__":
    run()
    run(concentrated=True)
