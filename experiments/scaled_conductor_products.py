"""A distorted local table, pair cancellation, Hilbert 90 and ideal-median normalization.

Uses python-flint. The synthetic table derives from the explicit input generator
2-X, so this verifies the noisy-table decoder rather than general source acquisition.
"""

from collections import defaultdict
from itertools import combinations, product
from math import isqrt

from flint import fmpq, fmpq_mat, fmpq_poly, fmpz_mat

Y = fmpq_poly([0, 1])
ONE = fmpq_poly([1])
ZERO = fmpq_poly()


def inverse(x, modulus):
    gcd, coefficient, _ = x.xgcd(modulus)
    assert gcd == 1
    return coefficient % modulus


def compose(x, exponent, modulus):
    out, mon = ZERO, ONE
    step = Y**exponent % modulus
    for coefficient in x:
        out += coefficient * mon
        mon = mon * step % modulus
    return out % modulus


def evaluate(x, root, p):
    return (
        sum(
            int(c.numerator) * pow(int(c.denominator), -1, p) * pow(root, i, p)
            for i, c in enumerate(x)
        )
        % p
    )


def norm(x, modulus):
    return abs(x.resultant(modulus))


def decompose(x):
    return [fmpq_poly([x[i] for i in range(par, len(x), 2)]) for par in (0, 1)]


def interlace(x, y):
    return fmpq_poly(
        [(x if j % 2 == 0 else y)[j // 2] for j in range(2 * max(len(x), len(y)))]
    )


def square_root(x, k):
    mod = Y**k + 1
    x %= mod
    if not x:
        return ZERO
    if k == 1:
        c = x[0]
        if c < 0:
            return None
        a, b = isqrt(int(c.numerator)), isqrt(int(c.denominator))
        return (
            fmpq_poly([fmpq(a, b)])
            if a * a == c.numerator and b * b == c.denominator
            else None
        )
    a, b = decompose(x)
    small = Y ** (k // 2) + 1
    if not b:
        v = square_root(a, k // 2)
        if v is not None:
            return interlace(v, ZERO)
        v = square_root(a * inverse(Y, small), k // 2)
        return interlace(ZERO, v) if v is not None else None
    root = square_root(a * a - Y * b * b, k // 2)
    if root is None:
        return None
    for sign in (1, -1):
        v = square_root((a + sign * root) / 2, k // 2)
        if v:
            w = interlace(v, b * inverse(2 * v, small) % small)
            assert w * w % mod == x
            return w
    return None


def local_lattice(roots, ratios, m, p):
    rows = [
        [pow(t, k, p) for k in range(m)] + [-s * pow(t, k, p) % p for k in range(m)]
        for t, s in zip(roots, ratios)
    ]
    n = 2 * m
    pivots = []
    for j in range(n):
        k = len(pivots)
        pivot = next((h for h in range(k, len(rows)) if rows[h][j] % p), None)
        if pivot is None:
            continue
        rows[k], rows[pivot] = rows[pivot], rows[k]
        factor = pow(rows[k][j], -1, p)
        rows[k] = [v * factor % p for v in rows[k]]
        for h, row in enumerate(rows):
            if h != k:
                rows[h] = [(v - row[j] * u) % p for v, u in zip(row, rows[k])]
        pivots.append(j)
    assert len(pivots) == len(roots)
    basis = []
    for j in range(n):
        row = [0] * n
        row[j] = p if j in pivots else 1
        if j not in pivots:
            for h, pivot in enumerate(pivots):
                row[pivot] = -rows[h][j] % p
        basis.append(row)
    return fmpz_mat(basis)


def hilbert90(v, exponent, m):
    mod = Y**m + 1
    c, twist = ONE, 1
    products = []
    for _ in range(m // 2):
        products.append((c, twist))
        c = c * compose(v, twist, mod) % mod
        twist = twist * exponent % (2 * m)
    if c != ONE:
        return None
    for j in range(m // 2):
        z = sum((c * compose(Y**j, tw, mod) for c, tw in products), ZERO) % mod
        if z:
            assert z == v * compose(z, exponent, mod) % mod
            return z


def row_lattice(rows):
    rows = fmpq_mat(rows)
    numerator, denominator = rows.numer_denom()
    nonzero = [r for r in numerator.hnf().tolist() if any(r)]
    return fmpq_mat(nonzero) / denominator


def dual(basis):
    return basis.inv().transpose()


def median_ideal_generator(z, m):
    mod = Y**m + 1
    ideals = []
    for k in range(m // 2):
        alpha = compose(inverse(z, mod), pow(5, k, 2 * m), mod)
        columns = [alpha * Y**j % mod for j in range(m)]
        ideals.append(row_lattice([[col[i] for i in range(m)] for col in columns]))
    for end in range(len(ideals) - 1, 0, -1):
        for j in range(end):
            a, b = ideals[j : j + 2]
            ideals[j] = row_lattice(a.tolist() + b.tolist())
            ideals[j + 1] = dual(row_lattice(dual(a).tolist() + dual(b).tolist()))
    med = ideals[len(ideals) // 2]
    embed = fmpq_mat([[int(j == s) for j in range(m)] for s in (0, m // 2)])
    contracted = dual(row_lattice((embed * med.inv()).transpose().tolist()))
    numerator, denominator = contracted.numer_denom()
    v = numerator.lll().tolist()[0]
    assert (v[0] ** 2 + v[1] ** 2) == abs(numerator.det())
    return (int(v[0]) * ONE + int(v[1]) * Y ** (m // 2)) / int(denominator)


def native_scales(z0, p, omega, m, B):
    """All Gaussian corrections with height at most B times a proved height bound."""
    i = Y ** (m // 2)
    root = omega**2 % p
    ii = pow(root, m // 2, p)
    native = -(1 + ii) * omega % p
    u = evaluate(z0, root, p)
    assert u
    target = native * pow(u, -1, p) % p
    denom = int(z0.denom())
    bound = B * max(denom, sum(abs(int(c * denom)) for c in z0))
    nums = defaultdict(list)
    for a in range(-bound, bound + 1):
        for b in range(-isqrt(bound * bound - a * a), isqrt(bound * bound - a * a) + 1):
            if a or b:
                nums[(a + ii * b) % p].append((a, b))
    found = set()
    for r, ds in nums.items():
        if not r:
            continue
        for a, b in nums.get((target * r) % p, ()):
            for c, d in ds:
                value = (a + b * i) * (c - d * i) / (c * c + d * d) % (Y**m + 1)
                found.add(tuple(value))
    return [fmpq_poly(list(row)) for row in found], bound


def physical_ratios(z, m):
    """Return the physical a/b, including None for infinity."""
    e = m // 2
    mod = Y**e + 1
    ii = Y ** (e // 2)
    u, v = decompose(z)
    kappa = (-ii * u * v - 1) % mod
    linear = (u * u + Y * v * v) % mod
    if not kappa:
        assert linear
        controls = [(ONE, ZERO), (ZERO, ONE)]
    else:
        delta = square_root(linear * linear + 4 * Y * kappa * kappa, e)
        if delta is None:
            return []
        controls = [
            ((-linear + sign * delta) * inverse(2 * kappa, mod) % mod, ONE)
            for sign in (-1, 1)
        ]
    ratios = []
    for c, d in controls:
        H = (-ii * v * c + u * d) % mod
        numerator = interlace(c, d)
        ratios.append(
            numerator * inverse(interlace(H, ZERO), Y**m + 1) % (Y**m + 1)
            if H
            else None
        )
    return ratios


def words(m, B):
    if not m:
        yield []
        return
    for x in range(-isqrt(B), isqrt(B) + 1):
        for rest in words(m - 1, B - x * x):
            yield [x] + rest


def price(ratio, m, B, p, omega):
    best = None
    for w in words(m, B):
        if not any(w):
            continue
        b = fmpq_poly(w)
        if ratio is None:
            a, b = b, ZERO
        else:
            a = ratio * b % (Y**m + 1)
        f = interlace(a, b)
        if f.denom() != 1 or evaluate(f, omega, p):
            continue
        cost = sum(int(x) ** 2 for x in f)
        if cost <= B and (best is None or cost < best[0]):
            best = (cost, tuple(map(int, f)))
    return best


def run():
    n, m, p, omega, B = 16, 8, 65537, 2, 5
    mod = Y**m + 1
    ii = Y ** (m // 2)
    z_true = -(4 + ii * Y) / 2
    # Two arbitrary prime-specific gauges. One table entry is overwritten.
    roots = [pow(omega * omega, j, p) for j in range(1, 2 * m, 2)]
    row = {
        r: evaluate(z_true, r, p) * (719 if j % 4 == 1 else 13027) % p
        for r, j in zip(roots, range(1, 2 * m, 2))
    }
    missing = next(r for r in roots if not row[r])
    del row[missing]
    row[pow(missing, 5, p)] = 27911
    T = next(t for t in range(1, m + 1) if p**t > B ** (4 * m))
    branches = certified = 0
    quotients = set()
    for lag in (1, 3):
        exponent = pow(5, lag, 2 * m)
        eligible = [r for r in row if pow(r, exponent, p) in row]
        for starts in combinations(eligible, T):
            branches += 1
            ratios = [row[r] * pow(row[pow(r, exponent, p)], -1, p) % p for r in starts]
            reduced = local_lattice(starts, ratios, m, p).lll(
                delta=0.99, eta=0.51, gram="exact"
            )
            for r in reduced.tolist():
                a, b = [fmpq_poly(list(map(int, s))) for s in (r[:m], r[m:])]
                if not a or not b:
                    continue
                energy = (
                    a * compose(a, 2 * m - 1, mod) + b * compose(b, 2 * m - 1, mod)
                ) % mod
                if p ** (2 * T) > B ** (4 * m) * norm(energy, mod):
                    certified += 1
                    quotients.add((exponent, tuple(a * inverse(b, mod) % mod)))
                    break
    normalized, lines, prices = set(), set(), []
    gauges = []
    for exponent, v in quotients:
        z0 = hilbert90(fmpq_poly(list(v)), exponent, m)
        if z0 is None:
            continue
        # A difficult permissible Hilbert-90 representative, chosen
        # independently of the true small Gaussian correction.
        gauge = (2 + ii) ** 58 * inverse((3 + 2 * ii) ** 25 % mod, mod) % mod
        z0 = z0 * gauge % mod
        before = max(
            max(abs(int(c.numerator)).bit_length(), int(c.denominator).bit_length())
            for c in z0
        )
        reduced = z0 * median_ideal_generator(z0, m) % mod
        if tuple(reduced) in normalized:
            continue
        normalized.add(tuple(reduced))
        scales, bound = native_scales(reduced, p, omega, m, B)
        gauges.append((before, bound, len(scales)))
        for alpha in scales:
            for ratio in physical_ratios(alpha * reduced % mod, m):
                key = tuple(ratio) if ratio is not None else None
                if key not in lines:
                    lines.add(key)
                    best = price(ratio, m, B, p, omega)
                    if best:
                        prices.append(best)
    assert prices and min(y[0] for y in prices) == B
    # Independently price the explicit input ideal P=(2-X)R below this cost.
    # Native signed supports through four split into two signed pieces of size <=2.
    hs = [pow(omega, j, p) for j in range(n)]
    bucket = defaultdict(list)
    for s in range(3):
        for js in combinations(range(n), s):
            mask = sum(1 << j for j in js)
            for signs in product((-1, 1), repeat=s):
                r = sum(a * hs[j] for a, j in zip(signs, js)) % p
                assert all(not (mask | other) or (mask & other) for other in bucket[r])
                bucket[r].append(mask)
    assert all(2 * h % p for h in hs)
    print(
        "starts, trials, LLL-certified, distinct quotients",
        T,
        branches,
        certified,
        len(quotients),
    )
    print(
        "Hilbert gauge input bits, normalized Gaussian bound, pinned scales",
        sorted(gauges),
    )
    print("physical lines, attaining prices", len(lines), sorted(prices))
    print("original minimum", B)


if __name__ == "__main__":
    run()
