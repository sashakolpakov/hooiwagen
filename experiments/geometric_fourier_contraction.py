"""Verify Euclidean exponential floor sums and fixed-t bilinear contraction."""

from functools import cache
from math import comb, factorial
from random import Random
from time import perf_counter

from flint import acb, acb_series, arb, ctx, fmpq


def shift_div(num, den, order=0):
    if not order:
        return num / den
    stop = min(num.prec, den.prec)
    N = acb_series([num[i] for i in range(order, stop)], prec=stop - order)
    D = acb_series([den[i] for i in range(order, stop)], prec=stop - order)
    return N / D


def add(u, v):
    return u[0] + v[0], u[1] + v[1]


def mul(m, u):
    return m * u[0], m * u[1]


def phase(r, p):
    v = r % p
    return acb(0, 2 * arb.pi() * v / p).exp() if v else acb(1)


def moment_series(a, b, p, n, xi, lo, hi, c, R, kappa):
    if n == p and a % p:
        q = xi * pow(a, -1, p) % p
        ex = acb_series([0, 1 / R])
        N = hi - lo
        out = shift_div(
            1 - phase(q * N, p) * (N * ex).exp(),
            1 - phase(q, p) * ex.exp(),
            int(q == 0),
        )
        return phase(q * (lo - b), p) * ((lo - c) * ex).exp() * out

    @cache
    def mon(v):
        i, j = v
        return phase(xi * i, p) * acb_series([0, (i * kappa + j) / R]).exp()

    def fs(a, b, m, n, u, v):
        if not n:
            return acb_series([0])
        aq, a = divmod(a, m)
        bq, b = divmod(b, m)
        u = add(u, mul(aq, v))
        y = (a * (n - 1) + b) // m
        U = mon(u)
        tail = fs(m, m - b + a - 1, a, y, v, u) if y else acb_series([0])
        num = 1 - mon(add(mul(n, u), mul(y, v))) + (mon(v) - 1) * tail
        assert u != (0, 0)
        return mon(mul(bq, v)) * shift_div(num, 1 - U, int((xi * u[0]) % p == 0))

    u, v = (1, a), (0, -p)
    d = fs(a, b - hi, p, n, u, v) - fs(a, b - lo, p, n, u, v)
    return acb_series([0, (b - c) / R]).exp() * shift_div(d, mon((0, p)) - 1, 1)


def moment_dot(reading, polynomial, order):
    return sum(polynomial[i] * reading[i] * factorial(i) for i in range(order + 1))


def fixed_bilinear(a, b, p, n, xi, m, order):
    # Pole distances are binned separately on the two half-circles.
    central = p // m
    up = (p - 1) // 2
    wins = []
    if central >= 1:
        wins.append((0, min(central, up) + 1, 0, fmpq(p, m)))
        if min(central, up):
            wins.append((p - min(central, up), p, p, fmpq(p, m)))
    l = min(central, up) + 1
    while l <= up:
        h = min(2 * l - 1, up)
        c = fmpq(l + h, 2)
        scale = fmpq(3 * l, 4)
        wins.append((l, h + 1, c, scale))
        wins.append((p - h, p - l + 1, p - c, scale))
        l = h + 1
    ctx.cap = order + 4 * p.bit_length() + 12
    ctx.prec = (order + 20) * 25 + 8 * p.bit_length()
    kappa = fmpq(1, 1 << (2 * p.bit_length() + 40))
    r = acb(0, 2 * arb.pi() / p)
    q = phase(m * b, p)
    power = []
    for k in range(order + 1):
        # Sum j^k for j=0,..,m-1.
        power.append(
            (m ** (k + 1) - sum(comb(k + 1, j) * power[j] for j in range(k))) // (k + 1)
        )
    result = 0
    for lo, hi, c, scale in wins:
        P = moment_series(a, b, p, n, xi, lo, hi, c, scale, kappa)
        if c in (0, p):
            ratio = r * scale
            coefs = acb_series(
                [power[k] * ratio**k / factorial(k) for k in range(order + 1)]
            )
            result += moment_dot(P, coefs, order)
        else:
            Q = moment_series(a, b, p, n, (xi + m * a) % p, lo, hi, c, scale, kappa)
            coefs = 1 / (1 - acb_series([r * c, r * scale]).exp())
            result += moment_dot(P - q * Q, coefs, order)
    return result, len(wins)


def exponential_floor(a, b, modulus, width, u, v, field):
    if not width:
        return 0
    slope, a = divmod(a, modulus)
    offset, b = divmod(b, modulus)
    u = u * pow(v, slope, field) % field
    top = (a * (width - 1) + b) // modulus
    if u == 1 and not top:
        return pow(v, offset, field) * width % field
    inverse = pow(1 - u, -1, field)
    value = 1 - pow(u, width, field) * pow(v, top, field)
    if top:
        tail = exponential_floor(modulus, modulus - b + a - 1, a, top, v, u, field)
        value += (v - 1) * tail
    return pow(v, offset, field) * value * inverse % field


def interval_polynomial(a, b, modulus, width, u, z, low, high, field):
    u = u * pow(z, a, field) % field
    v = pow(z, -modulus, field)
    upper = exponential_floor(a, b - high, modulus, width, u, v, field)
    lower = exponential_floor(a, b - low, modulus, width, u, v, field)
    return (
        pow(z, b, field)
        * (upper - lower)
        * pow(pow(z, modulus, field) - 1, -1, field)
        % field
    )


def exact_floor_checks():
    field = 1_000_000_007
    rng = Random(86)
    tests = 0
    while tests < 20_000:
        modulus = rng.randrange(2, 130)
        a, b = [rng.randrange(-300, 301) for _ in range(2)]
        width = rng.randrange(40)
        u, v, z = [rng.randrange(1, field) for _ in range(3)]
        low, high = sorted(rng.choices(range(modulus + 1), k=2))
        try:
            count = exponential_floor(a, b, modulus, width, u, v, field)
            cut = interval_polynomial(a, b, modulus, width, u, z, low, high, field)
        except ValueError:
            continue
        assert (
            count
            == sum(
                pow(u, x, field) * pow(v, (a * x + b) // modulus, field)
                for x in range(width)
            )
            % field
        )
        assert (
            cut
            == sum(
                pow(u, x, field) * pow(z, r, field)
                for x in range(width)
                if low <= (r := (a * x + b) % modulus) < high
            )
            % field
        )
        tests += 1
    p, width = 2**61 - 1, 10**100 + 1
    for a, b, u, z in (
        (83, -987, 5, 7),
        (-3024, 54, 19, 21),
        (p // 9, -p // 5, 11, 27),
        (-p // 8, p // 6, 31, 13),
    ):
        total = interval_polynomial(a, b, p, width, u, z, 0, p, field)
        pieces = ((0, p // 3), (p // 3, 2 * p // 3), (2 * p // 3, p))
        subtotal = sum(
            interval_polynomial(a, b, p, width, u, z, low, high, field)
            for low, high in pieces
        )
        assert total == subtotal % field
    print(
        f"{tests} exact floor/interval comparisons and four huge-width refinements passed"
    )


def run():
    exact_floor_checks()
    cases = [
        (337, 31, 73, 96, 79, 39),
        (
            2**61 - 1,
            711577736181785429,
            53873247739188842,
            2**61 - 1,
            2**37,
            2**36 + 12,
        ),
    ]
    for p, a, b, n, m, q in cases:
        start = perf_counter()
        xi = -a * q % p
        v, bins = fixed_bilinear(a, b, p, n, xi, m, 120)
        if n == p:
            expected = p * phase(b * q, p)
        else:
            expected = sum(
                phase((a * x + b) * y + xi * x, p) for x in range(n) for y in range(m)
            )
        err = (v - expected).abs_upper()
        print(
            f"p={p}, N={n}, M={m}: {bins} bins, absolute error upper bound {err.str(4)}, elapsed={perf_counter() - start:.3f}s",
            flush=True,
        )
        assert err < 1e-6


if __name__ == "__main__":
    run()
