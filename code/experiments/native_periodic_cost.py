"""Exact finite checks for the single native ideal with a periodic coefficient cost."""

from itertools import product
from math import isqrt
from collections import defaultdict


def centered(t, modulus):
    return (t + modulus // 2) % modulus - modulus // 2


def local_price(t, h):
    modulus = 1 + h * h
    residual = centered(h * t, modulus)
    x, y = (t + h * residual) // modulus, (h * t - residual) // modulus
    assert x + h * y == t and h * x - y == residual
    return x * x + y * y, x, y


def integer_ball(dimension, cap):
    if dimension == 0:
        yield ()
        return
    radius = isqrt(cap)
    for value in range(-radius, radius + 1):
        for tail in integer_ball(dimension - 1, cap - value * value):
            yield (value,) + tail


def check_fixture(p, omega, h, cap):
    n = 4
    assert all(p % d for d in range(2, isqrt(p) + 1))
    assert pow(omega, n, p) == p - 1
    assert 1 + h * h > 4 * cap
    roots = tuple(pow(omega, j, p) for j in range(n))

    # A word below the cap has |t| <= sqrt(M * cap) at each site.
    radius = isqrt((1 + h * h) * cap)
    alphabet = []
    for t in range(-radius, radius + 1):
        price, x, y = local_price(t, h)
        if price <= cap:
            alphabet.append((t, price, x, y))
    native = {}
    for entries in product(alphabet, repeat=n):
        z, prices, x, y = zip(*entries)
        if sum(prices) <= cap and sum(t * w for t, w in zip(z, roots)) % p == 0:
            native[z] = (sum(prices), x + y)

    # Independently search the ordinary eight-dimensional coefficient ball.
    physical = {}
    for word in integer_ball(2 * n, cap):
        x, y = word[:n], word[n:]
        z = tuple(a + h * b for a, b in zip(x, y))
        if sum(t * w for t, w in zip(z, roots)) % p == 0:
            assert z not in physical
            physical[z] = (sum(a * a for a in word), word)
    assert native == physical
    mu = min(price for price, _ in native.values() if price)
    minima = [z for z, (price, _) in native.items() if price == mu]
    ordinary_on_minima = min(sum(t * t for t in z) for z in minima)

    # Differences from one point of the largest residue class give the bound.
    side = isqrt((ordinary_on_minima - 1) // n)
    strictly_shorter = ((side + 1) ** n + p - 1) // p - 1
    print(f"p={p} omega={omega} h={h}: {len(native)} words through {cap}, "
          f"minimum {mu} ({len(minima)} ties), least ordinary squared length "
          f"on these ties {ordinary_on_minima}, at least {strictly_shorter} "
          "strictly shorter nonzero ordinary native words")


def check_uniform_family():
    n, cap, p = 4, 33, 2013265921
    assert all(p % d for d in range(2, isqrt(p) + 1))
    assert p > (41 * cap) ** (n // 2)
    omega = pow(31, (p - 1) // (2 * n), p)
    assert pow(omega, n, p) == p - 1
    quarter = pow(4, -1, p)
    choices = [(centered(-omega + sign * quarter, p), sign) for sign in (-1, 1)]
    h, sign = max(choices, key=lambda pair: abs(pair[0]))
    assert 4 * abs(h) >= p - 1
    roots = tuple(pow(omega, j, p) for j in range(n))

    # Exhaust both four-dimensional balls and join their residues. This search
    # receives the public congruence and does not assume an algebraic relation.
    groups = defaultdict(list)
    for x in integer_ball(n, cap):
        residue = sum(a * b for a, b in zip(x, roots)) % p
        groups[residue].append((sum(a * a for a in x), x))
    found = set()
    for residue, words in groups.items():
        for y_cost, y in words:
            for x_cost, x in groups.get((-h * residue) % p, ()):
                if 0 < x_cost + y_cost <= cap:
                    found.add((x, y))

    expected = set()
    for j in range(n):
        for orientation in (-1, 1):
            unit = [orientation * (i == j) for i in range(n)]
            shifted = [-unit[-1], *unit[:-1]]
            x = tuple(4 * a - sign * b for a, b in zip(shifted, unit))
            y = tuple(4 * b for b in unit)
            expected.add((x, y))
    assert found == expected and len(found) == 2 * n
    ordinary = set()
    for x, y in found:
        z = tuple(a + h * b for a, b in zip(x, y))
        assert sum(local_price(t, h)[0] for t in z) == cap
        assert any(t % p for t in z)
        ordinary.add(sum(t * t for t in z))
    assert ordinary == {(4 * h - sign) ** 2 + 16}
    lower = ordinary.pop()
    side = isqrt((lower - 1) // n)
    preceding = ((side + 1) ** n + p - 1) // p - 1
    print(f"uniform family p={p} omega={omega} h={h} sign={sign}: "
          f"exact minimum {cap} ({len(found)} ties), native squared length "
          f"{lower}, at least {preceding} strictly shorter nonzero native words")


def main():
    for h in range(-9, 10):
        for t in range(-40, 41):
            bound, _, _ = local_price(t, h)
            assert bound == min((t - h * y) ** 2 + y * y
                                for y in range(-isqrt(bound), isqrt(bound) + 1))
    check_fixture(17, 2, 20, 4)
    check_fixture(65537, 4096, -4097, 4)
    check_uniform_family()


if __name__ == "__main__":
    main()
