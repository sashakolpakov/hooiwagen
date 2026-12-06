"""Certify numerical exponents and integer midpoint rounding."""

from itertools import product

from flint import arb, ctx


def binary_entropy(p):
    return (-p * p.log() - (1 - p) * (1 - p).log()) / arb(2).log()


def entropy_bounds():
    ctx.prec = 192
    two = arb(2).log()
    beta = arb(6731) / 100000
    z = arb(7) / 24
    w = arb(1) / 34
    even = 1 + 2 * z**4 / (1 - z**12)
    odd = 2 * z / (1 - z**8)
    parity = ((even + w * odd).log() - beta * z.log() - w.log() / 60) / two
    assert parity < arb(2495) / 10000

    z = arb(1) / 57
    theta_bound = 1 + 2 * z + 2 * z**4 / (1 - z**5)
    half = (theta_bound.log() - beta * z.log() / 2) / two
    assert half < arb(2460593) / 10000000

    density = arb(1) / 8192
    extended = density + (density * beta).sqrt()
    sparse = half + binary_entropy(density) + density
    sparse += extended * binary_entropy(density / extended)
    assert sparse < arb(2487) / 10000
    print(f"parity exponent <= {parity}")
    print(f"half-ball exponent <= {half}")
    print(f"sparse-anchor exponent <= {sparse}")


def check_midpoints():
    checked = 0
    for word in product(range(-3, 4), repeat=4):
        if not any(word):
            continue
        scalar_twice = 0
        anchor = []
        for digit in word:
            if digit % 2 == 0:
                anchor.append(digit // 2)
                continue
            sign = -1 if scalar_twice * digit > 0 else 1
            anchor.append((digit + sign) // 2)
            scalar_twice += sign * digit
        energy = sum(x * x for x in word)
        odd_count = sum(x % 2 for x in word)
        cap = max(
            sum(x * x for x in anchor),
            sum((a - x) ** 2 for a, x in zip(anchor, word)),
        )
        assert energy + odd_count <= 4 * cap
        assert 4 * cap <= energy + odd_count + 2 * max(map(abs, word))
        checked += 1
    print(f"integer midpoint checks: {checked}")


if __name__ == "__main__":
    entropy_bounds()
    check_midpoints()
