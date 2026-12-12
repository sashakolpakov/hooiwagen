"""Check dyadic content thresholds, optimal multiplier energies and native descents."""

from collections import Counter
from fractions import Fraction
from math import isqrt


def shell(n, energy):
    if n == 0:
        if energy == 0:
            yield ()
        return
    radius = isqrt(energy)
    for digit in range(-radius, radius + 1):
        for tail in shell(n - 1, energy - digit * digit):
            yield (digit, *tail)


def shift(word, offset):
    n = len(word)
    return tuple(
        (-1 if (j - offset) // n % 2 else 1) * word[(j - offset) % n] for j in range(n)
    )


def add(x, y, sign=1):
    return tuple(a + sign * b for a, b in zip(x, y, strict=True))


def energy(x):
    return sum(a * a for a in x)


def half(x):
    return None if any(t % 2 for t in x) else tuple(t // 2 for t in x)


def div_uniformizer(x):
    # Multiply by (1 + Z + ... + Z^(m-1))/2. Successive output digits are partial sums.
    first = x[0] - sum(x[1:])
    if first % 2:
        return None
    out = [first // 2]
    for t in x[1:]:
        out.append(out[-1] + t)
    result = tuple(out)
    assert add(result, shift(result, 1), -1) == x
    return result


def valuation(x):
    assert any(x)
    count = 0
    while (reduced := div_uniformizer(x)) is not None:
        count += 1
        x = reduced
    return count


def divide_gaussian(x):
    return half(add(x, shift(x, len(x) // 2), -1))


def mul(x, y):
    out = [0] * len(x)
    for j, a in enumerate(y):
        for k, b in enumerate(shift(x, j)):
            out[k] += a * b
    return tuple(out)


def conjugate(x, t):
    n = len(x)
    out = [0] * n
    for j, b in enumerate(x):
        out[(j * t) % n] = (-1 if (j * t) // n % 2 else 1) * b
    return tuple(out)


def minimum_filters(n):
    unit = (1, *(0 for _ in range(n - 1)))
    integral = [x for e in range(1, 5) for x in shell(n, e)]
    valuations = {x: valuation(x) for x in integral}
    for r in range(n):
        eligible = [x for x in integral if valuations[x] >= n - r]
        assert min(energy(x) for x in eligible) == (4 if r < n // 2 else 2)
        if r < n // 2:
            ordinary = {tuple(2 * t for t in shift(unit, j)) for j in range(2 * n)}
            extra = set()
            for j in range(n):
                if j % (n // 2) == 0:
                    continue
                e = j & -j
                if e + r < n // 2:
                    continue
                for sign in (-1, 1):
                    binomial = add(unit, shift(unit, j), sign)
                    scaled = add(binomial, shift(binomial, n // 2))
                    for a in range(2 * n):
                        extra.add(shift(scaled, a))
            assert set(eligible) == ordinary | extra
    flat = 0
    for r in range(n):
        a = unit
        for j in range(n.bit_length() - 1):
            if r & (1 << j):
                a = add(a, shift(a, 1 << j), -1)
        assert energy(a) == 2 ** r.bit_count() and valuation(a) == r
        orbit = [conjugate(a, t) for t in range(1, 2 * n, 2)]
        # Test the exact flat metric for an off-axis multiplier.
        h = tuple((5 * j - 2) % 7 - 3 for j in range(n))
        assert sum(energy(mul(v, h)) for v in orbit) == energy(h) * sum(
            map(energy, orbit)
        )
        flat += 1
    print(
        f"degree {n}: all {n} residue valuations, {len(integral)} numerators, {flat} flat tuples"
    )


def native_minima(n, p, root, cap):
    weights = [pow(root, j, p) for j in range(n)]
    assert pow(root, n, p) == p - 1
    words = {
        x
        for e in range(1, cap + 1)
        for x in shell(n, e)
        if sum(t * w for t, w in zip(x, weights, strict=True)) % p == 0
    }
    assert words and min(map(energy, words)) == cap
    counts = Counter(valuation(x) for x in words)
    moves = Counter()
    for x in words:
        v = valuation(x)
        stride = 1 << (n // 2 - v - 1).bit_length()
        for j in range(stride, n, stride):
            assert sum(a * b for a, b in zip(x, shift(x, j), strict=True)) == 0
        for j in range(1, n):
            if j % (n // 2) == 0 or (j & -j) < n // 2 - v:
                continue
            for sign in (-1, 1):
                y = divide_gaussian(add(x, shift(x, j), sign))
                assert y is not None and y in words
                assert valuation(y) == v + (j & -j) - n // 2
                moves[v, valuation(y)] += 1
    assert sum(moves.values()) > 0 and any(v < n // 4 for v in counts)
    print(f"native {(n, p, root)}: shell {dict(counts)}, moves {dict(moves)}")
    return len(words), sum(moves.values())


def binary_valuation(bits):
    # Multiplicity of (1+Z) in the binary polynomial, encoded low coefficient first.
    v = 0
    while bits.bit_count() % 2 == 0:
        quotient = 0
        while bits:
            top = bits.bit_length() - 1
            assert top >= 1
            quotient ^= 1 << (top - 1)
            bits ^= 3 << (top - 1)
        bits = quotient
        v += 1
    return v


def binary_profile_replay():
    tested = 0
    for n in (2, 4, 8, 16):
        for bits in range(1, 1 << n):
            r = binary_valuation(bits)
            assert bits.bit_count() >= 1 << r.bit_count()
            for j in range(n.bit_length()):
                k = 1 << j
                block = bits & ((1 << k) - 1)
                repeated = sum(block << start for start in range(0, n, k))
                assert (bits == repeated) == (r >= n - k)
            tested += 1
    return tested


def theta_check():
    # x=1/8. theta(x) <= 1+2x/(1-x^3) by consecutive square gaps.
    x = Fraction(1, 8)

    def theta_bound(z):
        return 1 + 2 * z / (1 - z**3)

    even = theta_bound(x * x) ** 2
    assert (theta_bound(x) ** 2 / (1 + 2 * x * x) ** 2 - 1) < Fraction(471, 1000)
    # For j<=n/4096 use (e*n/(2*j))^j with e<11/4 and multiply
    # by the odd/even local theta ratio in each selected slot.
    assert even**1000 < 2**89  # (1/2)log2 even < .0445
    assert Fraction(11, 4) * 2048 * Fraction(471, 1000) < 2**12
    assert Fraction(89, 2000) + 3 * Fraction(67310, 1_000_000) + Fraction(
        12, 4096
    ) < Fraction(2494, 10000)
    repeated_exponent = Fraction(89, 2000) + 3 * Fraction(6731, 100000)
    # log2(1+x)<3x/2 for x>0.
    repeated_exponent += Fraction(3, 32) * Fraction(471, 1000) ** 8
    assert repeated_exponent < Fraction(2467, 10000)
    print("Unknown parity exceptions n/4096: certified exponent <.2494, times n+1.")


if __name__ == "__main__":
    for degree in (4, 8, 16):
        minimum_filters(degree)
    assert native_minima(16, 577, 400, 4) == (96, 128)
    assert binary_profile_replay() == 65808
    theta_check()
