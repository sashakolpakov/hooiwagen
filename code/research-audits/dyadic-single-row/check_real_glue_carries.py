"""Compare a two-arm carry search with the complete first shell of a dyadic cube."""

from itertools import product
from math import isqrt


def signed_arms(n):
    # w=(1+X)u, u real, satisfies w=X*conjugate(w). Each orbit has two sites.
    pairs = []
    for index in range(n):
        other = (1 - index) % n
        if index < other:
            sign = 1 if 1 - index >= 0 else -1
            pairs.append((index, other, sign))
    return pairs


def pack(values, pairs):
    result = [0] * (2 * len(values))
    for value, (first, second, sign) in zip(values, pairs):
        result[first], result[second] = value, sign * value
    return result


def multiply_i(word):
    half = len(word) // 2
    return [-value for value in word[half:]] + word[:half]


def ball(dimension, cap):
    if dimension == 0:
        yield ()
        return
    radius = isqrt(cap)
    for value in range(-radius, radius + 1):
        for tail in ball(dimension - 1, cap - value * value):
            yield (value, *tail)


def check(n, slope):
    pairs = signed_arms(n)
    dimension = len(pairs)
    scale = 1 + slope * slope
    axis_period = 2 * scale
    recovered_slope = isqrt(axis_period // 2 - 1)
    assert recovered_slope == slope and slope % 2 == 0
    best = 2 * scale
    shell = set()
    examined = 0
    for carry in ball(dimension, 4):
        examined += 1
        w = pack(carry, pairs)
        # c=i-2i/(1+X) acts as i on packed residues modulo two.
        ic = multiply_i(w)
        parities = tuple(ic[first] % 2 for first, _, _ in pairs)
        if any(carry):
            options = product(*[(-1, 1) if odd else (0,) for odd in parities])
        else:
            # Zero carry requires the shortest NONZERO completion in 2S.
            options = (tuple(sign * 2 if j == k else 0 for j in range(dimension))
                       for k in range(dimension) for sign in (-1, 1))
        for completion in options:
            # k = u+bj and j=(v-bu)/(1+b²). The original R-coordinates
            # after dividing out (1+ib) equal ((1+X)k + i(1+X)j)/2.
            numerator = [p + q for p, q in zip(pack(completion, pairs), ic)]
            assert all(value % 2 == 0 for value in numerator)
            native = tuple(value // 2 for value in numerator)
            u = [k - slope * j for k, j in zip(completion, carry)]
            v = [slope * k + j for k, j in zip(completion, carry)]
            twice_energy = sum(t*t for t in u + v)
            energy = scale * sum(t*t for t in native)
            assert twice_energy == 2 * energy and energy > 0
            if energy <= best:
                if energy < best:
                    best, shell = energy, set()
                shell.add(native)
    # Independent reference in the original written coefficient Gram, scale*I.
    reference = {tuple(sign if j == k else 0 for j in range(n))
                 for k in range(n) for sign in (-1, 1)}
    assert best == scale and shell == reference
    half_width = isqrt(scale // (2 * dimension))
    cheap_label_lower_bound = (2 * half_width + 1) ** dimension
    return examined, len(shell), cheap_label_lower_bound


if __name__ == "__main__":
    print("degree slope carries minima lower_bound_on_cheap_labels")
    for degree in (4, 8, 16, 32):
        for b in (2, 8, 256, 2**40):
            print(degree, b, *check(degree, b))
