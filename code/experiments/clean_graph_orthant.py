"""Check clean free-coordinate marginalization on a two-dimensional negacyclic graph."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt
from fractions import Fraction

from joint_orthant_state import ChildEnvelope

Q = 16
T = 12
HALF = (T + 1) // 2
D = 4
FEATURES = ((0, 0, 2), (1, 0, 1), (0, 1, 1))
ROOTS = (1, 1j, -1, -1j)


def error_word(x, y):
    def center(z):
        return (z + Q // 2) % Q - Q // 2
    return center(x - 2 * y), center(2 * x + y)


def branch_signs(j, pivot, sigma):
    if j == pivot:
        return sigma, sigma
    sign = -1 if j < pivot else 1
    return sign, -sign


def ramp_sum(c, lo, hi, phase):
    """Sum (s-c+1)_+ i^(phase*s) over an integer interval."""
    lo = max(c, lo)
    result = 0
    for residue in range(4):
        start = lo + (residue - lo) % 4
        if start <= hi:
            count = (hi - start) // 4 + 1
            result += ROOTS[phase * residue % 4] * count * (start - c + 1 + 2 * (count - 1))
    return result


@lru_cache(maxsize=None)
def run_sum(a, b, signs, window, phase):
    """Close the sum of a character on a signed rectangle cut by a sum window."""
    aa = sorted(z * signs[0] for z in a)
    bb = sorted(z * signs[1] for z in b)
    origin = aa[0] + bb[0]
    lo, hi = max(window[0], origin), min(window[1], aa[1] + bb[1])
    if lo > hi:
        return 0
    width_a, width_b = aa[1] - aa[0] + 1, bb[1] - bb[0] + 1
    return (ramp_sum(origin, lo, hi, phase) - ramp_sum(origin + width_a, lo, hi, phase)
            - ramp_sum(origin + width_b, lo, hi, phase)
            + ramp_sum(origin + width_a + width_b, lo, hi, phase))


def buckets(envelope, restriction):
    for cost, width in envelope.occupied:
        low = envelope.starts[cost]
        high = low + width - 1
        low, high = max(low, restriction[0]), min(high, restriction[1])
        if low <= high:
            yield cost, (low, high)


def character_transfer(env, pivot, sigma, left_positive, alpha, beta, prefix):
    phases = (-alpha - 2 * beta, 2 * alpha - beta, alpha, beta)
    bound = 2 * isqrt(HALF) + 2
    dp = {(0, 0, False): 1}
    for j in range(D):
        signs = branch_signs(j, pivot, sigma)
        window = prefix[j] if j < len(prefix) else (-bound, bound)
        a_range, b_range = (0, bound), (0, bound)
        if j == pivot:
            a_range = (1, bound) if left_positive else (0, 0)
            if not left_positive:
                b_range = (1, bound)
        edges = []
        for ca, a in buckets(env, a_range):
            for cb, b in buckets(env, b_range):
                total = run_sum(a, b, signs, window, phases[j])
                at_zero = (run_sum(a, b, signs, (0, 0), phases[j])
                           if j < 2 and window[0] <= 0 <= window[1] else 0)
                if j >= 2:
                    edges.append((ca, cb, False, total))
                else:
                    edges.extend([(ca, cb, False, at_zero), (ca, cb, True, total - at_zero)])
        nxt = defaultdict(complex)
        for (a, b, nz), value in dp.items():
            for ca, cb, seen, weight in edges:
                if weight and a + ca <= env.buckets and b + cb <= env.buckets:
                    nxt[a + ca, b + cb, nz or seen] += value * weight
        dp = nxt
    return sum(value for (_, _, nz), value in dp.items() if nz)


def prefix_mass(env, prefix):
    differences = Counter()
    for a, b, u in FEATURES:
        for c, d, v in FEATURES:
            differences[(a-c) % 4, (b-d) % 4] += u * v
    value = sum(mult * character_transfer(env, i, sign, pos, a, b, prefix)
                for i, sign, pos in product(range(D), (-1, 1), (False, True))
                for (a, b), mult in differences.items())
    assert value.imag == 0
    return int(value.real)


def exhaustive(env):
    words = [env.unrank(k) for k in range(env.total)]
    weights = Counter()
    for i, sign in product(range(D), (-1, 1)):
        for a, b in product(words, repeat=2):
            if not a[i] + b[i]:
                continue
            z = tuple(l * x + r * y for j, (x, y) in enumerate(zip(a, b))
                      for l, r in [branch_signs(j, i, sign)])
            x, y, e, f = z
            if not (x or y):
                continue
            amplitude = sum(mult * ROOTS[(alpha * (e - x + 2*y) + beta * (f - 2*x - y)) % 4]
                            for alpha, beta, mult in FEATURES)
            weights[x, y] += int((amplitude * amplitude.conjugate()).real)
    return weights


def main():
    env = ChildEnvelope(D, T)
    weights = exhaustive(env)
    cases = [(), ((-3, -1),), ((0, 0),), ((1, 3),), ((-1, -1), (0, 1))]
    for prefix in cases:
        measured = prefix_mass(env, prefix)
        expected = sum(w for x, w in weights.items()
                       if all(lo <= z <= hi for z, (lo, hi) in zip(x, prefix)))
        assert measured == expected
    # Integer counts stay exactly representable for the four-period Gaussian arithmetic here.
    assert 16 * 8 * D * env.total ** 2 < 2 ** 53
    energies = {x: sum(z*z for z in x + error_word(*x)) for x in weights}
    # Independent global audit through the supplied incumbent.
    scan = range(-isqrt(T), isqrt(T) + 1)
    mu = min(sum(z*z for z in x + error_word(*x)) for x in product(scan, repeat=2) if any(x))
    assert T == sum(z*z for z in (1, 1) + error_word(1, 1))
    total = sum(weights.values())
    ground = sum(w for x, w in weights.items() if energies[x] == mu)
    bound = Fraction(4 * 16, total)
    assert 0 < bound <= Fraction(ground, total)
    print("incumbent", T, "minimum", mu, "Z", Fraction(total, 16),
          "certified mass", bound, "actual clean ground mass", Fraction(ground, total),
          "prefix checks", len(cases))


if __name__ == "__main__":
    main()
