"""Decoded Fourier preparation from signed coefficient types, before a word is known.

Run python3 experiments/decoded_shell_tensors.py. Kernel entries and probabilities
are numerical. The integer-shell audit runs only after the preparation is fixed.
"""

from functools import lru_cache
from fractions import Fraction
from math import isqrt, pi, prod, sin
from random import Random

import numpy as np
from flint import arb, ctx
from sympy import Matrix

from native_full_lane_join import energy, integer_ball, kernel_incumbent
from guarded_dual_box import BoxTail, score


def types(n, budget):
    """Counts of digits of each absolute magnitude, starting at zero."""
    largest = isqrt(budget)

    def visit(j, left, cap, tail):
        if j == 0:
            if left != n:
                yield (left,) + tail
            return
        for used in range(min(left, cap // (j * j)) + 1):
            yield from visit(j - 1, left - used, cap - used * j * j, (used,) + tail)

    return list(visit(largest, n, budget, ()))


def center(t, p):
    return (t + p // 2) % p - p // 2


def atom_gram(left, right, k):
    """Inner product of the two orbit averages, divided by the box density."""
    x = tuple(j for j, count in enumerate(left) for _ in range(count))

    @lru_cache(None)
    def average(remaining):
        total = sum(remaining)
        if not total:
            return 1
        z = x[len(x) - total]
        value = 0
        for j, count in enumerate(remaining):
            if count:
                rest = list(remaining)
                rest[j] -= 1
                value += count * (k(z - j) + k(z + j)) * average(tuple(rest))
        return value / (2 * total)

    return average(tuple(right))


def decode_checks(a, p, h, width):
    rows = [list(a)]
    for _ in range(1, len(a)):
        rows.append([-rows[-1][-1], *rows[-1][:-1]])
    matrix = Matrix(rows)
    assert matrix.det() and all(int(t) % p == 0 for t in matrix * Matrix(h))
    inverse = matrix.inv()
    rng = Random(48103)
    tests = [(t, [sign * width for _ in h]) for sign in (-1, 1) for t in (0, 1, p - 1)]
    tests.extend((rng.randrange(p), [rng.randint(-width, width) for _ in h]) for _ in range(32))
    for t, error in tests:
        received = Matrix([(u * t + v) % p for u, v in zip(h, error)])
        lifted = (matrix * received).applyfunc(lambda z: center(int(z), p))
        assert list(inverse * lifted) == error and (received[0] - error[0]) % p == t
    return len(tests)


def select_state(gram):
    """Frank-Wolfe on the minimum-norm convex hull; the final bound is checked."""
    count = len(gram)
    weights = np.full(count, 1.0 / count)
    for _ in range(500):
        values = gram @ weights
        norm = weights @ values
        j = int(np.argmin(values))
        gap = norm - values[j]
        if gap <= 1e-13:
            break
        step = min(1, gap / (gram[j, j] - 2 * values[j] + norm))
        weights *= 1 - step
        weights[j] += step
    return weights


def certify(family, k, coefficients, p, box, excluded=Fraction(0)):
    """Recompute the input state's pointwise floor with directed balls."""
    n = sum(family[0])
    density = p * (arb(box) / p) ** n
    values = [sum(c * atom_gram(a, b, k) for b, c in zip(family, coefficients) if c)
              for a in family]
    norm = sum(c * v for c, v in zip(coefficients, values))
    assert norm > 0
    penalty = arb(excluded.numerator) * sum(coefficients) / excluded.denominator
    masses = [density * (abs(v) - penalty)**2 / norm if abs(v) > penalty else arb(0)
              for v in values]
    # Round the reported floor downward, then verify the rational inequality.
    scale = 10**10
    floor_int = max(0, int(min(float(x) for x in masses) * (2 * n) * scale) - 1)
    assert not floor_int or all(2 * n * x > arb(floor_int) / scale for x in masses)
    return floor_int / scale


def kernels(p, box):
    @lru_cache(None)
    def floating(j):
        return 1.0 if j % p == 0 else sin(pi * box * j / p) / (box * sin(pi * j / p))

    @lru_cache(None)
    def intervals(j):
        if j % p == 0:
            return arb(1)
        angle = arb.pi() * j / p
        return (angle * box).sin() / (box * angle.sin())
    return floating, intervals


def prepare_type_weights(family, k):
    gram = np.array([[atom_gram(left, right, k) for right in family] for left in family])
    assert np.max(abs(gram - gram.T)) < 1e-12
    coefficients = [round(float(w) * 2**40) for w in select_state(gram)]
    return gram, coefficients


def direct_fourier_check():
    """Independent two-coordinate QFT and norm check over the whole group."""
    p, omega = 17, 4
    dual = np.zeros((p, p), dtype=complex)
    for s in (-1, 0, 1):
        for t in (-1, 0, 1):
            cs, ct = np.cos(2*pi*s/p), np.cos(2*pi*t/p)
            dual[s, t] = cs + ct + 3*cs*ct
    dual /= np.linalg.norm(dual)
    received = sum(np.roll(dual, (u, omega*u), axis=(0, 1)) for u in range(p)) / p**0.5
    physical = np.fft.fft2(received, norm="ortho")
    assert abs(np.linalg.norm(physical) - 1) < 1e-12
    expected = np.fft.fft2(dual, norm="ortho") * p**0.5
    for x in range(p):
        for y in range(p):
            target = 0 if (x + omega*y) % p else expected[x, y]
            assert abs(physical[x, y] - target) < 1e-12


def fixture(n, p, omega):
    h = [pow(omega, i, p) for i in range(n)]
    a = list(kernel_incumbent(p, h))
    budget = energy(a)
    width = (p - 1) // (2 * sum(abs(i) for i in a))
    box = 2 * width + 1
    checks = decode_checks(a, p, h, width)

    family = types(n, budget)
    k, certified_k = kernels(p, box)
    gram, coefficients = prepare_type_weights(family, k)
    weights = np.array(coefficients) / sum(coefficients)
    density = p * (box / p) ** n
    amplitudes = gram @ weights
    norm = weights @ amplitudes
    per_word = density * amplitudes**2 / norm
    # The raw flat Fourier state on exactly the same decoding window.
    flat = np.array([density * prod(k(j) ** (2 * c) for j, c in enumerate(T))
                     for T in family])
    # Everything above, including the lower bound, precedes the ground audit.
    bound = certify(family, certified_k, coefficients, p, box)
    print(f"n={n} p={p} basis={a} q={budget} L={width} types={len(family)} decode={checks}")
    print(f"absolute mass floor for any occupied first shell through the cap: {bound:.12g}")
    tail = BoxTail(a)
    endpoint = max(width, p // 4)
    grid = {width + j * (endpoint - width) // 64 for j in range(65)}
    prices = {w: score(n, p, budget, tail, w) for w in grid}
    expanded = max(sorted(grid), key=lambda w: prices[w][0])
    side = 2*expanded + 1
    k_expanded, certified_expanded = kernels(p, side)
    _, expanded_coefficients = prepare_type_weights(family, k_expanded)
    guarded = certify(family, certified_expanded, expanded_coefficients, p, side,
                      excluded=prices[expanded][1])
    print(f"guarded tensor: {len(grid)} widths, L={expanded}, orbit floor={guarded:.12g}")
    best = budget + 1
    histogram = {}
    audited = 0
    for x in integer_ball(n, budget):
        audited += 1
        q = energy(x)
        if not q or q > best or sum(u * v for u, v in zip(x, h)) % p:
            continue
        if q < best:
            best, histogram = q, {}
        T = tuple(sum(abs(z) == j for z in x) for j in range(len(family[0])))
        histogram[T] = histogram.get(T, 0) + 1
    assert histogram and sum(histogram.values()) % (2 * n) == 0
    ground = sum(count * per_word[family.index(T)] for T, count in histogram.items())
    flat_ground = sum(count * flat[family.index(T)] for T, count in histogram.items())
    assert ground + 1e-12 >= bound and ground <= 1 + 1e-12
    print(f"audited {audited} tuples: minimum={best}, histogram={histogram}")
    print(f"ground mass flat={flat_ground:.12g}, symmetric tensor={ground:.12g}")
    return best, ground


if __name__ == "__main__":
    ctx.prec = 160
    direct_fourier_check()
    assert fixture(8, 3217, 279)[0] == 11
    assert fixture(16, 65537, 2)[0] == 5
