"""Select a guarded dual Fourier box using an exact one-row tail and a physical cap.

All width scores are rational lower bounds. The grade audit and the tiny
literal Fourier control are independent of the selector.
"""
from cmath import exp
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import isqrt, pi, sqrt

from flint import arb, ctx

from native_full_lane_join import kernel_incumbent


def one_minus_power(coefficients, power):
    output = coefficients + [0] * power
    for i, value in enumerate(coefficients):
        output[i + power] -= value
    return output


class BoxTail:
    """Count one tail using coefficients of a fixed rational generating function."""

    def __init__(self, anchor):
        sizes = [abs(a) for a in anchor if a]
        self.total = sum(sizes)
        self.dimension = len(sizes)
        numerator = [1]
        for size in sizes:
            numerator = one_minus_power(numerator, size)
        self.numerator = numerator
        self.denominator = one_minus_power(numerator, 1)
        self.order = len(self.denominator) - 1
        self.initial = [1]
        for t in range(1, self.order):
            value = -sum(self.denominator[j] * self.initial[t - j] for j in range(1, t + 1))
            self.initial.append(value)
        self.work = Counter()

    def multiply(self, left, right):
        """Polynomial product modulo the reversed monic denominator."""
        k = self.order
        output = [0] * (2 * k - 1)
        for i, x in enumerate(left):
            for j, y in enumerate(right):
                output[i + j] += x * y
        for i in reversed(range(k, len(output))):
            for j in range(1, k + 1):
                output[i - j] -= output[i] * self.denominator[j]
        self.work['recurrence products'] += 1
        return output[:k]

    @cache
    def coefficient(self, index):
        self.work['distinct denominator coefficients'] += 1
        k = self.order
        remainder = [1] + [0] * (k - 1)
        power = [0, 1] + [0] * (k - 2)
        while index:
            if index & 1:
                remainder = self.multiply(remainder, power)
            index >>= 1
            if index:
                power = self.multiply(power, power)
        return sum(x * y for x, y in zip(remainder, self.initial))

    def exact_tail(self, p, width):
        side = 2 * width + 1
        last = self.total * width - p // 2 - 1
        count = 0
        for j, value in enumerate(self.numerator):
            index = last - side * j
            if value and index >= 0:
                self.work['CDF terms'] += 1
                count += value * self.coefficient(index)
        answer = Fraction(2 * count, side ** self.dimension)
        assert 0 <= answer <= 1
        return answer


def fourier_floor(n, p, side, cap):
    """Round every factor down, then minimize the product exactly over the ball."""
    scale = 1 << 96
    weights = [scale]
    for j in range(1, isqrt(cap) + 1):
        if j % p == 0:
            weights.append(scale)
            continue
        angle = arb.pi() * j / p
        factor = abs((side * angle).sin() / (side * angle.sin()))
        weights.append(max(0, int((scale * factor.lower()).floor().unique_fmpz())))
    table = [1] * (cap + 1)
    for _ in range(n):
        table = [min(table[b - j*j] * weights[j] for j in range(isqrt(b) + 1))
                 for b in range(cap + 1)]
    return Fraction(table[cap], scale ** n)


def score(n, p, cap, tail, width):
    side = 2 * width + 1
    beta = min(Fraction(1), n * tail.exact_tail(p, width))
    characteristic = fourier_floor(n, p, side, cap)
    surviving = max(Fraction(0), characteristic - beta)
    return p * Fraction(side, p) ** n * surviving ** 2, beta, characteristic


def physical_audit(n, p, weights, cap):
    """Independent enumeration of original coefficient vectors only after selection."""
    counts = Counter()
    work = Counter()

    def visit(i, energy, syndrome):
        work['nodes'] += 1
        if i == n:
            work['full words'] += 1
            if energy and syndrome % p == 0:
                counts[energy] += 1
            return
        limit = isqrt(cap - energy)
        for digit in range(-limit, limit + 1):
            visit(i + 1, energy + digit*digit, syndrome + digit*weights[i])

    visit(0, 0, 0)
    return dict(sorted(counts.items())), dict(work)


def run_native(n, p, omega):
    weights = [pow(omega, j, p) for j in range(n)]
    anchor = tuple(kernel_incumbent(p, weights))
    assert sum(x*y for x, y in zip(anchor, weights)) % p == 0
    cap = sum(a*a for a in anchor)
    tail = BoxTail(anchor)
    strict = (p-1) // (2 * tail.total)
    endpoint = max(strict, p // 4)
    # Endpoints and 63 intervening grid points are set independently of the shell.
    widths = sorted({strict + j * (endpoint-strict) // 64 for j in range(65)})
    scores = {width: score(n, p, cap, tail, width) for width in widths}
    winner = max(widths, key=lambda w: scores[w][0])
    bound, beta, characteristic = scores[winner]
    print('input', (n, p, omega), 'native anchor', anchor, 'input energy cap', cap)
    print('widths tried', len(widths), 'positive floors', sum(v[0] > 0 for v in scores.values()),
          'recurrence order', tail.order, 'costs', dict(tail.work))
    print('strict/selected widths', strict, winner, 'single row tail', tail.exact_tail(p, winner),
          'certified union upper', float(beta), 'characteristic lower', float(characteristic))
    print('strict per-word / signed-orbit lower', float(scores[strict][0]), float(2*n*scores[strict][0]))
    print('selected per-word / signed-orbit lower', float(bound), float(2*n*bound))
    histogram, cost = physical_audit(n, p, weights, cap)
    assert histogram and histogram[min(histogram)] >= 2*n
    print('post-selection original shell', histogram, 'audit', cost)


def micro_control():
    n, p, omega = 2, 17, 4
    anchor = (-4, 1)
    rows = (anchor, (-1, -4))
    width = 3
    side = 2 * width + 1
    offsets = list(product(range(-width, width+1), repeat=n))
    tail = BoxTail(anchor)
    scalar_bad = sum(abs(-4*x+y) > p//2 for x, y in offsets)
    assert Fraction(scalar_bad, len(offsets)) == tail.exact_tail(p, width)
    good = [d for d in offsets if all(abs(sum(x*y for x,y in zip(row,d))) <= p//2 for row in rows)]
    supported = set()
    for x,y in good:
        for t in range(p):
            v = ((t+x) % p, (omega*t+y) % p)
            r,s = ((sum(a*b for a,b in zip(row,v)) + p//2) % p - p//2 for row in rows)
            assert ((-4*r-s), r-4*s) == (p*x,p*y)
            assert (v[0]-x) % p == t
            assert v not in supported
            supported.add(v)
    amplitudes = []
    phase = [exp(-2j*pi*i/p) for i in range(p)]
    denominator = sqrt(p * len(offsets) * p**n)
    for f in product(range(p),repeat=n):
        A = sum(phase[(u*f[0]+v*f[1]) % p] for u,v in supported) / denominator
        if (f[0]+omega*f[1]) % p:
            assert abs(A) < 1e-12
        else:
            predicted = p * sum(phase[(u*f[0]+v*f[1]) % p] for u,v in good) / denominator
            assert abs(A-predicted) < 1e-12
        amplitudes.append(abs(A)**2)
    failure = Fraction(len(offsets)-len(good),len(offsets))
    fallback = tuple(a % p for a in anchor)
    assert any(fallback) and (fallback[0] + omega*fallback[1]) % p == 0
    amplitudes[p*fallback[0]+fallback[1]] += float(failure)
    assert abs(sum(amplitudes) - 1) < 1e-12
    print('literal Fourier control', len(offsets), 'offsets,',len(good),'survive;',
          len(supported), 'distinct translated offsets;', len(amplitudes),'frequencies; native fallback', failure)


if __name__ == '__main__':
    ctx.prec = 160
    run_native(8, 3217, 279)
    run_native(16, 65537, 2)
    micro_control()
