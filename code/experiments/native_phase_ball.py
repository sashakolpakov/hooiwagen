"""Exact integral pricing of phase-tilted, bare conductor halves at a native prime."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt

from folded_anchor_windows import energy, evaluate
from native_relative_mode_agreement import first_shell_audit
from paired_foreign_views import product, rotate


def phase_numerator(degree, j):
    """Return N,D with ((2+3Y^j)/(2+3Y^(-j)))^2 = N/D, in the power basis."""
    one = (1,) + (0,) * (degree - 1)
    order = 2 * degree // gcd(2 * degree, j)
    top = tuple(2 * u + 3 * v for u, v in zip(one, rotate(one, j)))
    bottom = tuple(2 * u + 3 * v for u, v in zip(one, rotate(one, -j)))
    inverse_top = [0] * degree
    for i in range(order):
        scalar = 2 ** (order - 1 - i) * (-3) ** i
        pos = (-j * i) % (2 * degree)
        inverse_top[pos % degree] += scalar if pos < degree else -scalar
    inverse_bottom = 2 ** order - (-3) ** order
    assert product(inverse_top, bottom) == tuple(inverse_bottom * v for v in one)
    unsquared = product(inverse_top, top)
    num, den = product(unsquared, unsquared), inverse_bottom ** 2
    divisor = gcd(den, *num)
    num, den = tuple(v // divisor for v in num), den // divisor
    conjugate = (num[0],) + tuple(-v for v in reversed(num[1:]))
    assert product(num, conjugate) == tuple(den ** 2 * v for v in one)
    return num, den


def integral_ball(numerator, denominator, budget, work):
    """Enumerate x with sum (denominator*x_i-numerator_i)^2 <= budget."""
    suffix = [0] * (len(numerator) + 1)
    for i in reversed(range(len(numerator))):
        remainder = numerator[i] % denominator
        suffix[i] = suffix[i + 1] + min(remainder, denominator - remainder) ** 2

    def branch(prefix, left):
        work['nodes'] += 1
        i = len(prefix)
        if left < suffix[i]:
            return
        if i == len(numerator):
            work['leaves'] += 1
            yield prefix
            return
        step = isqrt(left - suffix[i + 1])
        lo = -((step - numerator[i]) // denominator)
        hi = (numerator[i] + step) // denominator
        for z in range(lo, hi + 1):
            yield from branch(prefix + (z,), left - (denominator * z - numerator[i]) ** 2)

    yield from branch((), budget)


def run():
    n, p, omega = 64, 67073, 1266
    m = n // 2
    theta = omega * omega % p
    rotations = {pow(theta, k, p): k for k in range(2 * m)}
    assert pow(omega, n, p) == p - 1 and len(rotations) == 2 * m
    one = (1,) + (0,) * (m - 1)
    outputs = defaultdict(list)
    work = Counter()
    for j in range(m):
        num, den = phase_numerator(m, j)
        center = tuple(4 * a for a in num)
        work['balls'] += 1
        for a0 in integral_ball(center, 3 * den, 10 * den ** 2, work):
            s = evaluate(a0, theta, p)
            work['leaf residue tests'] += 1
            if not s:
                continue
            k = rotations.get(-omega * pow(s, -1, p) % p)
            work['rotation dictionary queries'] += 1
            if k is None:
                continue
            a = rotate(a0, k)
            word = tuple(x for pair in zip(a, one) for x in pair)
            assert evaluate(word, omega, p) == 0
            tilted = Fraction(energy(a), 2) + 2 - Fraction(4 * sum(x*y for x, y in zip(a0, num)), 3 * den)
            assert tilted <= Fraction(5, 3)
            outputs[word].append((j, k, tilted))
    print('mixed search', dict(work))
    for w, charts in sorted(outputs.items()):
        print('word', [(i, a) for i, a in enumerate(w) if a], 'original energy', energy(w),
              'charts (j,k,Q)', sorted(charts))
    print('distinct words by energy', dict(Counter(energy(w) for w in outputs)))
    print('first successful (j,k,Q)', min(chart for charts in outputs.values() for chart in charts))
    axis_work = Counter()
    axis = {a for a in integral_ball((0,) * m, 1, 3, axis_work) if any(a) and not evaluate(a, theta, p)}
    print('pure left search', dict(axis_work), 'nonzero hits', len(axis))
    assert not axis
    lower_checked, minima = first_shell_audit(n, p, omega)
    assert lower_checked == 341504 and len(minima) == 128
    assert len(outputs) == 1
    (word, chart_list), = outputs.items()
    assert [(i, a) for i, a in enumerate(word) if a] == [(1, 1), (4, -1), (24, -1), (42, -1)]
    assert [(j, k) for j, k, _ in chart_list] == [(9, 26)]
    assert min(map(energy, outputs)) == 4
    assert {f for f in outputs if energy(f) == 4} == set(outputs) & minima
    print('independent audit', lower_checked, 'excluded,', len(minima), 'at the minimum,',
          len(set(outputs) & minima), 'normalized minima returned')


if __name__ == '__main__':
    run()
