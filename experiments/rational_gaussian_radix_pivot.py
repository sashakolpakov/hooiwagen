"""Use an input-acquired fractional Gaussian radix and one exact closing division."""

from fractions import Fraction
from math import isqrt

from congruence_dither_anchors import energy, native_rows
from gaussian_radix_pivot import (
    ONE,
    ZERO,
    add,
    ceiling_sqrt,
    conj,
    disk,
    divide,
    mul,
    nearest,
    physical_slot,
    square,
    sub,
    xgcd,
)
from joint_raw_target import brute_words


def ceiling(q):
    return -(-q.numerator // q.denominator)


def sqrt_upper(num, den, grid):
    return Fraction(ceiling_sqrt((num * grid * grid + den - 1) // den), grid)


def prime_ratio(p, omega, n, limit, equal=False):
    roots = {pow(omega, k, p): k for k in range(1, 2*n, 2)}
    all_digits = [(square(z), z) for z in disk(limit) if 0 < square(z) < p]
    best = None
    tests = 0
    for parity in (1, 3):
        imag = pow(omega, parity * (n // 2), p)
        pi, _, _ = xgcd((p, 0), (-imag, 1))
        assert square(pi) == p
        images = [(norm, z, (z[0] + imag * z[1]) % p) for norm, z in all_digits]
        for db, b, beta in images:
            reciprocal = pow(beta, -1, p)
            for da, a, alpha in images:
                if da < db or (equal and da != db):
                    continue
                tests += 1
                exponent = roots.get(alpha * reciprocal % p)
                if exponent is None or exponent % 4 != parity:
                    continue
                if square(xgcd(a, b)[0]) != 1:
                    continue
                option = (da, db, a, b, pi, exponent)
                if best is None or option < best:
                    best = option
    assert best is not None
    return (*best[2:], tests)


def digits_of_pi(pi, a, b, tail):
    digits = []
    while square(pi) > tail**2:
        q, r = nearest(pi, a)
        new = mul(b, q)
        assert square(new) < square(pi)
        digits.append(r)
        pi = new
    return digits + [pi] if pi != ZERO else digits


def powers(a, degree):
    result = [ONE]
    for _ in range(degree):
        result.append(mul(a, result[-1]))
    return result


def closing_coefficients(modulus_digits, a, b, pi):
    degree = len(modulus_digits) - 1
    as_, bs = powers(a, degree), powers(b, degree)
    gauss = [mul(as_[r], bs[degree-r]) for r in range(degree + 1)]
    weights = []
    for lag in range(1, degree + 1):
        value = ZERO
        for r in range(degree - lag + 1):
            value = add(value, mul(gauss[r], modulus_digits[r + lag]))
        weights.append(value)
    return bs[-1], mul(bs[-1], pi), weights


def minimum(p, n, cap, a, b, pi, exponent, state_cap=500_000):
    m = n // 2
    na, nb = square(a), square(b)
    ratio_up = sqrt_upper(na, nb, 128)
    quotient_radius = ceiling(
        ceiling_sqrt(cap) * sum(ratio_up**j for j in range(m)) / isqrt(p)
    )
    J = m - 1
    move_size = sqrt_upper(nb, 2, 4 * na)
    if na > nb:
        contraction = sqrt_upper(nb, na, 4 * na)
        assert contraction < 1
        tail = ceiling(1 + move_size / (1 - contraction))
        while na**J < quotient_radius**2 * nb**J:
            J += 1
        pi_digits = digits_of_pi(pi, a, b, tail)
    else:
        tail = ceiling(quotient_radius + J * move_size)
        pi_digits = [pi]
    d = len(pi_digits) - 1
    b_power, divisor, close_weights = closing_coefficients(pi_digits, a, b, pi)
    unit, inverse, _ = xgcd(pi_digits[0], a)
    assert square(unit) == 1
    inverse = mul(inverse, conj(unit))

    left_cap, right_cap = (cap - 1)//2, cap//2
    slots = [(physical_slot(j, exponent, n), physical_slot(j+m, exponent, n))
             for j in range(m)]
    choices = disk(cap)
    states = {(ZERO, (), 0, 0): (0, ())}
    peak = 1
    trials = 0
    for j in range(J + 1):
        nxt = {}
        local = choices if j < m else [ZERO]
        if j == 0:
            local = [z for z in local if z != ZERO]
        for (carry, old, left, right), (spent, prefix) in states.items():
            tap = ZERO
            coefficients = close_weights if j == J else pi_digits[1:]
            for coef, digit in zip(coefficients, reversed(old)):
                tap = add(tap, mul(coef, digit))
            base = mul(b, carry)
            for f in local:
                trials += 1
                cost = spent + square(f)
                if cost > cap:
                    continue
                l, r = left, right
                if j < m:
                    for (i, _), digit in zip(slots[j], f):
                        l += digit * digit if 0 < i < m else 0
                        r += digit * digit if i > m else 0
                if l > left_cap or r > right_cap:
                    continue
                transcript = prefix + ((f,) if j < m else ())
                if j == J:
                    needed = sub(mul(b_power, add(base, f)), tap)
                    k = divide(needed, divisor)
                    if k is None or square(k) > tail**2:
                        continue
                    state = (ZERO, (), l, r)
                else:
                    needed = sub(add(base, f), tap)
                    k = nearest(mul(inverse, needed), a)[1]
                    out = divide(sub(needed, mul(pi_digits[0], k)), a)
                    assert out is not None
                    updated = (old + (k,))[-d:] if d else ()
                    state = (out, updated, l, r)
                if state not in nxt or cost < nxt[state][0]:
                    nxt[state] = (cost, transcript)
                    if len(nxt) > state_cap:
                        return None, len(nxt), trials, J, tail, pi_digits
        states = nxt
        peak = max(peak, len(states))

    if not states:
        return None, peak, trials, J, tail, pi_digits
    cost, packets = min(states.values())
    word = [0] * n
    for f, pair in zip(packets, slots):
        for (i, sign), digit in zip(pair, f):
            word[i] = sign * digit
    assert energy(word) == cost and (word[0] or word[m])
    return word, peak, trials, J, tail, pi_digits


def run(n, p, root, limit, expected, equal=False):
    row = [pow(root, j, p) for j in range(n)]
    cap = min(energy(v) for v in native_rows(p, row))
    a, b, pi, exponent, probes = prime_ratio(p, root, n, limit, equal)
    assert square(b) > 1
    word, peak, attempts, J, tail, depth = minimum(p, n, cap, a, b, pi, exponent)
    assert word and energy(word) == expected and sum(x * h for x,h in zip(word,row)) % p == 0
    audit = [energy(f) for f in brute_words(n, expected)
             if any(f) and sum(x*h for x,h in zip(f,row)) % p == 0]
    assert min(audit) == expected
    print(f"n{n}/p{p}: base {a}/{b}, inputs {probes} pair probes, cap {cap}, exact min {expected}")
    print(f"fixed quotient depth {J}, terminal radius {tail}, stencil {depth}, peak {peak:,}, trials {attempts:,}")


if __name__ == "__main__":
    run(8, 113, 35, 5, 5)
    run(16, 1153, 194, 25, 4)
    run(8, 1777, 446, 25, 9)
    run(8, 17, 3, 5, 3, equal=True)
    run(32, 5953, 2840, 13, 4)
