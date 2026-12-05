"""Optimize the fixed pair of native pivots in an acquired Gaussian radix."""

from collections import defaultdict
from math import gcd, isqrt

from congruence_dither_anchors import energy, native_rows
from joint_raw_target import brute_words

ZERO = (0, 0)
ONE = (1, 0)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def conj(a):
    return a[0], -a[1]


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def square(a):
    return a[0] * a[0] + a[1] * a[1]


def ceiling_sqrt(q):
    v = isqrt(q)
    return v + int(v * v != q)


def divide(z, b):
    x, y = mul(z, conj(b))
    d = square(b)
    u, a = divmod(x, d)
    v, c = divmod(y, d)
    return (u, v) if a == c == 0 else None


def nearest(z, b):
    x, y = mul(z, conj(b))
    d = square(b)
    q = ((2 * x + d) // (2 * d), (2 * y + d) // (2 * d))
    return q, sub(z, mul(q, b))


def xgcd(a, b):
    x, u = ONE, ZERO
    y, v = ZERO, ONE
    while b != ZERO:
        q, r = nearest(a, b)
        a, b = b, r
        x, u = u, sub(x, mul(q, u))
        y, v = v, sub(y, mul(q, v))
    return a, x, y


def disk(radius_square):
    return [
        (x, y)
        for x in range(-isqrt(radius_square), isqrt(radius_square) + 1)
        for y in range(-isqrt(radius_square - x * x), isqrt(radius_square - x * x) + 1)
    ]


def prime_radix(p, omega, n, bound):
    roots = {pow(omega, k, p): k for k in range(1, 2 * n, 2)}
    candidates = []
    for parity in (1, 3):
        image_i = pow(omega, parity * (n // 2), p)
        pi, _, _ = xgcd((p, 0), (-image_i, 1))
        assert square(pi) == p and (pi[0] + image_i * pi[1]) % p == 0
        for a in disk(bound):
            if not 1 < square(a) < p:
                continue
            root = (a[0] + image_i * a[1]) % p
            if root in roots and roots[root] % 4 == parity:
                candidates.append((square(a), abs(a[1]), a, pi, roots[root]))
    assert candidates, "No Gaussian radix in the input budget"
    _, _, radix, prime, exponent = min(candidates)
    return radix, prime, exponent


def modulus_expansion(pi, radix):
    digits = []
    while square(pi) > 16:
        new, d = nearest(pi, radix)
        assert square(new) < square(pi)
        digits.append(d)
        pi = new
    return digits + [pi] if pi != ZERO else digits


def physical_slot(index, exponent, n):
    j = exponent * index % (2 * n)
    return j % n, (1 if j < n else -1)


def minimum(p, n, cap, radix, pi, exponent, state_cap=2_000_000):
    m = n // 2
    r = ceiling_sqrt(square(radix))
    bound_eval = ceiling_sqrt(cap) * sum(r**i for i in range(m))
    bound_quotient = (bound_eval + isqrt(p) - 1) // isqrt(p)
    last = 0
    while square(radix) ** last < bound_quotient**2:
        last += 1
    quotient_length = last + 1
    pi_digits = modulus_expansion(pi, radix)
    high = len(pi_digits) - 1
    depth = max(m, quotient_length + high)
    g, inverse, _ = xgcd(pi_digits[0], radix)
    assert square(g) == 1
    inverse = mul(inverse, conj(g))
    final_options = defaultdict(list)
    for k in disk(16):
        final_options[nearest(k, radix)[1]].append(k)

    alpha, beta = (cap - 1) // 2, cap // 2
    physical = [
        (physical_slot(i, exponent, n), physical_slot(i + m, exponent, n))
        for i in range(m)
    ]
    choices = disk(cap)
    states = {(ZERO, (), 0, 0): (0, ())}
    live = []
    peak = 1
    trials = 0
    for j in range(depth):
        current = live + ([j] if j < quotient_length else [])
        following = [i for i in current if i + high > j]
        following_slots = [current.index(i) for i in following]
        old_taps = [
            (live.index(j - i), d)
            for i, d in enumerate(pi_digits[1:], 1)
            if d != ZERO and j - i in live
        ]
        accepted = (
            (choices if j else [f for f in choices if f != ZERO]) if j < m else [ZERO]
        )
        nxt = {}
        for (carry, past, left, right), (spent, prefix) in states.items():
            product_old = ZERO
            for i, d in old_taps:
                product_old = add(product_old, mul(d, past[i]))
            translated = sub(carry, product_old)
            for f in accepted:
                trials += 1
                cost = spent + square(f)
                if cost > cap:
                    continue
                next_left, next_right = left, right
                if j < m:
                    for (i, _), digit in zip(physical[j], f):
                        if 0 < i < m:
                            next_left += digit * digit
                        elif i > m:
                            next_right += digit * digit
                if next_left > alpha or next_right > beta:
                    continue
                need = add(translated, f)
                if j < quotient_length:
                    rem = nearest(mul(inverse, need), radix)[1]
                    ks = [rem] if j < last else final_options[rem]
                else:
                    ks = [None]
                for k in ks:
                    residual = (
                        sub(need, mul(pi_digits[0], k)) if k is not None else need
                    )
                    out = divide(residual, radix)
                    if out is None or (j == depth - 1 and out != ZERO):
                        continue
                    values = past + ((k,) if k is not None else ())
                    state = (
                        out,
                        tuple(values[i] for i in following_slots),
                        next_left,
                        next_right,
                    )
                    if state not in nxt or cost < nxt[state][0]:
                        nxt[state] = (cost, prefix + ((f,) if j < m else ()))
        states, live = nxt, following
        peak = max(peak, len(states))
        if peak > state_cap:
            return None, peak, trials, bound_quotient, pi_digits

    if not states:
        return None, peak, trials, bound_quotient, pi_digits
    cost, packets = min(states.values())
    word = [0] * n
    for f, pair in zip(packets, physical):
        for (i, sign), digit in zip(pair, f):
            word[i] = sign * digit
    assert energy(word) == cost and (word[0] or word[m])
    return word, peak, trials, bound_quotient, pi_digits


def run(n, p, root, expected):
    row = [pow(root, i, p) for i in range(n)]
    cap = min(energy(v) for v in native_rows(p, row))
    radix, pi, exponent = prime_radix(p, root, n, 64)
    word, peak, trials, bound, stencil = minimum(p, n, cap, radix, pi, exponent)
    assert (
        word
        and energy(word) == expected
        and sum(x * y for x, y in zip(word, row)) % p == 0
    )
    audit = [
        energy(f)
        for f in brute_words(n, expected)
        if any(f) and sum(x * y for x, y in zip(f, row)) % p == 0
    ]
    assert min(audit) == expected
    scalar = min(pow(root, k, p) for k in range(1, 2 * n, 2))
    if p == 1153:
        orbit = {pow(root, k, p) for k in range(1, 2 * n, 2)}
        assert all(
            a * pow(b, -1, p) % p not in orbit
            for a in range(2, 9)
            for b in range(1, a)
            if gcd(a, b) == 1
        )
    print(
        f"n{n}/p{p}: cap {cap}, minimum {expected}, Gaussian base {radix}, scalar primitive {scalar}"
    )
    print(
        f"Gaussian quotient radius bound {bound:,}, peak {peak:,}, trials {trials:,}, stencil {stencil}"
    )


if __name__ == "__main__":
    run(8, 17, 3, 3)
    run(8, 337, 191, 6)
    run(16, 1153, 194, 4)
