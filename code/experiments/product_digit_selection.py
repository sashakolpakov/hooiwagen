"""Exact checks of product and factor digit prices over F3 and F9."""

from collections import Counter, defaultdict
from random import Random

from unramified_kloosterman import (
    elements,
    field_kloosterman,
    hensel_roots,
    inverse,
    mul,
    ord3,
    reduce_terms,
    scale,
)


def add(x, y, modulus):
    return (x[0] + y[0]) % modulus, (x[1] + y[1]) % modulus


def phase(x, degree, modulus):
    return degree * x[0] % modulus


def function_at(x, a, c, modulus):
    return add(mul(a, x, modulus), mul(c, inverse(x, modulus), modulus), modulus)


def check_product_base(degree):
    units = [z for z in elements(degree, 3) if z != (0, 0)]
    q = 3**degree
    rows = []
    for c in units:
        row = []
        for h in units:
            counts = field_kloosterman(degree, (1, 0), mul(c, h, 3))
            assert counts[1] == counts[2]
            row.append(counts[0] - counts[1])
        assert sum(row) == 1
        rows.append(row)
    for i, left in enumerate(rows):
        for j, right in enumerate(rows):
            expected = q * (q - 1) - 1 if i == j else -q - 1
            assert sum(x * y for x, y in zip(left, right)) == expected
    return len(rows) ** 2


def price_digit(degree, r, j, a, c, parent, z, roots):
    modulus = 3**r
    q = 3**degree
    p_j = 3**j
    count = q ** (r - j - 1)
    value = function_at(parent, a, c, modulus)
    base_phase = phase(value, degree, modulus)
    inv = inverse(parent, modulus)
    inv2 = mul(inv, inv, modulus)
    linear = add(a, scale(-1, mul(c, inv2, modulus), modulus), modulus)
    quadratic = mul(c, mul(inv, inv2, modulus), modulus)
    if r <= 2 * j + 1:
        need = r - j - 1
        if ord3(linear, r) < need:
            return Counter()
        normalized = tuple(x // 3**need for x in linear)
        digit_reading = mul(normalized, z, 3)
        if r == 2 * j + 1:
            digit_reading = add(digit_reading, mul(quadratic, mul(z, z, 3), 3), 3)
        exponent = (
            base_phase + modulus // 3 * phase(digit_reading, degree, 3)
        ) % modulus
        return Counter({exponent: count})

    child = add(parent, scale(p_j, z, 3 * p_j), 3 * p_j)
    answer = Counter()
    for root in roots:
        if scale(1, root, 3 * p_j) != child:
            continue
        center = phase(scale(2, mul(a, root, modulus), modulus), degree, modulus)
        scale_count = q ** (r // 2)
        if r % 2 == 0:
            answer[center] += scale_count
        else:
            coeff = mul(a, inverse(root, 3), 3)
            for digit in elements(degree, 3):
                shift = phase(mul(coeff, mul(digit, digit, 3), 3), degree, 3)
                answer[(center + modulus // 3 * shift) % modulus] += scale_count
    return answer


def check_factor_digits(degree, r, rng):
    modulus = 3**r
    ring = list(elements(degree, modulus))
    units = [x for x in ring if ord3(x, r) == 0]
    checks = 0
    for case in range(6):
        a = rng.choice(units)
        if case == 0:
            a = scale(3, a, modulus)
            c = rng.choice(units)
        elif case == 1:
            c = scale(3, rng.choice(ring), modulus)
        elif case % 2:
            root = rng.choice(units)
            c = mul(a, mul(root, root, modulus), modulus)
        else:
            c = rng.choice(units)
        roots = hensel_roots(degree, r, a, c) if ord3(a, r) == ord3(c, r) == 0 else []
        prices = [
            (u, phase(function_at(u, a, c, modulus), degree, modulus)) for u in units
        ]
        for j in range(1, r):
            p_j = 3**j
            # Include every first-digit parent and representative deeper prefixes.
            parents = sorted({scale(1, u, p_j) for u in units})
            if len(parents) > 20:
                parents = sorted(
                    set(rng.sample(parents, 20))
                    | {scale(1, root, p_j) for root in roots}
                )
            counts = defaultdict(Counter)
            for u, exponent in prices:
                counts[scale(1, u, 3 * p_j)][exponent] += 1
            for parent in parents:
                for z in elements(degree, 3):
                    predicted = price_digit(degree, r, j, a, c, parent, z, roots)
                    child = add(parent, scale(p_j, z, 3 * p_j), 3 * p_j)
                    assert reduce_terms(predicted, r) == reduce_terms(counts[child], r)
                    checks += 1
    return checks


def field_character(x, degree):
    if x == (0, 0):
        return 0
    norm = x[0] if degree == 1 else x[0] ** 2 + x[1] ** 2
    return 1 if norm % 3 == 1 else -1


def check_shifted_transforms(degree):
    field = list(elements(degree, 3))
    units = field[1:]
    q = 3**degree
    curves = {}
    for c in units:
        row = {(0, 0): -1}
        for y in units:
            terms = field_kloosterman(degree, (1, 0), mul(c, mul(y, y, 3), 3))
            row[y] = terms[0] - terms[1]
        curves[c] = row
    checks = 0
    for c in units:
        for s in field:
            gauss = Counter()
            actual = Counter()
            cubic_sum = 0
            for y in units:
                gauss[phase(y, degree, 3)] += field_character(y, degree)
                char = phase(scale(-1, mul(s, y, 3), 3), degree, 3)
                actual[char] += curves[c][y] * field_character(y, degree)
                expr = add(add(y, mul(c, inverse(y, 3), 3), 3), scale(-1, s, 3), 3)
                cubic_sum += field_character(expr, degree)
            expected = {key: val * cubic_sum for key, val in gauss.items()}
            assert reduce_terms(actual, 1) == reduce_terms(expected, 1)
            checks += 1
            for d in units:
                actual = Counter()
                quartic_sum = 0
                for y in field:
                    char = phase(scale(-1, mul(s, y, 3), 3), degree, 3)
                    actual[char] += curves[c][y] * curves[d][y]
                    z = add(y, scale(-1, s, 3), 3)
                    v1 = add(mul(y, y, 3), scale(-4, c, 3), 3)
                    v2 = add(mul(z, z, 3), scale(-4, d, 3), 3)
                    quartic_sum += field_character(mul(v1, v2, 3), degree)
                assert reduce_terms(actual, 1) == reduce_terms({0: q * quartic_sum}, 1)
                checks += 1
    return checks


def check_blind_affine_window():
    # GR(3^3,2): high imaginary coordinate fixed; real coordinate is free.
    degree, t, modulus, q = 2, 3, 27, 9
    h = (1, 1)
    units = [x for x in elements(degree, modulus) if ord3(x, t) == 0]
    records = [(u, inverse(u, modulus)) for u in units]
    checks = 0
    for imag in (3, 5):
        for a, b in (
            ((9, 0), (9, 9)),
            ((3, 3), (3, 0)),
            ((1, 1), (1, 0)),
            ((0, 1), (0, 1)),
            ((1, 0), (1, 1)),
            ((0, 0), (0, 0)),
        ):
            s = min(ord3(a, t), ord3(b, t))
            r = t - s
            base_mod = 3**r
            ar = tuple(x // 3**s for x in a)
            br = tuple(x // 3**s for x in b)
            cr = mul(br, h, base_mod)
            roots = []
            if r >= 2 and ord3(ar, r) == ord3(cr, r) == 0:
                roots = hensel_roots(degree, r, ar, cr)
            for digit in range(3):
                w0 = (digit, imag)
                if ord3(w0, t):
                    continue
                literal = Counter()
                for real in range(digit, modulus, 3):
                    w = (real, imag)
                    prod = mul(h, mul(w, w, modulus), modulus)
                    for u, inv in records:
                        raw = add(
                            mul(a, u, modulus),
                            mul(b, mul(prod, inv, modulus), modulus),
                            modulus,
                        )
                        literal[phase(raw, degree, modulus)] += 1

                predicted = Counter()
                fiber_size = modulus // 3
                if r == 0:
                    predicted[0] = fiber_size * len(units)
                elif r == 1:
                    kw = field_kloosterman(degree, mul(ar, w0, 3), mul(cr, w0, 3))
                    predicted.update(
                        {key * 3**s: val * q**s * fiber_size for key, val in kw.items()}
                    )
                else:
                    for root in roots:
                        frequency = scale(2, mul(ar, root, base_mod), base_mod)
                        if 3 * phase(frequency, degree, base_mod) % base_mod:
                            continue
                        exponent = 3**s * phase(
                            mul(w0, frequency, base_mod), degree, base_mod
                        )
                        amplitude = fiber_size * q ** (s + r // 2)
                        if r % 2:
                            gauss_coeff = mul(w0, mul(ar, inverse(root, 3), 3), 3)
                            amplitude *= 3 * field_character(gauss_coeff, degree)
                        predicted[exponent] += amplitude
                assert reduce_terms(literal, t) == reduce_terms(predicted, t)
                checks += 1
    return checks


def main():
    rng = Random(20261204)
    correlations = sum(check_product_base(f) for f in (1, 2))
    digits = sum(
        check_factor_digits(f, r, rng)
        for f, max_r in ((1, 6), (2, 4))
        for r in range(2, max_r + 1)
    )
    print(
        f"Passed {correlations} Kloosterman correlations and {digits} exact child prices."
    )
    transforms = sum(check_shifted_transforms(f) for f in (1, 2))
    windows = check_blind_affine_window()
    print(
        f"Passed {transforms} shifted field transforms and {windows} blind affine-window prices."
    )


if __name__ == "__main__":
    main()
