"""Exact replay of an integral tight-frame completion over Z[X]/(X^n+1).

Run with python3 experiments/separated_symmetric_embedding.py.
All field and distance computations use only standard-library integer arithmetic.
"""

import json
from fractions import Fraction
from itertools import combinations, product
from math import isqrt


def conjugate(x):
    return (x[0],) + tuple(-v for v in reversed(x[1:]))


def multiply(x, y):
    n = len(x)
    z = [0] * n
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                wraps, k = divmod(i + j, n)
                z[k] += -a * b if wraps else a * b
    return tuple(z)


def linear_combination(products, n):
    result = [0] * n
    for left, right in products:
        if any(left) and any(right):
            for i, value in enumerate(multiply(left, right)):
                result[i] += value
    return tuple(result)


def matvec(rows, x):
    return tuple(linear_combination(zip(row, x), len(x[0])) for row in rows)


def adjoint(rows):
    return tuple(tuple(conjugate(x) for x in col) for col in zip(*rows))


def gram(rows):
    columns = tuple(zip(*rows))
    return [[linear_combination(zip(left, right), len(right[0])) for right in columns]
            for left in adjoint(rows)]


def norm2(x):
    return sum(v * v for entry in x for v in entry)


def scaled(x, factor):
    return tuple(tuple(factor * v for v in entry) for entry in x)


def combine(x, y, first=1, second=1):
    return tuple(tuple(first * a + second * b for a, b in zip(u, v)) for u, v in zip(x, y))


def nearest(numerator, denominator):
    """Round numerator/denominator, with upward ties for either sign."""
    return (2 * numerator + denominator) // (2 * denominator)


def fractional_rows(check, modulus):
    """Return the Q-scaled fractional frame rows for one modular check."""
    n, r = len(check[0]), len(check)
    mandatory = (modulus - 1).bit_length()
    multipliers = [1 << i for i in range(mandatory)]
    deficit = -sum(k * k for k in multipliers) % (modulus * modulus)
    power = 1
    while deficit:
        deficit, digit = divmod(deficit, 4)
        multipliers.extend([power] * digit)
        power *= 2
    assert sum(k * k for k in multipliers) % (modulus * modulus) == 0

    whole = [[[nearest(k * a, modulus) for a in entry] for entry in check]
             for k in multipliers]
    for col in range(r):
        for j in range(n):
            correction = -sum(k * z[col][j] for k, z in zip(multipliers, whole)) % modulus
            for i in range(mandatory):
                whole[i][col][j] += (correction >> i) & 1
            assert sum(k * z[col][j] for k, z in zip(multipliers, whole)) % modulus == 0
    result = []
    for k, z in zip(multipliers, whole):
        row = tuple(tuple(k * a - modulus * b for a, b in zip(entry, whole_entry))
                    for entry, whole_entry in zip(check, z))
        assert all(2 * abs(v) <= 3 * modulus for entry in row for v in entry)
        result.append(row)
    return result, mandatory


def make_frame(checks, modulus):
    """Construct C=QB, with C†C=(Qh)^2 I, and identify the mandatory rows."""
    r, n = len(checks[0]), len(checks[0][0])
    zero = (0,) * n
    rows = []
    mandatory = []
    for check in checks:
        check_rows, count = fractional_rows(check, modulus)
        mandatory.extend(range(len(rows), len(rows) + count))
        rows.extend(check_rows)
    fractional_count = len(rows)
    g = gram(rows)
    for row in g:
        for j, entry in enumerate(row):
            assert all(v % (modulus * modulus) == 0 for v in entry)
            row[j] = tuple(v // (modulus * modulus) for v in entry)
    diagonal = [g[i][i][0] for i in range(r)]

    def add_rows(terms, copies):
        row = [[0] * n for _ in range(r)]
        for col, j, coefficient in terms:
            row[col][j] += modulus * coefficient
        rows.extend([tuple(map(tuple, row))] * copies)

    for i in range(r):
        for j, coefficient in enumerate(g[i][i][1 : n // 2], 1):
            if coefficient:
                sign = -1 if coefficient > 0 else 1
                add_rows(((i, 0, 1), (i, j, sign)), abs(coefficient))
                diagonal[i] += 2 * abs(coefficient)
        for k in range(i + 1, r):
            for j, coefficient in enumerate(g[i][k]):
                if coefficient:
                    sign = -1 if coefficient > 0 else 1
                    add_rows(((i, 0, 1), (k, j, sign)), abs(coefficient))
                    diagonal[i] += abs(coefficient)
                    diagonal[k] += abs(coefficient)
    h = isqrt(max(diagonal)) + 1
    if h % 2 == 0:
        h += 1
    identities = []
    for i, value in enumerate(diagonal):
        identities.append(len(rows))
        add_rows(((i, 0, 1),), h * h - value)
    target = ((h * modulus) ** 2,) + zero[1:]
    assert gram(rows) == [[target if i == k else zero for k in range(r)] for i in range(r)]
    return rows, mandatory, identities, fractional_count, h


def check_case(name, checks, modulus, exhaustive_pairs):
    r, n = len(checks[0]), len(checks[0][0])
    rows, mandatory, identities, fractional_count, h = make_frame(checks, modulus)
    transposed = adjoint(rows)
    H = h * modulus
    zero = (0,) * n
    minimum_positive = None
    distance_tests = 0

    def verify_distance(length_squared, projected_numerator):
        # P_W = C C† / H² on the column space W of B.
        nonlocal minimum_positive, distance_tests
        residual = H * H * length_squared - projected_numerator
        assert residual >= 0
        distance_tests += 1
        if residual:
            assert 16 * (h + 1) ** 2 * residual >= H * H
            if minimum_positive is None or residual < minimum_positive:
                minimum_positive = residual
        return residual

    def test_input(x):
        evaluations = matvec(checks, x)
        valid = all(v % modulus == 0 for entry in evaluations for v in entry)
        cx = matvec(rows, x)
        assert valid == all(v % modulus == 0 for entry in cx for v in entry)
        if not valid:
            separation = max(min(v % modulus, (-v) % modulus)
                             for i in mandatory for v in cx[i])
            assert 4 * separation >= modulus
        # The nearest ambient integer word is a targeted near-axis test.
        w = tuple(tuple(nearest(v, modulus) for v in entry) for entry in cx)
        assert tuple(w[i] for i in identities) == x
        residual = verify_distance(norm2(w), norm2(matvec(transposed, w)))
        assert (residual == 0) == valid
        return valid

    def unpack(values):
        return tuple(tuple(values[i * n : (i + 1) * n]) for i in range(r))

    inputs = [unpack(values) for values in product((-1, 0, 1), repeat=r * n)]
    for col in range(r):
        values = [0] * (r * n)
        values[col * n] = modulus
        inputs.append(unpack(values))
        values[col * n] += 1
        inputs.append(unpack(values))
    if r == 2 and len(checks) == 1:
        # The nonconstant syzygy is an actual kernel vector.
        inputs.append((checks[0][1], tuple(-v for v in checks[0][0])))
    valid_inputs = sum(test_input(x) for x in inputs)
    assert 0 < valid_inputs < len(inputs)

    # Enumerate every signed coefficient unit, using sign symmetry. Optionally
    # enumerate the entire squared-norm-two shell, up to overall sign.
    columns = []
    for row in rows:
        for shift in range(n):
            monomial = tuple(int(i == shift) for i in range(n))
            column = tuple(v for entry in row for v in multiply(conjugate(entry), monomial))
            verify_distance(1, sum(v * v for v in column))
            columns.append(column)
    pair_tests = 0
    if exhaustive_pairs:
        for u, v in combinations(columns, 2):
            for sign in (-1, 1):
                verify_distance(2, sum((a + sign * b) ** 2 for a, b in zip(u, v)))
                pair_tests += 1

    def dilation_numerator(x, y):
        # The two blocks of H² U(x,y).
        cy = matvec(transposed, y)
        top = scaled(cy, H)
        bottom = combine(matvec(rows, x), y, H, H * H)
        return top, combine(bottom, matvec(rows, cy), 1, -1)

    y = tuple(((1,) + zero[1:]) if i in (0, len(rows) - 1) else zero for i in range(len(rows)))
    x = inputs[0]
    top, bottom = dilation_numerator(x, y)
    assert dilation_numerator(top, bottom) == (scaled(x, H**4), scaled(y, H**4))
    # h Q² clears the transverse column denominators of h U. The original
    # check therefore decides E2 membership for every tested E1 point.
    tail = scaled(y, h * modulus * modulus)
    for x in (inputs[0], inputs[-2], inputs[-1], (zero,) * r):
        top, bottom = dilation_numerator(x, tail)
        inside = all(h * v % (H * H) == 0 for entry in top + bottom for v in entry)
        assert inside == all(v % modulus == 0 for entry in matvec(checks, x) for v in entry)
    assert minimum_positive is not None
    return {
        "case": name, "degree": n, "rank": r, "modulus_bits": modulus.bit_length(),
        "fractional_frame_rows": fractional_count, "total_frame_rows": len(rows), "h": h,
        "input_words_checked": len(inputs), "kernel_words": valid_inputs,
        "signed_unit_pairs_checked_up_to_global_sign": pair_tests,
        "exact_projection_distance_tests": distance_tests,
        "smallest_positive_squared_distance_tested": str(Fraction(minimum_positive, H * H)),
        "certified_squared_gap": str(Fraction(1, 16 * (h + 1) ** 2)),
    }


def main():
    cases = (
        ("rank_two_odd_composite", (((3, 2), (1, -4)),), 15, True),
        ("dyadic_two_checks", (((1, -3, 2, 1),), ((2, 1, -1, 0),)), 8, True),
        ("long_odd_modulus", (((1, 0),),), (1 << 96) + 17, False),
    )
    print(json.dumps([check_case(*case) for case in cases], indent=2))


if __name__ == "__main__":
    main()
