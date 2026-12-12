"""Price strict dyadic separator levels without storing the shared prefix."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import ceil, comb, floor, isqrt

from balanced_split_shell_count import integer_ball


def reduced_pair(a, b, period):
    common = period * min(a // period, b // period)
    return a - common, b - common


def chart(coefficients, cap, carry):
    p = (1 << len(coefficients)) + 1
    shared_shift = p.bit_length() + cap.bit_length() + 1
    radius = isqrt(cap)
    rows = []
    for i, coefficient in enumerate(coefficients):
        choices = []
        for digit in range(-radius, radius + 1):
            raw = coefficient * digit
            common = (digit + radius) << (shared_shift + (2 * radius).bit_length() * i)
            choices.append((max(raw, 0) + common, max(-raw, 0) + common, digit**2))
        rows.append(tuple(choices))
    fixed = max(-p * carry, 0), max(p * carry, 0)
    return rows, fixed, shared_shift


def bit_intervals(rows):
    result = []
    for choices in rows:
        union = 0
        for a, b, _ in choices:
            union |= a | b
        low = (union & -union).bit_length() - 1 if union else 0
        high = max(0, union.bit_length() - 1)
        result.append((low, high))
    return result


def bit_width(intervals):
    return max(
        sum(a <= bit <= b for a, b in intervals)
        for bit in range(1 + max(b for _, b in intervals))
    )


def add_translated(target, source, increment):
    if not increment:
        for j, value in enumerate(source):
            target[j] += value
        return
    powers = [1]
    for _ in source[1:]:
        powers.append(powers[-1] * increment)
    for j in range(len(target)):
        target[j] += sum(comb(j, k) * source[k] * powers[j - k] for k in range(j + 1))


def level_price(rows, fixed, cap, level, orientation, degree):
    period = 1 << (level + 1)
    rows = [tuple((*reduced_pair(a, b, period), q) for a, b, q in row) for row in rows]
    fixed = reduced_pair(*fixed, period)
    intervals = bit_intervals(rows)
    a_limit = fixed[0] + sum(max(row[0] for row in choices) for choices in rows)
    b_limit = fixed[1] + sum(max(row[1] for row in choices) for choices in rows)
    height = max(a_limit, b_limit, 1 << level).bit_length()
    zero = (0,) * (degree + 1)
    states = {(0, 0, 0, ()): (1, *zero[1:])}
    width = 0
    transitions = 0
    live = []
    for bit in range(height):
        entering = [i for i, (low, _) in enumerate(intervals) if low == bit]
        active = [*live, *entering]
        kept = [j for j, i in enumerate(active) if intervals[i][1] > bit]
        width = max(width, len(active))
        choices = list(product(*(range(len(rows[i])) for i in entering)))
        updated = defaultdict(lambda: [0] * (degree + 1))
        for (ca, cb, grade, old), moments in states.items():
            for added in choices:
                new_grade = grade + sum(rows[i][c][2] for i, c in zip(entering, added))
                if new_grade > cap:
                    continue
                all_choices = old + added
                a = ca + ((fixed[0] >> bit) & 1)
                b = cb + ((fixed[1] >> bit) & 1)
                for site, choice in zip(active, all_choices):
                    u, v, _ = rows[site][choice]
                    a += (u >> bit) & 1
                    b += (v >> bit) & 1
                a_bit = a & 1
                b_bit = b & 1
                diff = (a_bit - b_bit) * orientation
                if bit == level and diff != 1:
                    continue
                if bit > level and diff != 0:
                    continue
                transitions += 1
                increment = diff << bit
                key = a >> 1, b >> 1, new_grade, tuple(all_choices[j] for j in kept)
                add_translated(updated[key], moments, increment)
        live = [active[j] for j in kept]
        states = updated
    return (
        [tuple(states.get((0, 0, energy, ()), zero)) for energy in range(cap + 1)],
        width,
        transitions,
    )


def independent_audit(coefficients, p, cap, carries):
    foreign = defaultdict(lambda: [0, 0, 0])
    native = [0] * (cap + 1)
    grade_sizes = [0] * (cap + 1)
    for energy, word in integer_ball(len(coefficients), cap):
        grade_sizes[energy] += 1
        signed = [a * b for a, b in zip(coefficients, word)]
        raw = sum(signed)
        a = sum(max(s, 0) for s in signed)
        b = -sum(min(s, 0) for s in signed)
        if raw % p == 0:
            native[energy] += 1
        for k in carries:
            left, right = a + max(-p * k, 0), b + max(p * k, 0)
            if left == right:
                continue
            level = (left ^ right).bit_length() - 1
            orientation = 1 if left > right else -1
            delta = abs(left - right)
            result = foreign[k, level, orientation, energy]
            result[0] += 1
            result[1] += delta
            result[2] += delta**2
    return foreign, native, grade_sizes


def raw_moments(coefficients, cap, offset, degree):
    """Transfer unconditioned moments without using any separator mask."""
    states = [[0] * (degree + 1) for _ in range(cap + 1)]
    states[0] = [offset**j for j in range(degree + 1)]
    radius = isqrt(cap)
    for value in coefficients:
        updated = [[0] * (degree + 1) for _ in range(cap + 1)]
        for e, moments in enumerate(states):
            if not moments[0]:
                continue
            for digit in range(-radius, radius + 1):
                grade = e + digit**2
                if grade <= cap:
                    add_translated(updated[grade], moments, digit * value)
        states = updated
    return states


def equality_marker_numerator(moments):
    """Use 36 product_{r=1}^3 (1-y^2/r^2), evaluated by moments."""
    return 36 * moments[0] - 49 * moments[2] + 14 * moments[4] - moments[6]


def check_residual_width():
    """Recover an equality count despite full support at the fitting degree."""
    discrepancies = [0] * 37 + [8, 9, 10]
    m = [sum(y**k for y in discrepancies) for k in range(7)]
    det = m[4] * m[6] - m[5] ** 2
    assert det > 0
    linear = Fraction(m[5] * m[4] - m[6] * m[3], det)
    quadratic = Fraction(m[5] * m[3] - m[4] ** 2, det)
    coefficients = (1, linear, quadratic)
    upper, width = (
        sum(
            a * b * m[i + j + shift]
            for i, a in enumerate(coefficients)
            for j, b in enumerate(coefficients)
        )
        for shift in (0, 2)
    )
    assert 0 <= width < 1
    assert floor(upper) == ceil(upper - width) == 37
    print(f"degree-two residual width={width}, exact equality count=37")


def main():
    n, cap = 16, 5
    p, omega = (1 << n) + 1, 2
    coefficients = tuple(pow(omega, i, p) for i in range(n))
    quotient_cap = cap * max(coefficients) // p
    carries = range(-quotient_cap, quotient_cap + 1)
    audited, reference, grade_sizes = independent_audit(coefficients, p, cap, carries)
    grades = [0] * (cap + 1)
    threshold_grades = [0] * (cap + 1)
    width = original_width = transitions = largest_level = 0
    high_transitions = 0
    threshold = 2
    for carry in carries:
        rows, fixed, shared_shift = chart(coefficients, cap, carry)
        original_width = max(original_width, bit_width(bit_intervals(rows)))
        base_total = sum(max(0, max(coefficients) * isqrt(cap)) for _ in rows) + sum(
            fixed
        )
        assert base_total < 1 << shared_shift
        foreign_total = [0] * (cap + 1)
        residual_marker = [
            equality_marker_numerator(moments)
            for moments in raw_moments(coefficients, cap, -p * carry, degree=6)
        ]
        for level, orientation in product(range(shared_shift), (-1, 1)):
            high_level = level >= threshold
            priced, here, visited = level_price(
                rows, fixed, cap, level, orientation, degree=6 if high_level else 2
            )
            width = max(width, here)
            transitions += visited
            if high_level:
                high_transitions += visited
            for energy, record in enumerate(priced):
                assert record[:3] == tuple(audited[carry, level, orientation, energy])
                foreign_total[energy] += record[0]
                largest_level = max(largest_level, record[0])
                if high_level:
                    residual_marker[energy] -= equality_marker_numerator(record)
        for energy in range(cap + 1):
            grades[energy] += grade_sizes[energy] - foreign_total[energy]
            count, remainder = divmod(residual_marker[energy], 36)
            assert remainder == 0 and count >= 0
            threshold_grades[energy] += count
    assert grades == threshold_grades == reference == [1, 0, 0, 0, 0, 32]
    print(f"n={n}, p={p}, omega={omega}, carry arms={len(carries)}")
    print(f"live sites peak={original_width} before and {width} after reduction")
    print(f"largest grade-and-level shared-prefix class count={largest_level}")
    print(f"strict-level transitions={transitions}; native counts={grades}")
    print(f"levels {threshold} and above only: transitions={high_transitions}")
    check_residual_width()


if __name__ == "__main__":
    main()
