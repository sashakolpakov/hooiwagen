"""Learn a monotone tilt and list a sparse match using cumulative counts."""

from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import pairwise
from math import isqrt

BITS = 36
SIZE = 1 << BITS
KEEP_BITS = 10
RELATIVE = Fraction(9, 8)
TOLERANCE = Fraction(1, 16)
COMMON = SIZE, 3 * SIZE


def translate(table, offset):
    return tuple((key + offset, value) for key, value in table)


def trim_sum(*tables):
    """Sum cumulative tables, retaining an integral truncated mantissa."""
    events = defaultdict(int)
    for table in tables:
        previous = 0
        for key, value in table:
            events[key] += value - previous
            previous = value
    out = []
    count = rounded = 0
    for key, increment in sorted(events.items()):
        count += increment
        shift = max(0, count.bit_length() - KEEP_BITS)
        value = (count >> shift) << shift
        if value != rounded:
            out.append((key, value))
            rounded = value
    return tuple(out)


@cache
def bits_table(bits):
    if not bits:
        return ((0, 1),)
    smaller = bits_table(bits - 1)
    return trim_sum(smaller, translate(smaller, 1 << (bits - 1)))


@cache
def child_table(side, prefix):
    """Return a left upper-tail or right lower-tail table after physical pins."""
    sign = -1 if side == 0 else 1
    offset = 0 if side == 0 else 3 * SIZE + 1
    if not prefix:
        return trim_sum(
            child_table(side, (0,)),
            *((((sign * key, 1),)) for key in COMMON),
        )
    tag, *digits = prefix
    if tag:
        return () if any(digits) else ((sign * COMMON[tag - 1], 1),)
    remaining = BITS - len(digits)
    for i, digit in enumerate(digits, 1):
        offset += digit << (BITS - i)
    if sign < 0:
        offset = -offset - (1 << remaining) + 1
    return translate(bits_table(remaining), offset)


def pseudo_atoms(side, prefix=()):
    output = {}
    previous = 0
    for key, value in child_table(side, prefix):
        output[-key if side == 0 else key] = value - previous
        previous = value
    return output


def learn_tilt():
    left, right = pseudo_atoms(0), pseudo_atoms(1)
    keys = sorted(left.keys() | right.keys())
    clip = 4 * (SIZE + 2) / TOLERANCE
    ridge = TOLERANCE / (4 * len(keys) * clip)
    mass_left = {key: left.get(key, 0) + ridge for key in keys}
    mass_right = {key: right.get(key, 0) + ridge for key in keys}
    blocks = []
    for key in keys:
        blocks.append((key, mass_left[key], mass_right[key]))
        while len(blocks) > 1:
            first, second = blocks[-2:]
            if first[2] * second[1] <= second[2] * first[1]:
                break
            blocks[-2:] = [(first[0], first[1] + second[1], first[2] + second[2])]
    minimum = min(r / l for _, l, r in blocks)
    grid = 1
    while (Fraction(grid, 16)) ** 2 * minimum < 1:
        grid <<= 1
    breakpoints, weights = [], []
    for key, left_mass, right_mass in blocks:
        square = (right_mass / left_mass) * grid**2
        rounded = isqrt(square.numerator // square.denominator)
        if rounded**2 < square:
            rounded += 1
        weight = Fraction(rounded, grid)
        if not weights or weights[-1] != weight:
            breakpoints.append(key)
            weights.append(weight)
    return breakpoints, weights


def weight_at(tilt, key):
    keys, weights = tilt
    return weights[max(0, bisect_right(keys, key) - 1)]


def partition(tilt, side, prefix):
    total = 0
    for key, count in pseudo_atoms(side, prefix).items():
        weight = weight_at(tilt, key)
        total += count * (weight if side == 0 else 1 / weight)
    return total


def exact_audit(tilt, side):
    start = 0 if side == 0 else 3 * SIZE + 1
    stop = start + SIZE
    cuts = [start, *(key for key in tilt[0] if start < key < stop), stop]
    records = [(a, b - a) for a, b in pairwise(cuts)]
    records.extend((key, 1) for key in COMMON)
    return sum(
        count * (w if side == 0 else 1 / w)
        for key, count in records
        for w in (weight_at(tilt, key),)
    )


def physical_key(side, word):
    tag, *digits = word
    if tag:
        return COMMON[tag - 1]
    offset = 0 if side == 0 else 3 * SIZE + 1
    return offset + sum(digit << (BITS - i) for i, digit in enumerate(digits, 1))


def list_matches(tilt):
    states = [((), ())]
    calls = 0
    for side in (0, 1):
        for _ in range(BITS + 1):
            following = []
            for pair in states:
                for digit in range(2 if pair[side] else 3):
                    prefix = (*pair[side], digit)
                    new = (prefix, pair[1]) if side == 0 else (pair[0], prefix)
                    calls += 1
                    upper = (
                        RELATIVE**2
                        * partition(tilt, 0, new[0])
                        * partition(tilt, 1, new[1])
                    )
                    if upper >= 1:
                        following.append(new)
            states = following
    accepted = [(a, b) for a, b in states if physical_key(0, a) == physical_key(1, b)]
    assert all(a[0] == b[0] in (1, 2) and not any(a[1:] + b[1:]) for a, b in accepted)
    assert {a[0] for a, _ in accepted} == {1, 2}
    return len(accepted), len(states), calls


def main():
    assert (1 - Fraction(1, 1 << (KEEP_BITS - 1))) ** (BITS + 2) >= 1 / RELATIVE
    tilt = learn_tilt()
    true_product = exact_audit(tilt, 0) * exact_audit(tilt, 1)
    assert 4 <= true_product < 5
    matches, leaves, calls = list_matches(tilt)
    print(f"{SIZE} exclusive records per side; learnt {len(tilt[0])} monotone steps")
    print(f"true weighted product {float(true_product):.6f}; {matches} exact matches")
    print(
        f"physical prefix probes: {calls}; original equality checked at {leaves} leaves"
    )


if __name__ == "__main__":
    main()
