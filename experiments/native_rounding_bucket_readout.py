"""Recover one native rounding mask by signed counts from a paired digit transfer."""

from collections import defaultdict
from math import isqrt

from congruence_dither_anchors import SplitBall, dot, energy, native_rows, subtract
from midpoint_rounding_concentration import signed_rotations


def transfer(axis, guide, weights, prime, cap, grade, marks, lane_bits):
    lane_mask = (1 << lane_bits) - 1
    states = {(0, 0, 0, 0): 1}
    for i in axis:
        floor, ceiling = guide[i] // 2, (guide[i] + 1) // 2
        local = []
        for x in range(floor, ceiling + 1):
            mark = lane_bits * marks[i] if x > floor else 0
            for y in range(-isqrt(cap), isqrt(cap) + 1):
                local.append((x * x, y * y, (x - y) ** 2, weights[i] * (x - y), mark))
        following = defaultdict(int)
        for (a, b, e, residue), payload in states.items():
            count = payload & lane_mask
            for da, db, de, dr, mark in local:
                if a + da <= cap and b + db <= cap and e + de <= grade:
                    moved = payload + (count << mark) if mark else payload
                    following[a + da, b + db, e + de, (residue + dr) % prime] += moved
        states = following
    return states


def bucket_counts(guide, weights, prime, cap, grade):
    dimension = len(guide)
    # One lane per mark plus the unmarked count. No lane reaches the number of
    # digit pairs in the complete unrestricted product.
    lane_bits = dimension * (2 * (2 * isqrt(cap) + 1)).bit_length() + 1
    lane_mask = (1 << lane_bits) - 1
    marks = {i: j for j, i in enumerate((i for i, x in enumerate(guide) if x % 2), 1)}
    split = dimension // 2
    left = transfer(range(split), guide, weights, prime, cap, grade, marks, lane_bits)
    right = transfer(
        range(split, dimension), guide, weights, prime, cap, grade, marks, lane_bits
    )
    right_by_residue = defaultdict(list)
    for (a, b, e, r), payload in right.items():
        right_by_residue[r].append((a, b, e, payload))
    total = 0
    for (a, b, e, r), left_payload in left.items():
        left_count = left_payload & lane_mask
        for da, db, de, right_payload in right_by_residue.get(-r % prime, ()):
            if a + da <= cap and b + db <= cap and e + de == grade:
                right_count = right_payload & lane_mask
                total += right_count * left_payload + left_count * (
                    right_payload - right_count
                )
    count = total & lane_mask
    readings = {
        i: count - 2 * ((total >> (lane_bits * j)) & lane_mask)
        for i, j in marks.items()
    }
    return count, readings, len(left), len(right)


def main():
    dimension, prime, root = 16, 4166689, 3129791
    weights = tuple(pow(root, i, prime) for i in range(dimension))
    rows = native_rows(prime, weights)
    incumbent = min(map(energy, rows))
    grade, cap = incumbent - 1, incumbent // 2
    guides = sorted(
        {min(signed_rotations(g)) for g in rows if energy(g) <= incumbent + 1}
    )
    print(f"{len(guides)} input guide orbits, trial grade={grade}, two caps={cap}")
    for position, guide in enumerate(guides, 1):
        count, readings, left_states, right_states = bucket_counts(
            guide, weights, prime, cap, grade
        )
        print(
            f"guide {position}: half states {left_states}, {right_states}; unmarked count {count}"
        )
        if not count or any(abs(value) != count for value in readings.values()):
            continue
        anchor = tuple(x // 2 + (readings.get(i, 0) < 0) for i, x in enumerate(guide))
        assert energy(anchor) <= cap
        actual = []
        for y in SplitBall(prime, weights, cap).fiber(
            dot(weights, anchor) % prime, cap
        ):
            f = subtract(anchor, y)
            if energy(f) == grade:
                assert dot(weights, f) % prime == 0
                actual.append(f)
        assert len(actual) == count
        assert count == 1 and len(readings) == 7
        print(
            f"Recovered one anchor with {1 + len(readings)} signed readings and one named lift"
        )
        print(f"physical anchor={anchor}, native difference={actual[0]}")
        return
    raise AssertionError("No uniquely identified anchor")


if __name__ == "__main__":
    main()
