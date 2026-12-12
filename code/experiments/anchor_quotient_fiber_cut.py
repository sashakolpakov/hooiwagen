"""Verify the quotient cut against the complete original native fiber."""

from fractions import Fraction
from math import isqrt

from balanced_split_shell_count import energy, integer_ball


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def main():
    dimension, prime, root = 8, 3217, 279
    lower_bound, cap = 11, 6
    guide = (-2, -1, 1, 0, 0, 2, -1, 1)
    anchor = (-1, -1, 0, 0, 0, 1, -1, 1)
    assert pow(root, dimension, prime) == prime - 1
    weights = tuple(pow(root, j, prime) for j in range(dimension))
    key = dot(weights, anchor) % prime
    guide_energy = energy(guide)
    anchor_energy = energy(anchor)
    assert dot(weights, guide) % prime == 0 and guide_energy > lower_bound
    assert all(
        grade == lower_bound
        for grade, word in integer_ball(dimension, lower_bound)
        if grade and dot(weights, word) % prime == 0
    )

    separation = lower_bound - Fraction(guide_energy, 4)
    projected_anchor = anchor_energy - Fraction(dot(anchor, guide) ** 2, guide_energy)
    gamma = Fraction(1, 2)
    projected_lower = (separation - (1 + 1 / gamma) * projected_anchor) / (1 + gamma)
    slack = cap - projected_lower
    assert (separation, projected_anchor, projected_lower, slack) == (
        8,
        Fraction(11, 12),
        Fraction(7, 2),
        Fraction(5, 2),
    )

    # If a line point is affordable, the triangle inequality bounds its multiplier.
    line_radius = isqrt(
        (cap + anchor_energy + isqrt(4 * cap * anchor_energy)) // guide_energy
    )
    line = set()
    for multiplier in range(-line_radius, line_radius + 1):
        point = tuple(a + multiplier * g for a, g in zip(anchor, guide))
        if energy(point) <= cap:
            line.add(point)
    assert len(line) == 2

    # The first digit is forced by the reading. Enumerate only the other seven.
    reading_radius = isqrt(int(guide_energy * slack))
    cut = set()
    for grade, suffix in integer_ball(dimension - 1, cap):
        suffix_reading = dot(guide[1:], suffix)
        for reading in range(-reading_radius, reading_radius + 1):
            first, remainder = divmod(reading - suffix_reading, guide[0])
            if remainder or grade + first * first > cap:
                continue
            point = (first, *suffix)
            if dot(weights, point) % prime == key:
                cut.add(point)

    reference = {
        word
        for _, word in integer_ball(dimension, cap)
        if dot(weights, word) % prime == key
    }
    assert line | cut == reference and len(reference) == 3 and reading_radius == 5
    outside = cut - line
    assert outside == {(0, 1, 0, 2, 0, 1, 0, 0)}
    for point in outside:
        difference = tuple(a - b for a, b in zip(anchor, point))
        assert (
            dot(weights, difference) % prime == 0 and energy(difference) == lower_bound
        )
    print(f"n={dimension}, p={prime}, key={key}, projected separation={separation}")
    print(
        f"{len(reference)} lifts: {len(line)} on the guide line, {len(outside)} outside"
    )
    print(
        f"{2 * reading_radius + 1} affine reading slices, verified minimum {lower_bound}"
    )


if __name__ == "__main__":
    main()
