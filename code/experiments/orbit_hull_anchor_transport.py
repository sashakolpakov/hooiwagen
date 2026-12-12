"""Verify convex anchor transport and fractional midpoint recovery."""

from collections import defaultdict
from math import isqrt

from balanced_overshoot_probe import difference, integer_ball, length


def syndrome_map(n, prime, omega):
    weights = [pow(omega, j, prime) for j in range(n)]

    def key(x):
        return sum(a * b for a, b in zip(weights, x)) % prime

    return key


def rotations(x):
    for _ in range(2 * len(x)):
        yield x
        x = (-x[-1], *x[:-1])


def exact_fiber(n, key, syndrome, cap):
    return [x for x, _ in integer_ball(n, cap) if key(x) == syndrome]


def covered_pairs():
    n, prime, omega, trial_cap = 8, 3217, 279, 11
    key = syndrome_map(n, prime, omega)
    ground = {x for x, grade in integer_ball(n, trial_cap) if grade and key(x) == 0}
    assert ground and {length(x) for x in ground} == {trial_cap}
    half_cap = (trial_cap + 1) // 2
    c = isqrt(half_cap)
    anchor_cap = half_cap + 2
    anchor = (c, *([0] * (n - 1)))
    lower_grade = half_cap + length(anchor) - anchor_cap
    by_key = defaultdict(list)
    for x, _ in integer_ball(n, half_cap):
        by_key[key(x)].append(x)
    half_words = {x for fiber in by_key.values() for x in fiber}
    panel = [
        x
        for x in half_words
        if length(x) >= lower_grade and sum(abs(a) for a in x) <= c
    ]
    ordinary = exact_fiber(n, key, key(anchor), half_cap)
    assert ordinary == [anchor]
    enlarged = exact_fiber(n, key, key(anchor), anchor_cap)
    proposal = {
        f for y in enlarged if y != anchor for f in rotations(difference(anchor, y))
    }
    lifted = {f for f in proposal if any(difference(x, f) in half_words for x in panel)}
    direct = {difference(x, y) for x in panel for y in by_key[key(x)] if x != y}
    assert lifted == direct
    assert {f for f in lifted if length(f) == trial_cap} == ground
    distance = max(
        min(length(difference(x, u)) for u in rotations(anchor)) for x in panel
    )
    distance_cap = half_cap + distance + 2 * isqrt(half_cap * distance)
    distance_list = exact_fiber(n, key, key(anchor), distance_cap)
    assert (len(enlarged), len(panel), len(direct), len(ground)) == (8, 128, 32, 16)
    assert (distance, distance_cap, len(distance_list)) == (2, 14, 52)
    print(f"degree {n}, half cap {half_cap}, {len(panel)} covered half words")
    print(f"named list size {len(enlarged)} at cap {anchor_cap}")
    print(
        f"distance rule would use cap {distance_cap} and list size {len(distance_list)}"
    )
    print(f"{len(lifted)} exact represented differences including {len(ground)} minima")


def midpoint_probe():
    n, prime, omega, trial_cap = 4, 65537, 16, 257
    key = syndrome_map(n, prime, omega)
    lower_dominant = isqrt(trial_cap - 1)
    c = (trial_cap + 2 * lower_dominant - 1) // (2 * lower_dominant)
    anchor = (c, 0, 0, 0)
    own_cap = length(anchor)
    ground = {x for x, grade in integer_ball(n, trial_cap) if grade and key(x) == 0}
    assert ground and {length(x) for x in ground} == {trial_cap}
    named = exact_fiber(n, key, key(anchor), own_cap)
    assert len(named) == 2 and 3 * own_cap < trial_cap
    assert all(x == anchor or 2 * x[0] < -c for x in named)
    found = {f for y in named if y != anchor for f in rotations(difference(anchor, y))}
    assert found == ground
    print(f"degree {n}, own cap {own_cap}, {len(named)} same-key points")
    print(f"read all {len(found)} minima at squared length {trial_cap}")


if __name__ == "__main__":
    covered_pairs()
    midpoint_probe()
