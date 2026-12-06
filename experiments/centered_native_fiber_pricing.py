"""Replay anchor-centered exact prices against the actual native fibers."""

from fractions import Fraction
from math import isqrt

from balanced_overshoot_probe import integer_ball, length


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def shifted_ball(anchors, multipliers, cap, minimum):
    center = tuple(-dot(multipliers, values) for values in zip(*anchors))
    linear = sum(
        alpha * (cap + length(anchor) - minimum)
        for anchor, alpha in zip(anchors, multipliers)
    )
    return center, cap + linear + length(center)


def quarter_replay():
    prime, root, cap, minimum = 65_537, 16, 65, 257
    weights = tuple(pow(root, i, prime) for i in range(4))

    def key(word):
        return dot(weights, word) % prime

    anchor = (8, 0, 0, 0)
    assert root**4 + 1 == prime
    assert (
        min(q for word, q in integer_ball(4, minimum) if q and key(word) == 0)
        == minimum
    )
    center, residual_cap = shifted_ball((anchor,), (1,), cap, minimum)
    assert center == (-8, 0, 0, 0) and residual_cap == 1
    candidates = {anchor}
    for z, _ in integer_ball(4, residual_cap):
        word = tuple(a + b for a, b in zip(z, center))
        if length(word) <= cap and key(word) == key(anchor):
            candidates.add(word)
    full_fiber = {word for word, _ in integer_ball(4, cap) if key(word) == key(anchor)}
    assert candidates == full_fiber == {anchor, (-8, 1, 0, 0)}
    print(
        f"p={prime} cap={cap} shifted_cap={residual_cap} exact_lifts={len(candidates)}"
    )


def vacancy_replay():
    prime, root, cap, minimum = 673, 64, 13, 31
    weights = tuple(pow(root, i, prime) for i in range(4))

    def key(word):
        return dot(weights, word) % prime

    anchors = ((-1, -1, 1, 2), (2, 2, -2, 0))
    assert (
        min(q for word, q in integer_ball(4, minimum) if q and key(word) == 0)
        == minimum
    )
    assert key(anchors[0]) == key(anchors[1]) != 0
    center, residual_cap = shifted_ball(anchors, (Fraction(3, 2), 1), cap, minimum)
    distance = length(tuple(round(x) - x for x in center))
    assert residual_cap == Fraction(1, 4) < distance == Fraction(3, 4)
    stationary = (Fraction(7, 4), Fraction(9, 8))
    optimum_center, optimum = shifted_ball(anchors, stationary, cap, minimum)
    assert optimum == 0
    assert all(cap + length(a) - minimum == 2 * dot(a, optimum_center) for a in anchors)
    full_fiber = {
        word for word, _ in integer_ball(4, cap) if key(word) == key(anchors[0])
    }
    assert full_fiber == set(anchors)
    print(
        f"p={prime} cap={cap} shifted_cap={residual_cap} integer_distance={distance} "
        f"exact_lifts={len(full_fiber)}"
    )


def raw_wrap_distances(weights, center, bound, modulus):
    costs = {0: Fraction(0)}
    for weight, coordinate in zip(weights, center):
        next_costs = {}
        for digit in range(-bound, bound + 1):
            increment = (digit - coordinate) ** 2
            for previous, previous_cost in costs.items():
                residue = (previous + weight * digit) % modulus
                value = previous_cost + increment
                if residue not in next_costs or value < next_costs[residue]:
                    next_costs[residue] = value
        costs = next_costs
    return costs


def carry_replay():
    prime, root, cap, minimum = 673, 64, 6, 31
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(4)
    )
    anchor = (-2, -1, -1, 0)
    key = dot(weights, anchor) % prime
    center, residual_cap = shifted_ball((anchor,), (Fraction(1, 4),), cap, minimum)
    distance = length(tuple(round(x) - x for x in center))
    raw_bound = max(map(abs, weights)) * min(cap, isqrt(len(weights) * cap))
    wraps = range(
        (-raw_bound - key + prime - 1) // prime, (raw_bound - key) // prime + 1
    )
    modulus = 29
    costs = raw_wrap_distances(weights, center, isqrt(cap), modulus)
    wrapped_distance = min(costs[(key + h * prime) % modulus] for h in wraps)
    assert distance == Fraction(3, 8) < residual_cap == Fraction(13, 8)
    assert wrapped_distance == Fraction(27, 8) > residual_cap
    full_fiber = {
        word for word, _ in integer_ball(4, cap) if dot(weights, word) % prime == key
    }
    assert full_fiber == {anchor}
    print(
        f"p={prime} cap={cap} wraps={len(wraps)} shifted_cap={residual_cap} "
        f"modulus={modulus} wrapped_distance={wrapped_distance} exact_lifts={len(full_fiber)}"
    )


def conductor_lane_replay():
    n, prime, root, cap, minimum = 8, 65_537, 4, 8, 17
    weights = tuple(pow(root, i, prime) for i in range(n))

    def key(word):
        return dot(weights, word) % prime

    anchor = (2, 0, 1, 0, 1, 0, 1, 0)
    center, residual_cap = shifted_ball((anchor,), (Fraction(1, 2),), cap, minimum)
    assert residual_cap == Fraction(35, 4)
    assert sum(abs(round(x) - x) == Fraction(1, 2) for x in center[::2]) == 3
    assert center[1::2] == (0, 0, 0, 0)
    scaled_cap = 9 * residual_cap
    assert scaled_cap**4 > prime >= scaled_cap**2
    assert root**n + 1 == prime
    candidates = {anchor}
    exterior_count = 0
    for exterior, exterior_cost in integer_ball(n // 2, cap):
        exterior_count += 1
        target = (key(anchor) - dot(weights[1::2], exterior)) % prime
        lane_candidates = []
        for interior, _ in integer_ball(n // 2, cap - exterior_cost):
            centered_cost = length(tuple(x - y for x, y in zip(interior, center[::2])))
            if exterior_cost + centered_cost > residual_cap:
                continue
            if dot(weights[::2], interior) % prime == target:
                lane_candidates.append(interior)
        assert len(lane_candidates) <= 1
        for interior in lane_candidates:
            word = tuple(digit for pair in zip(interior, exterior) for digit in pair)
            candidates.add(word)
    full_fiber = {word for word, _ in integer_ball(n, cap) if key(word) == key(anchor)}
    assert candidates == full_fiber == {anchor, (-2, 1, 1, 0, 1, 0, 1, 0)}
    print(
        f"p={prime} degree={n} lane_degree={n // 2} cap={cap} "
        f"exteriors={exterior_count} exact_lifts={len(candidates)}"
    )


if __name__ == "__main__":
    quarter_replay()
    vacancy_replay()
    carry_replay()
    conductor_lane_replay()
