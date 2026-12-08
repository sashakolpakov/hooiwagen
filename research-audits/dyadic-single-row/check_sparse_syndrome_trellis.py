"""Exact cyclic-syndrome trellis and bounded independent replay. Standard Python."""

from collections import defaultdict
from dataclasses import dataclass
from math import gcd, isqrt
from random import Random


@dataclass(frozen=True)
class Point:
    energy: int
    word: tuple


@dataclass(frozen=True)
class Center:
    position: int
    point: Point


@dataclass
class Work:
    progressions: int = 0
    hull_lines: int = 0
    cosets: int = 0
    wrapped_intervals: int = 0


def suffix_steps(modulus, weights):
    steps = [modulus] * (len(weights) + 1)
    for i in reversed(range(len(weights))):
        steps[i] = gcd(steps[i + 1], weights[i])
    return steps


def inverse_or_zero(a, modulus):
    return 0 if modulus == 1 else pow(a, -1, modulus)


def cyclic_intervals(centers, period, cap, work):
    intervals = []
    for center in centers:
        radius = isqrt(cap - center.point.energy)
        if 2 * radius + 1 >= period:
            return [(0, period - 1)]
        lo, hi = center.position - radius, center.position + radius
        if lo < 0:
            intervals.extend([(0, hi), (period + lo, period - 1)])
            work.wrapped_intervals += 1
        elif hi >= period:
            intervals.extend([(lo, period - 1), (0, hi - period)])
            work.wrapped_intervals += 1
        else:
            intervals.append((lo, hi))
    merged = []
    for lo, hi in sorted(intervals):
        if merged and lo <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
        else:
            merged.append((lo, hi))
    return merged


def envelope(centers, period):
    """Lower envelope of c+(y-u)^2 on 0 <= y < period, with traceback."""
    by_position = {}
    for center in centers:
        old = by_position.get(center.position)
        if old is None or center.point.energy < old.point.energy:
            by_position[center.position] = center
    originals = sorted(by_position.values(), key=lambda row: row.position)
    hull = []
    for shift in (-period, 0, period):
        for center in originals:
            u = center.position + shift
            intercept = center.point.energy + u * u
            while hull:
                _, v, old_intercept, _ = hull[-1]
                denominator = 2 * (u - v)
                start = -((old_intercept - intercept) // denominator)
                if len(hull) == 1 or start > hull[-1][0]:
                    break
                hull.pop()
            hull.append((start if hull else None, u, intercept, center.point))
    return hull


def closest_zero_transition(centers, period, cap):
    """Cheapest nonzero word landing at syndrome zero in the zero coset."""
    best = None
    for center in centers:
        if any(center.point.word):
            increment = (-center.position) % period
            if 2 * increment > period:
                increment -= period
        else:
            increment = period
        energy = center.point.energy + increment * increment
        if energy <= cap and (best is None or energy < best.energy):
            best = Point(energy, center.point.word + (increment,))
    return best


def sparse_trellis(modulus, weights, cap):
    """Per layer, least nonzero prefix at each suffix-completable syndrome."""
    if modulus < 1 or cap < 0:
        raise ValueError("modulus must be positive and cap nonnegative")
    steps = suffix_steps(modulus, weights)
    layers = [{}]
    work = Work()
    for i, raw_alpha in enumerate(weights):
        alpha = raw_alpha % modulus
        divisor = gcd(alpha, modulus)
        period = modulus // divisor
        inverse = inverse_or_zero(alpha // divisor, period)
        cosets = defaultdict(list)
        for syndrome, point in layers[-1].items():
            residue = syndrome % divisor
            position = ((syndrome - residue) // divisor * inverse) % period
            cosets[residue].append(Center(position, point))
        cosets[0].append(Center(0, Point(0, (0,) * i)))
        next_layer = {}
        for residue, centers in cosets.items():
            common = gcd(alpha, steps[i + 1])
            if residue % common:
                continue
            stride = steps[i + 1] // common
            first = -(residue // common) * inverse_or_zero(alpha // common, stride) % stride
            work.cosets += 1
            ranges = cyclic_intervals(centers, period, cap, work)
            hull = envelope(centers, period)
            work.hull_lines += len(hull)
            cursor = 0
            for lo, hi in ranges:
                start = lo + (first - lo) % stride
                for y in range(start, hi + 1, stride):
                    work.progressions += 1
                    syndrome = (residue + alpha * y) % modulus
                    if syndrome == 0:
                        continue
                    while cursor + 1 < len(hull) and hull[cursor + 1][0] <= y:
                        cursor += 1
                    _, u, _, predecessor = hull[cursor]
                    increment = y - u
                    energy = predecessor.energy + increment * increment
                    assert energy <= cap
                    next_layer[syndrome] = Point(energy, predecessor.word + (increment,))
            if residue == 0:
                best_zero = closest_zero_transition(centers, period, cap)
                if best_zero is not None:
                    next_layer[0] = best_zero
        layers.append(next_layer)
    return layers, work


def brute_layers(modulus, weights, cap):
    """Enumerate bounded signed words without trellis states or optimal pruning."""
    steps = suffix_steps(modulus, weights)
    layers = [{} for _ in steps]

    def visit(word, energy, syndrome):
        i = len(word)
        if any(word) and syndrome % steps[i] == 0:
            old = layers[i].get(syndrome)
            if old is None or energy < old:
                layers[i][syndrome] = energy
        if i == len(weights):
            return
        radius = isqrt(cap - energy)
        for digit in range(-radius, radius + 1):
            visit(word + (digit,), energy + digit * digit,
                  (syndrome + weights[i] * digit) % modulus)

    visit((), 0, 0)
    return layers


def checked_case(modulus, weights, cap):
    layers, work = sparse_trellis(modulus, weights, cap)
    reference = brute_layers(modulus, weights, cap)
    steps = suffix_steps(modulus, weights)
    for i, layer in enumerate(layers):
        assert {s: v.energy for s, v in layer.items()} == reference[i]
        for s, point in layer.items():
            assert len(point.word) == i and any(point.word)
            assert s == sum(x * a for x, a in zip(point.word, weights)) % modulus
            assert s % steps[i] == 0
            assert point.energy == sum(x * x for x in point.word) <= cap
    return layers, work


def replay():
    fixtures = [
        (17, tuple(pow(2, j, 17) for j in range(4)), "dyadic-4"),
        (97, tuple(pow(8, j, 97) for j in range(8)), "dyadic-8"),
        (60, (14, -25, 0, 9, 30), "mixed-composite"),
        (72, (12, 36, 18, 0), "non-surjective"),
        (1, (0, -5, 7), "trivial-group"),
    ]
    assert pow(2, 4, 17) == 16 and pow(8, 8, 97) == 96
    comparisons = 0
    checked_layers = 0
    wrapped = 0
    for modulus, weights, label in fixtures:
        outcomes = []
        for cap in (0, 1, 2, 3, 4, 5, 8, 11):
            layers, work = checked_case(modulus, weights, cap)
            comparisons += 1
            checked_layers += len(layers)
            wrapped += work.wrapped_intervals
            winner = layers[-1].get(0)
            outcomes.append(winner.energy if winner else None)
        print(label, "caps 0,1,2,3,4,5,8,11", outcomes)
    rng = Random(20261207)
    for _ in range(96):
        modulus = rng.randint(1, 125)
        weights = tuple(rng.randint(-2 * modulus, 2 * modulus)
                        for _ in range(rng.randint(1, 5)))
        layers, work = checked_case(modulus, weights, rng.randint(0, 15))
        comparisons += 1
        checked_layers += len(layers)
        wrapped += work.wrapped_intervals
    print("brute comparisons", comparisons, "layers", checked_layers,
          "nontrivial wrapped intervals", wrapped)

    # CRT gives the exact rectangular lattice (a+1)Z x aZ for these weights.
    a = 2**1024
    modulus = a * (a + 1)
    for name, cap in (("below", a * a - 1), ("at", a * a),
                      ("above", (a + 1) ** 2)):
        layers, work = sparse_trellis(modulus, (a, a + 1), cap)
        winner = layers[-1].get(0)
        assert (winner.energy if winner else None) == (None if name == "below" else a * a)
        if winner:
            assert winner.word[0] == 0 and abs(winner.word[1]) == a
        assert work.progressions == 2
        print("large-CRT", name, "modulus bits", modulus.bit_length(),
              "cap bits", cap.bit_length(), "progression positions", work.progressions,
              "nonzero states by layer", [len(layer) for layer in layers],
              "hull lines", work.hull_lines)

    # A genuinely dyadic fourth-root check at large composite modulus.
    modulus = a * a + 1
    layers, work = checked_case(modulus, (1, a), 9)
    assert (a * a) % modulus == modulus - 1 and not layers[-1]
    print("large-dyadic", "modulus bits", modulus.bit_length(), "cap", 9,
          "progression positions", work.progressions, "states", [len(z) for z in layers])


if __name__ == "__main__":
    replay()
