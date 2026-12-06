"""Reject boundary-key blocks with several simultaneous Gram--Schmidt readings."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt
from typing import NamedTuple

from affine_carry_geometry import (
    CarryKernel,
    boundary_boxes,
    centered_integers,
    rational_interval,
)
from bridge_residual_moments import reconstruct
from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from snapped_halfspace_histograms import SnappedHistogram, digit_graph
from threshold_contact_join import contact_join


def distance_to_interval(low, high):
    return max(low, -high, 0)


class Profile:
    def __init__(self, kernel, axes):
        if not 0 <= axes <= len(kernel.basis):
            raise ValueError("axis count exceeds the affine kernel rank")
        self.kernel = kernel
        self.first = len(kernel.basis) - axes
        self.slopes = [
            dot(kernel.lift, v) / (square * kernel.divisor)
            for v, square in zip(kernel.orthogonal, kernel.squares, strict=True)
        ]
        self.cache = {}

    def get(self, target):
        if target in self.cache:
            return self.cache[target]
        kernel = self.kernel
        correction = [0] * len(kernel.basis)
        values = [Fraction(0)] * len(correction)
        for i in reversed(range(self.first, len(correction))):
            reading = target * self.slopes[i] + sum(
                kernel.mu[j][i] * correction[j] for j in range(i + 1, len(correction))
            )
            correction[i] = -round(reading)
            values[i] = reading + correction[i]
            assert abs(values[i]) <= Fraction(1, 2)
        self.cache[target] = tuple(values[self.first :])
        return self.cache[target]


class Node(NamedTuple):
    low: int
    high: int
    lower: tuple
    upper: tuple
    size: int
    children: tuple


def right_tree(keys, profiles):
    if len(keys) == 1:
        values = profiles.get(-keys[0])
        return Node(keys[0], keys[0], values, values, 1, ())
    middle = len(keys) // 2
    a, b = right_tree(keys[:middle], profiles), right_tree(keys[middle:], profiles)
    lower = tuple(min(x, y) for x, y in zip(a.lower, b.lower, strict=True))
    upper = tuple(max(x, y) for x, y in zip(a.upper, b.upper, strict=True))
    return Node(a.low, b.high, lower, upper, a.size + b.size, (a, b))


def could_fit(profiles, low, high, budget, stats, cap):
    kernel, first = profiles.kernel, profiles.first
    correction = [0] * len(kernel.basis)

    def visit(i, remaining):
        if i < first:
            return True
        if stats["correction_nodes"] >= cap:
            stats["correction_refusals"] += 1
            return True
        stats["correction_nodes"] += 1
        added = sum(
            kernel.mu[j][i] * correction[j] for j in range(i + 1, len(correction))
        )
        a, b = low[i - first] + added, high[i - first] + added
        square = kernel.squares[i]
        start = rational_interval(-b, remaining / square)[0]
        stop = rational_interval(-a, remaining / square)[1]
        midpoint = -(a + b) / 2
        for z in centered_integers(
            start, stop, midpoint.numerator, midpoint.denominator
        ):
            spent = square * distance_to_interval(a + z, b + z) ** 2
            if spent > remaining:
                continue
            correction[i] = z
            if visit(i - 1, remaining - spent):
                return True
        return False

    return budget >= 0 and visit(len(correction) - 1, Fraction(budget))


def filter_node(node, box, target, base, profiles, energy_left, stats, cap):
    stats["tree_nodes"] += 1
    low, high = max(node.low, box.low), min(node.high, box.high)
    if low > high:
        return
    kernel = profiles.kernel
    offset = distance_to_interval(
        target - box.front[1] - high, target - box.front[1] - low
    )
    projected_budget = Fraction(energy_left) - Fraction(offset**2, kernel.raw_square)
    left = tuple(v + w for v, w in zip(base, node.lower, strict=True))
    right = tuple(v + w for v, w in zip(base, node.upper, strict=True))
    if not could_fit(profiles, left, right, projected_budget, stats, cap):
        stats["joint_rejections"] += 1
        if node.children:
            stats["nonleaf_rejections"] += 1
            if low == node.low and high == node.high:
                stats["nonleaf_keys_skipped"] += node.size
        return
    if node.children:
        for child in node.children:
            yield from filter_node(
                child, box, target, base, profiles, energy_left, stats, cap
            )
    else:
        stats["leaf_pairs"] += 1
        yield target - box.front[1] - node.low


def filter_bridge(kernel, bridge, forward, backward, target, modulus, axes, cap):
    profiles = Profile(kernel, axes)
    base = profiles.get(target)
    stats = Counter()
    targets = defaultdict(set)
    tables = {}
    # The auxiliary residue sifter is followed by the new joint test.
    for box in boundary_boxes(bridge, forward, backward, target, modulus, stats):
        if (
            target - box.front[1] - box.keys[0]
        ) % kernel.divisor and modulus % kernel.divisor == 0:
            continue
        if id(box.keys) not in tables:
            tables[id(box.keys)] = right_tree(box.keys, profiles)
        kernel_budget = box.end[0] - box.front[0][0]
        left = tuple(
            a + b for a, b in zip(base, profiles.get(-box.front[1]), strict=True)
        )
        for score in filter_node(
            tables[id(box.keys)], box, target, left, profiles, kernel_budget, stats, cap
        ):
            if score % kernel.divisor == 0:
                targets[kernel_budget].add(score)
    stats["axes"] = axes
    stats["targets"] = sum(map(len, targets.values()))
    return targets, stats


def replay(p, omega, support_cap, expected):
    n = 16
    powers = [pow(omega, j, p) for j in range(n)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    grade = min(map(energy, native_rows(p, powers))) - 1
    alphabet = tuple(range(-isqrt(grade), isqrt(grade) + 1))
    graph, sink = digit_graph(raw, grade, 1, 0, 0, 0, [(1,)] + [alphabet] * (n - 1))
    tape = SnappedHistogram(graph, sink, 1, support_cap)
    print(f"native p={p} modulus=31 grade={grade}")

    def finish(middle, left, right, target):
        depth = len(next(iter(left.values()))[1])
        kernel = CarryKernel(raw[depth : depth + len(middle)])
        former = None
        for axes in (1, 2, 4, len(kernel.basis)):
            targets, stats = filter_bridge(
                kernel, middle, left, right, target, 31, axes, 100_000
            )
            assert not stats["correction_refusals"]
            if former is not None:
                assert all(keys <= former[e] for e, keys in targets.items())
            former = targets
            print(f"joint angular modulus=31 {dict(stats)}")
        count, word, lift = reconstruct(
            kernel, middle, left, right, target, targets, 64
        )
        print(f"exact lifts={dict(lift)}")
        return count, word, {}

    count, word, _ = contact_join(tape, 0, 250, support_cap, finish_gap=finish)
    assert count == expected and energy(word) == grade and dot(raw, word) == 0
    assert dot(powers, word) % p == 0
    audit = [
        x
        for x in SplitBall(p, powers, grade).fiber(0, grade)
        if x[0] == 1 and energy(x) == grade and dot(raw, x) == 0
    ]
    assert len(audit) == count and word in audit
    print(f"p={p} grade={grade} verified={word} count={count}")


if __name__ == "__main__":
    replay(4166689, 3129791, 256, 1)
    replay(47809, 21588, 128, 4)
