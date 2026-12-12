"""Price two exact tangent halfspaces by snapping suffix thresholds to attained strides."""

import argparse
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from typing import NamedTuple

from congruence_dither_anchors import SplitBall, ball, dot, energy, native_rows
from guarded_walsh_selection import START, digit_graph


class Hull(NamedTuple):
    low: int
    high: int
    step: int


def include(previous, child, offset):
    low, high = child.low + offset, child.high + offset
    if previous is None:
        return Hull(low, high, child.step)
    return Hull(
        min(previous.low, low),
        max(previous.high, high),
        gcd(previous.step, child.step, low - previous.low),
    )


def attained_hulls(graph, sink):
    forward = [{START: Hull(0, 0, 0)}]
    for layer in graph:
        following = {}
        for state, hull in forward[-1].items():
            for head, _, score in layer[state]:
                following[head] = include(following.get(head), hull, score)
        forward.append(following)
    backward = [{sink: Hull(0, 0, 0)}]
    for layer in reversed(graph):
        preceding = {}
        for state, moves in layer.items():
            hull = None
            for head, _, score in moves:
                hull = include(hull, backward[-1][head], score)
            preceding[state] = hull
        backward.append(preceding)
    backward.reverse()
    return forward, backward


def threshold_width(prefix, suffix, target):
    """Bound distinct nonconstant suffix tests forced by prefixes in their hull."""
    if not suffix.step:
        return 0
    low = max(prefix.low, target - suffix.high + 1)
    high = min(prefix.high, target - suffix.low)
    if low > high:
        return 0
    if not prefix.step:
        return 1
    first = low + (prefix.low - low) % prefix.step
    last = high - (high - prefix.low) % prefix.step
    if last < first:
        return 0
    if prefix.step >= suffix.step:
        return (last - first) // prefix.step + 1
    return (
        (target - first - suffix.low) // suffix.step
        - (target - last - suffix.low) // suffix.step
        + 1
    )


def add_shift(histogram, child, offset):
    size = len(histogram)
    for i, count in enumerate(child):
        histogram[(i + offset) % size] += count


def prefix_counts(graph):
    counts = [{START: 1}]
    for layer in graph:
        following = {}
        for state, count in counts[-1].items():
            for head, _, _ in layer[state]:
                following[head] = following.get(head, 0) + count
        counts.append(following)
    return counts


def small_suffix_supports(graph, sink, cap):
    supports = [{sink: (0,)}]
    updates = 0
    for layer in reversed(graph):
        current = {}
        for state, moves in layer.items():
            scores = set()
            for head, _, score in moves:
                suffix = supports[-1][head]
                if suffix is None:
                    break
                scores.update(value + score for value in suffix)
                updates += len(suffix)
                if len(scores) > cap:
                    break
            else:
                current[state] = tuple(sorted(scores))
                continue
            current[state] = None
        supports.append(current)
    return supports[::-1], updates


class SnappedHistogram:
    def __init__(self, graph, sink, modulus, suffix_cap=0):
        self.graph, self.sink, self.modulus = graph, sink, modulus
        self.forward, self.backward = attained_hulls(graph, sink)
        self.prefix_paths = prefix_counts(graph) if suffix_cap else None
        self.exact, self.support_updates = (
            small_suffix_supports(graph, sink, suffix_cap) if suffix_cap else (None, 0)
        )
        self.full_updates = self.mixed_updates = 0
        self.active = [0] * len(self.backward)
        self.memo = {}
        self.zero = (0,) * modulus
        full = [{sink: (1,) + self.zero[1:]}]
        for i in reversed(range(len(graph))):
            layer = {}
            for state, moves in graph[i].items():
                histogram = [0] * modulus
                parent = self.backward[i][state]
                for head, digit, score in moves:
                    child = self.backward[i + 1][head]
                    if parent.step:
                        assert (child.low + score - parent.low) % parent.step == 0
                        assert child.step % parent.step == 0
                    add_shift(histogram, full[-1][head], (i + 1) * digit)
                    self.full_updates += 1
                layer[state] = tuple(histogram)
            full.append(layer)
        self.full = full[::-1]

    def preflight(self, targets):
        widths = []
        for i, (prefixes, suffixes) in enumerate(
            zip(self.forward, self.backward, strict=True)
        ):
            total = 0
            for state, prefix in prefixes.items():
                for target in targets:
                    cells = threshold_width(prefix, suffixes[state], target)
                    if self.prefix_paths is not None:
                        cells = min(cells, self.prefix_paths[i][state])
                        exact = self.exact[i][state]
                        if exact is not None:
                            cells = min(cells, len(exact) - 1)
                    total += cells
            widths.append(total)
        return tuple(widths)

    def count(self, depth, state, remaining):
        suffix = self.backward[depth][state]
        if remaining < suffix.low:
            return self.zero
        if remaining >= suffix.high:
            return self.full[depth][state]
        candidates = self.exact[depth][state] if self.exact is not None else None
        if candidates is None:
            snapped = remaining - (remaining - suffix.low) % suffix.step
        else:
            snapped = candidates[bisect_right(candidates, remaining) - 1]
        return self.mixed(depth, state, snapped)

    def mixed(self, depth, state, snapped):
        key = depth, state, snapped
        old = self.memo.get(key)
        if old is not None:
            return old
        self.active[depth] += 1
        histogram = [0] * self.modulus
        for head, digit, score in self.graph[depth][state]:
            add_shift(
                histogram,
                self.count(depth + 1, head, snapped - score),
                (depth + 1) * digit,
            )
            self.mixed_updates += 1
        answer = tuple(histogram)
        self.memo[key] = answer
        return answer

    def lift(self, target, mark):
        state, word = START, []
        for i, layer in enumerate(self.graph):
            for head, digit, score in sorted(layer[state], key=lambda edge: edge[1]):
                want = (mark - (i + 1) * digit) % self.modulus
                below = self.count(i + 1, head, target - score - 1)[want]
                through = self.count(i + 1, head, target - score)[want]
                if through > below:
                    state, target, mark = head, target - score, want
                    word.append(digit)
                    break
            else:
                raise AssertionError(
                    "positive equality histogram has no positive child"
                )
        assert state == self.sink and target == mark == 0
        return tuple(word)


def symmetric_histograms(full, below, through):
    indices = range(len(full))
    whole = tuple(full[i] + full[-i] for i in indices)
    first = tuple(full[i] - below[i] + below[-i] for i in indices)
    second = tuple(through[i] + full[-i] - through[-i] for i in indices)
    return whole, first, second


def literal_audit(raw, coarse, cap, carry, coarse_target, guard, mark_modulus):
    whole, a_counts, b_counts = ([0] * mark_modulus for _ in range(3))
    central = {}
    values = set()
    rows = 0
    for grade, tail in ball(len(raw) - 3, cap - 1):
        if grade != cap - 1:
            continue
        plus = (0, 0, 1, *tail)
        defect = dot(raw, plus) - carry
        if defect % guard or dot(coarse, plus) != coarse_target:
            continue
        rows += 1
        quotient = defect // guard
        values.add(quotient)
        if abs(quotient) <= 7:
            central[quotient] = central.get(quotient, 0) + 1
        for t in (1, -1):
            mark = (
                t * sum((i + 1) * digit for i, digit in enumerate(plus)) % mark_modulus
            )
            whole[mark] += 1
            a_counts[mark] += 2 * t * defect + t > 0
            b_counts[mark] += -2 * t * defect + t > 0
    return (
        tuple(map(tuple, (whole, a_counts, b_counts))),
        rows,
        len(values),
        sorted(central.items()),
    )


def replay(guard, height, coarse_target, state_cap, suffix_cap):
    p, omega, cap, carry, modulus = 47809, 21588, 8, -47809, 31
    powers = tuple(pow(omega, i, p) for i in range(16))
    raw = tuple((power + p // 2) % p - p // 2 for power in powers)
    scale = max(map(abs, raw))
    coarse = tuple(round(Fraction(height * a, scale)) for a in raw)
    alphabets = ((0,), (0,), (1,)) + (tuple(range(-isqrt(cap), isqrt(cap) + 1)),) * 13
    graph, sink = digit_graph(raw, cap, guard, carry, height, coarse_target, alphabets)
    tape = SnappedHistogram(graph, sink, modulus, suffix_cap)
    target = carry // guard
    bound = tape.preflight((target - 1, target))
    if sum(bound) > state_cap:
        print(
            f"guard={guard} refused width_total={sum(bound)} peak={max(bound)} cap={state_cap}"
        )
        return
    before = tape.count(0, START, target - 1)
    through = tape.count(0, START, target)
    histograms = symmetric_histograms(tape.full[0][START], before, through)
    whole, first, second = histograms
    assert sum(first) == sum(second) == sum(whole) // 2
    signed = tuple(a + b - w for w, a, b in zip(*histograms, strict=True))
    assert not sum(signed)
    mark = next(i for i, v in enumerate(signed) if v > 0)
    word = tape.lift(target, mark)
    assert energy(word) == cap and dot(raw, word) == carry and not dot(powers, word) % p
    assert all(n <= limit for n, limit in zip(tape.active, bound, strict=True))

    actual, rows, distinct, central = literal_audit(
        raw, coarse, cap, carry, coarse_target, guard, modulus
    )
    assert actual == histograms
    assert not any(any(x) for x in SplitBall(p, powers, cap - 1).fiber(0, cap - 1))
    print(
        f"p={p} guard={guard} oriented_paths={rows} distinct_raw_scores={distinct} "
        f"preflight={sum(bound)} active={sum(tape.active)} peak={max(tape.active)}"
    )
    print(
        f"  full_arc_updates={tape.full_updates} mixed_arc_updates={tape.mixed_updates} "
        f"support_updates={tape.support_updates} "
        f"balanced_counts={(sum(first), sum(second))} signed_hist={[(i, v) for i, v in enumerate(signed) if v]}"
    )
    print(f"  central_z={central} word={word}")


def certify_through(state_cap, suffix_cap):
    p, omega, n = 47809, 21588, 16
    powers = tuple(pow(omega, i, p) for i in range(n))
    raw = tuple((power + p // 2) % p - p // 2 for power in powers)
    upper = min(map(energy, native_rows(p, powers)))
    total = Counter()
    largest = 0
    for grade in range(1, upper + 1):
        counts = Counter()
        bound = isqrt(grade)
        complete = None
        for pivot in range(n):
            if complete is not None:
                break
            tail_square = energy(raw[pivot + 1 :])
            for magnitude in range(1, bound + 1):
                counts["pivot_tests"] += 1
                radius = isqrt((grade - magnitude * magnitude) * tail_square)
                offset = raw[pivot] * magnitude
                first = (offset - radius + p - 1) // p
                last = (offset + radius) // p
                if last < first:
                    continue
                counts["charts"] += 1
                alphabet = tuple(range(-bound, bound + 1))
                digits = (
                    ((0,),) * pivot + ((magnitude,),) + (alphabet,) * (n - pivot - 1)
                )
                graph, sink = digit_graph(raw, grade, 1, 0, 0, 0, digits)
                if START not in graph[0]:
                    continue
                tape = SnappedHistogram(graph, sink, 1, suffix_cap)
                counts["support_updates"] += tape.support_updates
                counts["full_updates"] += tape.full_updates
                for k in sorted(range(first, last + 1), key=lambda x: (abs(x), x)):
                    counts["carries"] += 1
                    target = k * p
                    width = sum(tape.preflight((target - 1, target)))
                    largest = max(largest, width)
                    if width > state_cap:
                        raise ValueError(
                            f"unresolved grade {grade}, pivot {pivot}, carry {k}, width {width}"
                        )
                    below = tape.count(0, START, target - 1)[0]
                    through = tape.count(0, START, target)[0]
                    if through > below:
                        word = tape.lift(target, 0)
                        assert energy(word) == grade and dot(raw, word) == target
                        assert dot(powers, word) % p == 0
                        complete = pivot, magnitude, k, through - below, word
                        break
                counts["active_states"] += sum(tape.active)
                counts["mixed_updates"] += tape.mixed_updates
                if complete is not None:
                    break
        total.update(counts)
        print(f"grade={grade} counts={dict(counts)} first_positive={complete}")
        if complete is not None:
            assert grade == 8
            assert not any(
                any(x) for x in SplitBall(p, powers, grade - 1).fiber(0, grade - 1)
            )
            print(
                f"  input_LLL_upper={upper} certified_minimum={grade} "
                f"largest_preflight={largest} totals={dict(total)}"
            )
            return
    raise AssertionError("the scan missed the input LLL upper bound")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--broad",
        action="store_true",
        help="also price the pivot without auxiliary guards",
    )
    parser.add_argument("--state-cap", type=int, default=150_000)
    parser.add_argument(
        "--suffix-cap",
        type=int,
        default=0,
        help="also learn and snap through small exact suffix score supports",
    )
    parser.add_argument(
        "--through",
        action="store_true",
        help="certify the native minimum using all pivot charts through the first hit",
    )
    args = parser.parse_args()
    if args.suffix_cap < 0:
        parser.error("--suffix-cap must be nonnegative")
    if args.through:
        certify_through(args.state_cap, args.suffix_cap or 256)
    else:
        replay(89, 4, -9, args.state_cap, args.suffix_cap)
    if args.broad:
        replay(1, 0, 0, args.state_cap, args.suffix_cap)
