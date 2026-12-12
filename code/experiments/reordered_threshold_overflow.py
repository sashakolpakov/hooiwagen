"""Recover a strict native improvement from a refused physical-order threshold."""

import argparse
from collections import Counter
from math import isqrt

from congruence_dither_anchors import dot, energy, native_rows
from snapped_halfspace_histograms import START, SnappedHistogram, digit_graph


def orders(raw, pivot):
    prefix = tuple(range(pivot + 1))
    tail = tuple(range(pivot + 1, len(raw)))
    plans = (
        tail,
        sorted(tail, key=lambda i: abs(raw[i])),
        sorted(tail, key=lambda i: -abs(raw[i])),
        reversed(tail),
        sorted(tail, key=raw.__getitem__),
    )
    return tuple(prefix + tuple(plan) for plan in plans)


def build(order, raw, alphabets, grade, suffix_cap, counters):
    row = tuple(raw[i] for i in order)
    digits = tuple(alphabets[i] for i in order)
    graph, sink = digit_graph(row, grade, 1, 0, 0, 0, digits)
    counters["order_graphs"] += 1
    if START not in graph[0]:
        return None
    tape = SnappedHistogram(graph, sink, 1, suffix_cap)
    counters["support_updates"] += tape.support_updates
    counters["full_arc_updates"] += tape.full_updates
    return tape


def replay(state_cap, suffix_cap):
    p, omega, dimension = 4166689, 3129791, 16
    powers = tuple(pow(omega, i, p) for i in range(dimension))
    raw = tuple((power + p // 2) % p - p // 2 for power in powers)
    incumbent = min(map(energy, native_rows(p, powers)))
    grade = incumbent - 1
    bound = isqrt(grade)
    alphabet = tuple(range(-bound, bound + 1))
    counters = Counter()
    for pivot in range(dimension):
        ordinary, *alternatives = orders(raw, pivot)
        tail_square = energy(raw[pivot + 1 :])
        for digit in range(1, bound + 1):
            counters["pivot_tests"] += 1
            radius = isqrt((grade - digit * digit) * tail_square)
            offset = raw[pivot] * digit
            first = (offset - radius + p - 1) // p
            last = (offset + radius) // p
            if last < first:
                continue
            alphabets = (
                ((0,),) * pivot + ((digit,),) + (alphabet,) * (dimension - pivot - 1)
            )
            standard = build(ordinary, raw, alphabets, grade, suffix_cap, counters)
            if standard is None:
                continue
            tapes = {ordinary: standard}
            for carry in sorted(range(first, last + 1), key=lambda k: (abs(k), k)):
                target = p * carry
                thresholds = target - 1, target
                natural_width = sum(standard.preflight(thresholds))
                counters["preflights"] += 1
                if natural_width <= state_cap:
                    continue
                counters["natural_refusals"] += 1
                available = []
                for index, order in enumerate(alternatives):
                    if order not in tapes:
                        tapes[order] = build(
                            order, raw, alphabets, grade, suffix_cap, counters
                        )
                    tape = tapes[order]
                    assert tape is not None
                    width = sum(tape.preflight(thresholds))
                    counters["preflights"] += 1
                    available.append((width, index, order, tape))
                width, _, order, tape = min(available)
                if width > state_cap:
                    continue
                counters["rescued_carries"] += 1
                prior_updates, prior_states = tape.mixed_updates, len(tape.memo)
                count = (
                    tape.count(0, START, target)[0]
                    - tape.count(0, START, target - 1)[0]
                )
                if count:
                    ordered = tape.lift(target, 0)
                    word = [0] * dimension
                    for i, value in zip(order, ordered, strict=True):
                        word[i] = value
                counters["mixed_states"] += len(tape.memo) - prior_states
                counters["mixed_updates"] += tape.mixed_updates - prior_updates
                if count:
                    assert energy(word) == grade and dot(raw, word) == target
                    assert dot(powers, word) % p == 0
                    print(
                        f"p={p} incumbent={incumbent} trial={grade} cap={state_cap} "
                        f"pivot={pivot} digit={digit} carry={carry} count={count}"
                    )
                    print(
                        f"ordinary_preflight={natural_width} new_preflight={width} "
                        f"new_states={len(tape.memo)} order={order}"
                    )
                    print(f"verified_word={tuple(word)} totals={dict(counters)}")
                    return
    raise AssertionError(
        f"no positive chart in the refused-order replay, {dict(counters)}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--state-cap", type=int, default=18_000, help="diagnostic preflight cap"
    )
    parser.add_argument("--suffix-cap", type=int, default=256)
    args = parser.parse_args()
    if args.state_cap < 1 or args.suffix_cap < 1:
        parser.error("both caps must be positive")
    replay(args.state_cap, args.suffix_cap)
