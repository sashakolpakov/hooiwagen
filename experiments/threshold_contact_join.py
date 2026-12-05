"""Price the difference of two raw thresholds by matched prefix and suffix keys."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from math import gcd, isqrt

from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from snapped_halfspace_histograms import (
    START,
    Hull,
    SnappedHistogram,
    digit_graph,
    include,
    prefix_counts,
    small_suffix_supports,
)


def reverse_graph(graph):
    reverse = []
    for layer in reversed(graph):
        previous = {}
        for tail, moves in layer.items():
            for head, digit, score in moves:
                previous.setdefault(head, []).append((tail, digit, score))
        reverse.append(previous)
    return reverse


def contains(score, hull, exact):
    if exact is not None:
        i = bisect_left(exact, score)
        return i < len(exact) and exact[i] == score
    if not hull.step:
        return score == hull.low
    return hull.low <= score <= hull.high and (score - hull.low) % hull.step == 0


def intersections(p, s, p_exact, s_exact, target):
    if p_exact is not None:
        return sum(contains(target - a, s, s_exact) for a in p_exact)
    if s_exact is not None:
        return sum(contains(target - b, p, None) for b in s_exact)
    if not p.step:
        return int(contains(target - p.low, s, None))
    if not s.step:
        return int(contains(target - s.low, p, None))
    low, high = max(p.low, target - s.high), min(p.high, target - s.low)
    if low > high:
        return 0
    common = gcd(p.step, s.step)
    diff = target - s.low - p.low
    if diff % common:
        return 0
    period = s.step // common
    k = (
        (diff // common) * pow(p.step // common, -1, period) % period
        if period > 1
        else 0
    )
    offset, stride = p.low + p.step * k, p.step * period
    return (high - offset) // stride - (low - 1 - offset) // stride


def frontiers(graph, initial, candidate_hulls, candidate_exact, target, cap):
    live = [initial]
    arc_attempts = 0
    stopped = False
    for i, layer in enumerate(graph):
        following = {}
        for (tail, subtotal), (count, path) in live[-1].items():
            for head, digit, weight in layer.get(tail, ()):
                arc_attempts += 1
                score = subtotal + weight
                if head not in candidate_hulls[i + 1] or not contains(
                    target - score,
                    candidate_hulls[i + 1][head],
                    candidate_exact[i + 1][head],
                ):
                    continue
                key = head, score
                old = following.get(key)
                if old is None:
                    following[key] = count, path + (digit,)
                else:
                    following[key] = old[0] + count, old[1]
            if len(following) > cap:
                break
        if len(following) > cap:
            stopped = True
            break
        live.append(following)
        if not following:
            break
    return live, arc_attempts, stopped


def boundary_context(graph, frontier, support_cap):
    keys = defaultdict(set)
    for vertex, score in frontier:
        keys[vertex].add(score)
    initial = {}
    for vertex, scores in keys.items():
        low = min(scores)
        initial[vertex] = Hull(low, max(scores), gcd(*(a - low for a in scores)))
    hulls = [initial]
    exact = [{v: tuple(sorted(s)) for v, s in keys.items()}]
    attempts = 0
    for layer in graph:
        following, imported = {}, {}
        for tail, hull in hulls[-1].items():
            for head, _, weight in layer.get(tail, ()):
                following[head] = include(following.get(head), hull, weight)
                if head in imported and imported[head] is None:
                    continue
                prior = exact[-1][tail]
                if prior is None:
                    imported[head] = None
                    continue
                seen = imported.setdefault(head, set())
                seen.update(weight + score for score in prior)
                attempts += len(prior)
                if len(seen) > support_cap:
                    imported[head] = None
        hulls.append(following)
        exact.append(
            {
                v: tuple(sorted(s)) if s is not None else None
                for v, s in imported.items()
            }
        )
    return hulls, exact, attempts


def cut_bridge(graph, left, right, target):
    left_hulls, left_exact = left[:2]
    right_hulls, right_exact = (tables[::-1] for tables in right[:2])
    trimmed, deletions = [], 0
    for i, layer in enumerate(graph):
        next_layer = {}
        for tail, moves in layer.items():
            p = left_hulls[i].get(tail)
            for head, digit, score in moves:
                s = right_hulls[i + 1].get(head)
                if (
                    p is not None
                    and s is not None
                    and intersections(
                        p,
                        s,
                        left_exact[i][tail],
                        right_exact[i + 1][head],
                        target - score,
                    )
                ):
                    next_layer.setdefault(tail, []).append((head, digit, score))
                else:
                    deletions += 1
        trimmed.append(next_layer)
    return trimmed, deletions


def prepare_contact(tape, support_cap):
    reverse = reverse_graph(tape.graph)
    prefix_rev, work = small_suffix_supports(reverse, START, support_cap)
    return (reverse, prefix_rev, prefix_counts(tape.graph)), work


def contact_join(
    tape, target, cap, support_cap, renew=True, catalog=None, finish_gap=None
):
    graph, sink = tape.graph, tape.sink
    work = 0
    if catalog is None:
        catalog, work = prepare_contact(tape, support_cap)
    reverse, prefix_rev, path_counts = catalog
    prefix = prefix_rev[::-1]
    suffix = tape.exact
    bound = [
        sum(
            min(
                intersections(p, shulls[v], px[v], sx[v], target),
                pc[v],
            )
            for v, p in phulls.items()
        )
        for phulls, shulls, px, sx, pc in zip(
            tape.forward, tape.backward, prefix, suffix, path_counts, strict=True
        )
    ]
    forward, f_attempts, f_stopped = frontiers(
        graph, {(START, 0): (1, ())}, tape.backward, suffix, target, cap
    )
    backward, b_attempts, b_stopped = frontiers(
        reverse, {(sink, 0): (1, ())}, tape.forward[::-1], prefix_rev, target, cap
    )
    n = len(graph)
    stats = {
        "preflight": sum(bound),
        "peak_bound": max(bound),
        "prefix_support_updates": work,
        "suffix_support_updates": tape.support_updates,
        "forward_depth": len(forward) - 1,
        "backward_depth": len(backward) - 1,
        "forward_stopped": f_stopped,
        "backward_stopped": b_stopped,
        "forward_states": sum(map(len, forward)),
        "backward_states": sum(map(len, backward)),
        "arc_attempts": f_attempts + b_attempts,
        "renewals": 0,
        "renewal_support_updates": 0,
        "renewal_cut_edges": 0,
    }
    left, right = 0, n
    working = list(graph)
    deleted_last = 0
    while True:
        if not forward[-1] or not backward[-1]:
            return 0, None, stats
        cuts = range(
            max(left, right + 1 - len(backward)), min(right + 1, left + len(forward))
        )
        if cuts:
            break
        next_left = left + len(forward) - 1
        next_right = right + 1 - len(backward)
        if not renew or ((next_left, next_right) == (left, right) and not deleted_last):
            if finish_gap is not None:
                count, word, final_stats = finish_gap(
                    working[next_left:next_right], forward[-1], backward[-1], target
                )
                stats.update(final_stats)
                stats["gap_boundaries"] = next_left, next_right
                return count, word, stats
            return None, None, stats
        left, right = next_left, next_right
        middle = working[left:right]
        backwards = reverse_graph(middle)
        left_tables = boundary_context(middle, forward[-1], support_cap)
        right_tables = boundary_context(backwards, backward[-1], support_cap)
        middle, deletes = cut_bridge(middle, left_tables, right_tables, target)
        working[left:right] = middle
        deleted_last = deletes
        backwards = reverse_graph(middle)
        forward, f_attempts, _ = frontiers(
            middle,
            forward[-1],
            right_tables[0][::-1],
            right_tables[1][::-1],
            target,
            cap,
        )
        backward, b_attempts, _ = frontiers(
            backwards,
            backward[-1],
            left_tables[0][::-1],
            left_tables[1][::-1],
            target,
            cap,
        )
        stats["arc_attempts"] += f_attempts + b_attempts
        stats["renewals"] += 1
        stats["renewal_support_updates"] += left_tables[-1] + right_tables[-1]
        stats["renewal_cut_edges"] += deletes
    cut = min(cuts, key=lambda i: len(forward[i - left]) + len(backward[right - i]))
    stats["meeting_cut"] = cut
    count, witness = 0, None
    for (v, score), (multiplicity, path) in forward[cut - left].items():
        mate = backward[right - cut].get((v, target - score))
        if mate is not None:
            count += multiplicity * mate[0]
            if witness is None:
                witness = path + mate[1][::-1]
    return count, witness, stats


def fixture(p, omega, grade, pivot, value, carry, cap, expected):
    powers = [pow(omega, i, p) for i in range(16)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    radius = isqrt(grade)
    digits = (
        [(0,)] * pivot + [(value,)] + [tuple(range(-radius, radius + 1))] * (15 - pivot)
    )
    graph, sink = digit_graph(raw, grade, 1, 0, 0, 0, digits)
    support_cap = 256
    tape = SnappedHistogram(graph, sink, 1, support_cap)
    target = carry * p
    threshold_bound = sum(tape.preflight((target - 1, target)))
    count, word, stats = contact_join(tape, target, cap, support_cap)
    if p == 4166689:
        without_feedback, _, baseline = contact_join(
            tape, target, cap, support_cap, renew=False
        )
        assert (
            without_feedback is None
            and baseline["forward_stopped"]
            and baseline["backward_stopped"]
        )
        assert stats["renewals"] and stats["meeting_cut"] < len(graph)
    assert count == expected and energy(word) == grade and dot(raw, word) == target
    assert dot(powers, word) % p == 0
    upper = min(map(energy, native_rows(p, powers)))
    audited = {
        x
        for x in SplitBall(p, powers, grade).fiber(0, grade)
        if energy(x) == grade
        and x[:pivot] == (0,) * pivot
        and x[pivot] == value
        and dot(raw, x) == target
    }
    assert len(audited) == count and word in audited
    print(
        f"p={p} input_LLL_upper={upper} grade={grade} carry={carry} cap={cap} "
        f"separate_threshold_preflight={threshold_bound} count={count}"
    )
    print(f"  {stats} word={word}")
    return stats


def scan_refusals():
    p, omega, dimension = 4166689, 3129791, 16
    powers = [pow(omega, i, p) for i in range(dimension)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    upper = min(map(energy, native_rows(p, powers)))
    grade = upper - 1
    alphabet = tuple(range(-isqrt(grade), isqrt(grade) + 1))
    support_cap = 256
    counts = Counter()
    for pivot in range(dimension):
        for value in range(1, isqrt(grade) + 1):
            counts["pivots"] += 1
            radius = isqrt((grade - value * value) * energy(raw[pivot + 1 :]))
            offset = raw[pivot] * value
            first, last = (offset - radius + p - 1) // p, (offset + radius) // p
            if first > last:
                continue
            digits = [(0,)] * pivot + [(value,)] + [alphabet] * (dimension - pivot - 1)
            graph, sink = digit_graph(raw, grade, 1, 0, 0, 0, digits)
            if START not in graph[0]:
                continue
            tape = SnappedHistogram(graph, sink, 1, support_cap)
            counts["graphs"] += 1
            counts["initial_arcs"] += tape.full_updates
            counts["suffix_support_updates"] += tape.support_updates
            catalog = None
            for carry in sorted(range(first, last + 1), key=lambda k: (abs(k), k)):
                target = carry * p
                counts["threshold_preflights"] += 1
                if sum(tape.preflight((target - 1, target))) <= 18_000:
                    continue
                counts["threshold_refusals"] += 1
                if catalog is None:
                    catalog, work = prepare_contact(tape, support_cap)
                    counts["prefix_support_updates"] += work
                count, word, stats = contact_join(
                    tape, target, 250, support_cap, catalog=catalog
                )
                for metric in (
                    "arc_attempts",
                    "renewals",
                    "renewal_support_updates",
                    "renewal_cut_edges",
                ):
                    counts[metric] += stats[metric]
                if count is None:
                    counts["contact_unresolved"] += 1
                elif count == 0:
                    counts["contact_empty"] += 1
                else:
                    assert energy(word) == grade and dot(raw, word) == target
                    assert dot(powers, word) % p == 0
                    print(
                        f"unguided overflow scan p={p} incumbent={upper} grade={grade} "
                        f"pivot={pivot} value={value} carry={carry} count={count} counts={dict(counts)}"
                    )
                    print(f"  verified_word={word}")
                    return
    raise AssertionError("no short word from the refused charts")


def certify_native():
    p, omega, dimension = 4166689, 3129791, 16
    powers = [pow(omega, i, p) for i in range(dimension)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    upper = min(map(energy, native_rows(p, powers)))
    tail_square = energy(raw[1:])
    support_cap, layers = 256, (1024, 4096, 16384)
    total = Counter()
    for grade in range(1, upper + 1):
        counts = Counter()
        for value in range(1, isqrt(grade) + 1):
            radius = isqrt((grade - value * value) * tail_square)
            offset = raw[0] * value
            first, last = (offset - radius + p - 1) // p, (offset + radius) // p
            if first > last:
                continue
            alphabet = tuple(range(-isqrt(grade), isqrt(grade) + 1))
            digits = [(value,)] + [alphabet] * (dimension - 1)
            graph, sink = digit_graph(raw, grade, 1, 0, 0, 0, digits)
            if START not in graph[0]:
                continue
            tape = SnappedHistogram(graph, sink, 1, support_cap)
            catalog, work = prepare_contact(tape, support_cap)
            counts["graphs"] += 1
            counts["prefix_support_updates"] += work
            counts["suffix_support_updates"] += tape.support_updates
            counts["initial_arcs"] += tape.full_updates
            for carry in sorted(range(first, last + 1), key=lambda k: (abs(k), k)):
                target = carry * p
                counts["carries"] += 1
                for cap in layers:
                    count, word, stats = contact_join(
                        tape, target, cap, support_cap, catalog=catalog
                    )
                    counts["attempts"] += 1
                    for metric in (
                        "arc_attempts",
                        "renewals",
                        "renewal_support_updates",
                        "renewal_cut_edges",
                    ):
                        counts[metric] += stats[metric]
                    if count is not None:
                        break
                if count is None:
                    counts["unresolved"] += 1
                elif count > 0:
                    assert not total["unresolved"]
                    assert (
                        grade == 14
                        and energy(word) == grade
                        and dot(raw, word) == target
                    )
                    assert dot(powers, word) % p == 0
                    assert not any(
                        any(x)
                        for x in SplitBall(p, powers, grade - 1).fiber(0, grade - 1)
                    )
                    total.update(counts)
                    print(
                        f"p={p} input_LLL_upper={upper} certified_minimum={grade} "
                        f"positive_constant={value} carry={carry} cap={cap} count={count}"
                    )
                    print(f"  verified_word={word} total={dict(total)}")
                    return
        assert not counts["unresolved"], (
            f"unresolved charts below the first witnessed grade {grade}"
        )
        total.update(counts)
        print(f"grade={grade} empty counts={dict(counts)}")
    raise AssertionError("the scan missed the input LLL upper bound")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--scan",
        action="store_true",
        help="scan the native input for a refused positive carry",
    )
    mode.add_argument(
        "--through",
        action="store_true",
        help="certify every lower grade in the positive-constant orientation",
    )
    args = parser.parse_args()
    if args.scan:
        scan_refusals()
    elif args.through:
        certify_native()
    else:
        fixture(47809, 21588, 8, 2, 1, -1, 200, 2)
        fixture(4166689, 3129791, 14, 3, 1, 3, 250, 1)
