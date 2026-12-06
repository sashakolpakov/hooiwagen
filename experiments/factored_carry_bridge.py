"""Join exact boundary records to independently acquired bridge increments."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from math import isqrt

from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from snapped_halfspace_histograms import START, SnappedHistogram, digit_graph
from threshold_contact_join import contact_join, prepare_contact, reverse_graph

PAIRINGS = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))


def acquire_half(graph, roots, cap):
    layer = {(origin, origin, 0): (1, ()) for origin in roots}
    attempts, peak = 0, len(layer)
    if peak > cap:
        return None, attempts, peak
    for moves_at in graph:
        following = {}
        for (origin, vertex, score), (count, path) in layer.items():
            for head, digit, offset in moves_at.get(vertex, ()):
                attempts += 1
                key = origin, head, score + offset
                old = following.get(key)
                if old is None:
                    following[key] = count, path + (digit,)
                    if len(following) > cap:
                        return None, attempts, cap + 1
                else:
                    following[key] = old[0] + count, old[1]
        layer = following
        peak = max(peak, len(layer))
    by_center = defaultdict(lambda: defaultdict(dict))
    for (origin, center, score), value in layer.items():
        by_center[center][origin][score] = value
    return by_center, attempts, peak


def by_vertex(records):
    result = defaultdict(dict)
    for (v, score), value in records.items():
        result[v][score] = value
    return result


def range_plan(left, right, low, high):
    runs = []
    total = 0
    for a in left:
        i = bisect_left(right, low - a)
        j = bisect_right(right, high - a)
        if i < j:
            total += j - i
            runs.append((a, i, j))
    return runs, total


def best_pairing(supports, target):
    best = None
    probes = 0
    for a, b, c, d in PAIRINGS:
        left, first, right, second = (supports[i] for i in (a, b, c, d))
        low = max(left[0] + first[0], target - right[-1] - second[-1])
        high = min(left[-1] + first[-1], target - right[0] - second[0])
        if low > high:
            return (0, (a, b, c, d), (), ()), probes
        first_runs, first_count = range_plan(left, first, low, high)
        second_runs, second_count = range_plan(
            right, second, target - high, target - low
        )
        probes += len(left) + len(right)
        if not first_count or not second_count:
            return (0, (a, b, c, d), (), ()), probes
        possible = first_count + second_count, (a, b, c, d), first_runs, second_runs
        if best is None or possible[0] < best[0]:
            best = possible
    return best, probes


def pair_sums(left, right, runs, right_scores):
    result = {}
    for a, first, last in runs:
        left_count, x = left[a]
        for i in range(first, last):
            b = right_scores[i]
            right_count, y = right[b]
            old = result.get(a + b)
            count = left_count * right_count
            result[a + b] = (
                (count, x, y) if old is None else (old[0] + count, old[1], old[2])
            )
    return result


def join_gap(graph, prefixes, suffixes, target, support_cap, pairing_cap):
    left, right = by_vertex(prefixes), by_vertex(suffixes)
    mid = len(graph) // 2
    forward, f_arcs, f_peak = acquire_half(graph[:mid], left, support_cap)
    backward, b_arcs, b_peak = acquire_half(
        reverse_graph(graph[mid:]), right, support_cap
    )
    stats = {
        "bridge_length": len(graph),
        "bridge_midpoint": mid,
        "boundary_keys": (len(prefixes), len(suffixes)),
        "increment_peak": (f_peak, b_peak),
        "increment_arc_attempts": f_arcs + b_arcs,
        "endpoint_triples": 0,
        "paid_pairs": 0,
        "range_probes": 0,
        "unclipped_pair_preflight": 0,
        "range_excluded_triples": 0,
    }
    if forward is None or backward is None:
        return None, None, stats

    plans = []
    sorted_cache = {}
    for center in sorted(forward.keys() & backward.keys()):
        for origin, first in forward[center].items():
            for end, second in backward[center].items():
                sources = left[origin], first, second, right[end]
                sizes = tuple(map(len, sources))
                stats["unclipped_pair_preflight"] += min(
                    sizes[a] * sizes[b] + sizes[c] * sizes[d] for a, b, c, d in PAIRINGS
                )
                for source in sources:
                    if id(source) not in sorted_cache:
                        sorted_cache[id(source)] = tuple(sorted(source))
                supports = tuple(sorted_cache[id(source)] for source in sources)
                (cost, ordering, first_runs, second_runs), probes = best_pairing(
                    supports, target
                )
                stats["endpoint_triples"] += 1
                stats["paid_pairs"] += cost
                stats["range_probes"] += probes
                if stats["paid_pairs"] > pairing_cap:
                    return None, None, stats
                if cost:
                    plans.append((ordering, sources, supports, first_runs, second_runs))
                else:
                    stats["range_excluded_triples"] += 1

    count, witness = 0, None
    empty_plans = stats["range_excluded_triples"]
    for (a, b, c, d), sources, supports, first_runs, second_runs in plans:
        first = pair_sums(sources[a], sources[b], first_runs, supports[b])
        second = pair_sums(sources[c], sources[d], second_runs, supports[d])
        matches = 0
        for score, (number, x, y) in first.items():
            other = second.get(target - score)
            if other is None:
                continue
            matches += number * other[0]
            if witness is None:
                pieces = [()] * 4
                pieces[a], pieces[b], pieces[c], pieces[d] = x, y, other[1], other[2]
                witness = pieces[0] + pieces[1] + pieces[2][::-1] + pieces[3][::-1]
        count += matches
        empty_plans += not matches
    stats["empty_triples"] = empty_plans
    return count, witness, stats


def finish(bridge, first, last, target):
    return join_gap(bridge, first, last, target, 32000, 1_000_000)


def native_input():
    p, omega, n = 4166689, 3129791, 16
    powers = [pow(omega, j, p) for j in range(n)]
    a = [(x + p // 2) % p - p // 2 for x in powers]
    upper = min(map(energy, native_rows(p, powers)))
    return p, powers, a, upper


def controls():
    p, powers, a, upper = native_input()
    n = len(powers)
    grade, support_cap = upper - 1, 256
    # The unresolved carry from the earlier complete minimum certificate.
    radius = isqrt(grade)
    digits = [(1,)] + [tuple(range(-radius, radius + 1))] * (n - 1)
    graph, sink = digit_graph(a, grade, 1, 0, 0, 0, digits)
    assert START in graph[0]
    tape = SnappedHistogram(graph, sink, 1, support_cap)
    for width in (250, 16384):
        assert contact_join(tape, 0, width, support_cap)[0] is None

    count, word, metrics = contact_join(tape, 0, 250, support_cap, finish_gap=finish)
    assert count and word[0] == 1 and energy(word) == grade and dot(a, word) == 0
    assert dot(powers, word) % p == 0
    physical = [
        x
        for x in SplitBall(p, powers, grade).fiber(0, grade)
        if x[0] == 1 and energy(x) == grade and dot(a, x) == 0
    ]
    assert len(physical) == count and word in physical
    print(f"p={p} incumbent={upper} grade={grade} carry=0 width=250 count={count}")
    print(f"  verified_word={word} stats={metrics}")


def recover_orbit():
    p, powers, raw, upper = native_input()
    grade = upper - 1
    n = len(powers)
    bound = isqrt(grade)
    alphabet = tuple(range(-bound, bound + 1))
    counts, occupied = Counter(), {}
    witness = None
    for first_digit in range(1, bound + 1):
        radius = isqrt((grade - first_digit**2) * energy(raw[1:]))
        offset = raw[0] * first_digit
        low, high = (offset - radius + p - 1) // p, (offset + radius) // p
        graph, sink = digit_graph(
            raw, grade, 1, 0, 0, 0, [(first_digit,)] + [alphabet] * (n - 1)
        )
        if START not in graph[0]:
            continue
        tape = SnappedHistogram(graph, sink, 1, 256)
        catalog, work = prepare_contact(tape, 256)
        counts["orientation_graphs"] += 1
        counts["prefix_support_updates"] += work
        counts["suffix_support_updates"] += tape.support_updates
        counts["full_arcs"] += tape.full_updates
        for carry in range(low, high + 1):
            count, word, stats = contact_join(
                tape, p * carry, 250, 256, catalog=catalog, finish_gap=finish
            )
            assert count is not None, (
                f"unresolved grade {grade}, constant {first_digit}, carry {carry}"
            )
            counts["carries"] += 1
            counts["factored_bridges"] += "gap_boundaries" in stats
            for key in (
                "arc_attempts",
                "renewal_support_updates",
                "renewal_cut_edges",
                "increment_arc_attempts",
                "range_probes",
                "paid_pairs",
            ):
                counts[key] += stats.get(key, 0)
            if count:
                assert energy(word) == grade and dot(raw, word) == p * carry
                assert word[0] == first_digit and dot(powers, word) % p == 0
                occupied[first_digit, carry] = count
                if witness is None:
                    witness = word

    assert witness is not None
    orbit = set()
    word = witness
    for _ in range(2 * n):
        orbit.add(word)
        word = (-word[-1],) + word[:-1]
    assert len(orbit) == 2 * n
    oriented = Counter((x[0], dot(raw, x) // p) for x in orbit if x[0] > 0)
    assert oriented == occupied

    # The orbit equality above closes the exact grade using only priced counts.
    # This independent half join also checks the global minimum afterwards.
    audit = {x for x in SplitBall(p, powers, grade).fiber(0, grade) if any(x)}
    assert orbit == audit
    print(
        f"p={p} grade={grade} exact_oriented_counts={occupied} "
        f"signed_orbit={len(orbit)} seed={witness}"
    )
    print(f"  totals={dict(counts)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--shell",
        action="store_true",
        help="close the entire grade below the input LLL bound",
    )
    if parser.parse_args().shell:
        recover_orbit()
    else:
        controls()
