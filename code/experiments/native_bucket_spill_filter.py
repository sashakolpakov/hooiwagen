"""Price coarse carry projections before building exact paired residue tables."""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import defaultdict
from math import isqrt
from time import perf_counter

from congruence_dither_anchors import dot, energy, native_rows, subtract
from midpoint_rounding_concentration import signed_rotations
from native_rounding_bucket_readout import bucket_counts

DIMENSION = 16
PRIME = 4_166_689
ROOT = 3_129_791
CAP = 7
GRADE = 14
MODULUS = 31
DIGIT_RADIUS = isqrt(CAP)
DIGIT_BASE = 2 * DIGIT_RADIUS + 1


def local_shapes(guide, axis):
    return [
        [
            (x * x, y * y, (x - y) ** 2, x - y, x > guide[i] // 2, y + DIGIT_RADIUS)
            for x in range(guide[i] // 2, (guide[i] + 1) // 2 + 1)
            for y in range(-DIGIT_RADIUS, DIGIT_RADIUS + 1)
        ]
        for i in axis
    ]


def step(state, delta):
    return tuple(x + y for x, y in zip(state, delta))


def coarse_layers(shapes):
    layers = [{(0, 0, 0)}]
    arc_bound = 0
    for choices in shapes:
        following = set()
        deltas = {choice[:3] for choice in choices}
        arc_bound += len(layers[-1]) * len(deltas)
        for state in layers[-1]:
            for delta in deltas:
                a, b, e = step(state, delta)
                if a <= CAP and b <= CAP and e <= GRADE:
                    following.add((a, b, e))
        layers.append(following)
    layers[-1] = {state for state in layers[-1] if state[2] == GRADE}
    for i in range(len(shapes) - 1, -1, -1):
        deltas = {choice[:3] for choice in shapes[i]}
        layers[i] = {
            state
            for state in layers[i]
            if any(step(state, delta) in layers[i + 1] for delta in deltas)
        }
    return layers, 2 * arc_bound


def extend_range(ranges, key, low, high):
    previous = ranges.get(key)
    if previous is None:
        ranges[key] = (low, high)
    else:
        ranges[key] = (min(low, previous[0]), max(high, previous[1]))


def merge_intervals(intervals):
    result = []
    for left, right in sorted(intervals):
        if result and left <= result[-1][1] + 1:
            last_left, last_right = result[-1]
            result[-1] = (last_left, max(right, last_right))
        else:
            result.append((left, right))
    return tuple(result)


def cyclic_interval(low, high):
    span = high - low
    if span >= PRIME - 1:
        return [(0, PRIME - 1)]
    start = low % PRIME
    end = start + span
    if end < PRIME:
        return [(start, end)]
    return [(start, PRIME - 1), (0, end - PRIME)]


def compile_intervals(axis, shapes, coarse, weights, move, modulus):
    inv = pow(modulus, -1, PRIME)
    raw = tuple((w + PRIME // 2) % PRIME - PRIME // 2 for w in weights)
    carry_bound = max(map(abs, raw)) * min(GRADE, isqrt(DIMENSION * GRADE)) // PRIME
    root_targets = tuple(h * PRIME for h in range(-carry_bound, carry_bound + 1))
    layers = [{(0, 0, 0, 0, 0): (0, 0)}]
    moves = []
    for i, choices in zip(axis, shapes):
        moves.append(
            tuple((a, b, e, raw[i] * d, move[i] * d) for a, b, e, d, _, _ in choices)
        )
    for i, deltas in enumerate(moves):
        following = {}
        for (a, b, e, r, v), (low, high) in layers[-1].items():
            for da, db, de, ds, dv in deltas:
                shape = (a + da, b + db, e + de)
                if shape in coarse[i + 1]:
                    key = (*shape, (r + ds) % modulus, v + dv)
                    extend_range(following, key, low + ds, high + ds)
        layers.append(following)
    size = sum(map(len, layers))
    work = sum(len(states) * len(deltas) for states, deltas in zip(layers, moves))
    move_grade = energy(move)

    backward = {
        state: (0, 0)
        for state, (low, high) in layers[-1].items()
        if 2 * abs(state[-1]) <= move_grade
        and any(
            low <= target <= high and target % modulus == state[-2]
            for target in root_targets
        )
    }
    work *= 2  # Both forward and reverse scan the same written arc candidates.
    half = DIMENSION // 2
    projections = [None] * (half + 1)
    for i in range(DIMENSION, -1, -1):
        if i <= half:
            intervals = defaultdict(list)
            for state, (low, high) in backward.items():
                start, stop = layers[i][state]
                residue = state[-2]
                for target in root_targets:
                    reserve_low = max(start, target - high)
                    reserve_high = min(stop, target - low)
                    first = (reserve_low - residue + modulus - 1) // modulus
                    last = (reserve_high - residue) // modulus
                    if first <= last:
                        shift = inv * residue
                        intervals[state[:3]].extend(
                            cyclic_interval(first + shift, last + shift)
                        )
            projections[i] = {k: merge_intervals(v) for k, v in intervals.items()}
        if i == 0:
            break
        previous = {}
        for state in layers[i - 1]:
            a, b, e, r, v = state
            for da, db, de, ds, dv in moves[i - 1]:
                successor = (a + da, b + db, e + de, (r + ds) % modulus, v + dv)
                suffix = backward.get(successor)
                if suffix is not None:
                    extend_range(previous, state, ds + suffix[0], ds + suffix[1])
        backward = previous
        layers.pop()
    return inv, projections, size, work


def lookup(projections, shape, residue):
    intervals = projections.get(shape, ())
    position = bisect_right(intervals, (residue, PRIME)) - 1
    return position >= 0 and residue <= intervals[position][1]


def tagged_edges(i, shapes, marks, bits):
    opposite_place = DIGIT_BASE**i << (bits * (len(marks) + 1))
    return [
        (
            a,
            b,
            e,
            d,
            encoded_y * opposite_place + ((1 << (bits * marks[i])) if marked else 0),
        )
        for a, b, e, d, marked, encoded_y in shapes
    ]


def read_payload(payload, marks, bits):
    mask = (1 << bits) - 1
    count = payload & mask
    signed = {i: count - 2 * ((payload >> (bits * j)) & mask) for i, j in marks.items()}
    opposite = (payload >> (bits * (len(marks) + 1))) & mask
    return count, signed, opposite


def priced_half(
    axis, shapes, coarse, weights, marks, lane_bits, bank, left_index=None, depth=None
):
    states = {(0, 0, 0, 0): 1}
    lane_mask = (1 << lane_bits) - 1
    total = 1
    scans = updates = probes = intervals = peak = 0
    if bank is not None:
        gauge, projections, _, _ = bank
    depth = DIMENSION // 2 if depth is None else depth
    for k in range(depth):
        following = defaultdict(int)
        i = axis[k]
        terminal_probe = left_index is not None and k == DIMENSION // 2 - 1
        cache = {}
        edges = tagged_edges(i, shapes[k], marks, lane_bits)
        scans += len(states) * len(edges)
        for (a, b, e, r), payload in states.items():
            count = payload & lane_mask
            for da, db, de, d, tag in edges:
                shape = (a + da, b + db, e + de)
                if shape not in coarse[k + 1]:
                    continue
                residue = (r + weights[i] * d) % PRIME
                if bank is not None:
                    intervals += 1
                    if not lookup(projections[k + 1], shape, gauge * residue % PRIME):
                        continue
                if terminal_probe:
                    probes += 1
                    matches = left_index.get((-residue % PRIME, GRADE - shape[2]))
                    if matches is None:
                        continue
                    terminal_key = (*shape, residue)
                    live = cache.get(terminal_key)
                    if live is None:
                        live = any(
                            la + shape[0] <= CAP and lb + shape[1] <= CAP
                            for la, lb in matches
                        )
                        cache[terminal_key] = live
                    if not live:
                        continue
                updates += 1
                following[(*shape, residue)] += payload + count * tag
        states = following
        total += len(states)
        peak = max(peak, len(states))
    return states, (total, peak, scans, updates, probes, intervals)


def merge(left, right, marks, bits):
    mask = (1 << bits) - 1
    right_by_residue = defaultdict(list)
    for (a, b, e, r), payload in right.items():
        right_by_residue[r].append((a, b, e, payload))
    total = grade_tests = hits = 0
    for (a, b, e, r), payload in left.items():
        left_count = payload & mask
        for da, db, de, other in right_by_residue.get(-r % PRIME, ()):
            grade_tests += 1
            if a + da <= CAP and b + db <= CAP and e + de == GRADE:
                right_count = other & mask
                hits += 1
                total += payload * right_count + left_count * (other - right_count)
    return read_payload(total, marks, bits), (len(right), len(left), grade_tests, hits)


def build_left_index(states):
    left_index = defaultdict(list)
    for a, b, e, residue in states:
        left_index[residue, e].append((a, b))
    return left_index


def run_guide(guide, weights, marks, bits, mode):
    start = perf_counter()
    left_axis = tuple(range(DIMENSION))
    outputs, statistics = [], []
    banks = []
    coarse_cost = 0
    left_index = None
    for axis in (left_axis, left_axis[::-1]):
        shapes = local_shapes(guide, axis)
        coarse, work = coarse_layers(shapes)
        coarse_cost += work
        bank = None
        if mode in ("carry", "move", "move31"):
            move = (0,) * DIMENSION if mode == "carry" else guide
            modulus = MODULUS if mode == "move31" else 1
            bank = compile_intervals(axis, shapes, coarse, weights, move, modulus)
        states, record = priced_half(
            axis, shapes, coarse, weights, marks, bits, bank, left_index
        )
        if mode != "energy" and left_index is None:
            left_index = build_left_index(states)
        outputs.append(states)
        statistics.append(record)
        banks.append((bank[2], bank[3]) if bank else (0, 0))
    result, merge_counts = merge(*outputs, marks, bits)
    print(
        f"{mode}: terminals={tuple(map(len, outputs))} "
        f"exact stats={statistics} bank states/arc tests={banks} "
        f"coarse arc bound={coarse_cost} merge index/probes/grade tests/hits={merge_counts} "
        f"elapsed={perf_counter() - start:.3f}s",
        flush=True,
    )
    return result, statistics


def grade_buckets(states):
    index = defaultdict(dict)
    for (a, b, e, residue), payload in states.items():
        index[a, b, e][residue] = payload
    return index


def spill_catalogue(sites, guide, weights, marks, bits):
    states = {(0, 0, 0, 0): 1}
    mask = (1 << bits) - 1
    attempts = updates = 0
    for i, shapes in zip(sites, local_shapes(guide, sites)):
        following = defaultdict(int)
        attempts += len(states) * len(shapes)
        edges = tagged_edges(i, shapes, marks, bits)
        for (a, b, e, r), payload in states.items():
            count = payload & mask
            for da, db, de, d, tag in edges:
                if a + da <= CAP and b + db <= CAP and e + de <= GRADE:
                    updates += 1
                    item = (a + da, b + db, e + de, (r + weights[i] * d) % PRIME)
                    following[item] += payload + count * tag
        states = following
    return grade_buckets(states), (attempts, updates)


def spill_merge(left_states, right_states, spill, marks, bits):
    left_by_grade = defaultdict(list)
    for (a, b, e), payloads in grade_buckets(left_states).items():
        left_by_grade[e].append((a, b, payloads))
    right = grade_buckets(right_states)
    mask = (1 << bits) - 1
    plans = []
    planned_probes = plan_tests = 0
    for (sa, sb, se), residual in spill.items():
        for (ra, rb, re), right_payloads in right.items():
            for la, lb, left_payloads in left_by_grade.get(GRADE - se - re, ()):
                plan_tests += 1
                if sa + ra + la > CAP or sb + rb + lb > CAP:
                    continue
                first, second = sorted((left_payloads, right_payloads), key=len)
                plans.append((residual, first, second))
                planned_probes += len(residual) * len(first)
    total = hits = 0
    for spill_payloads, first, second in plans:
        for s, ps in spill_payloads.items():
            target = -s % PRIME
            for key, p1 in first.items():
                p2 = second.get((target - key) % PRIME)
                if p2 is None:
                    continue
                hits += 1
                n1, n2, ns = p1 & mask, p2 & mask, ps & mask
                total += n2 * ns * p1 + n1 * ns * (p2 - n2) + n1 * n2 * (ps - ns)
    return read_payload(total, marks, bits), (
        plan_tests,
        len(plans),
        planned_probes,
        hits,
    )


def run_spill(guide, weights, marks, bits, omitted_per_arm, carry=False):
    start = perf_counter()
    axis = tuple(range(DIMENSION))
    outputs, statistics = [], []
    banks = []
    coarse_cost = 0
    omitted_sites = []
    depth = DIMENSION // 2 - omitted_per_arm
    for direction in (axis, axis[::-1]):
        shapes = local_shapes(guide, direction)
        coarse, work = coarse_layers(shapes)
        coarse_cost += work
        bank = (
            compile_intervals(direction, shapes, coarse, weights, (0,) * DIMENSION, 1)
            if carry
            else None
        )
        output, stats = priced_half(
            direction, shapes, coarse, weights, marks, bits, bank, depth=depth
        )
        outputs.append(output)
        statistics.append(stats)
        banks.append((bank[2], bank[3]) if bank else (0, 0))
        omitted_sites.extend(direction[depth : DIMENSION // 2])
    spill, catalogue_cost = spill_catalogue(omitted_sites, guide, weights, marks, bits)
    result, probes = spill_merge(*outputs, spill, marks, bits)
    print(
        f"spill {omitted_per_arm}+{omitted_per_arm}, carry={carry}: "
        f"terminals={tuple(map(len, outputs))} "
        f"exact stats={statistics} bank states/arc tests={banks} "
        f"coarse arc bound={coarse_cost} catalogue arcs/updates={catalogue_cost} "
        f"spill states={sum(map(len, spill.values()))} "
        f"join plan tests/plans/probes/hits={probes} elapsed={perf_counter() - start:.3f}s",
        flush=True,
    )
    return result


def replay(diagnostic=False):
    weights = tuple(pow(ROOT, i, PRIME) for i in range(DIMENSION))
    rows = native_rows(PRIME, weights)
    incumbent = min(map(energy, rows))
    assert incumbent - 1 == GRADE
    guides = sorted(
        {min(signed_rotations(g)) for g in rows if energy(g) <= incumbent + 1}
    )
    lane_bits = (
        DIMENSION * ((2 * DIGIT_BASE).bit_length() + DIGIT_BASE.bit_length()) + 1
    )
    for index, guide in enumerate(guides, 1):
        assert dot(weights, guide) % PRIME == 0 and energy(guide) > GRADE
        marks = {
            i: j for j, i in enumerate((i for i, g in enumerate(guide) if g % 2), 1)
        }
        print(f"guide {index}", flush=True)
        baseline, _ = run_guide(guide, weights, marks, lane_bits, "energy")
        assert run_spill(guide, weights, marks, lane_bits, 1) == baseline
        if baseline[0]:
            assert index == 4 and baseline[0] == 1 and len(marks) == 7
            if diagnostic:
                exact = bucket_counts(guide, weights, PRIME, CAP, GRADE)
                assert baseline[:2] == exact[:2]
                print(f"original half tables {exact[2:]}")
                for mode in ("join", "carry", "move", "move31"):
                    result, statistics = run_guide(
                        guide, weights, marks, lane_bits, mode
                    )
                    assert result == baseline
                    if mode in ("carry", "move"):
                        assert all(peak <= 70_000 for _, peak, *_ in statistics)
                for carry in (False, True):
                    for omitted_per_arm in (1, 2):
                        assert (
                            run_spill(
                                guide, weights, marks, lane_bits, omitted_per_arm, carry
                            )
                            == baseline
                        )
            count, readings, opposite_code = baseline
            assert all(abs(value) == count for value in readings.values())
            anchor = tuple(
                a // 2 + (readings.get(i, 0) < 0) for i, a in enumerate(guide)
            )
            opposite = []
            for _ in range(DIMENSION):
                opposite_code, digit = divmod(opposite_code, DIGIT_BASE)
                opposite.append(digit - DIGIT_RADIUS)
            difference = subtract(anchor, opposite)
            assert not opposite_code
            assert energy(anchor) <= CAP and energy(opposite) <= CAP
            assert energy(difference) == GRADE and dot(weights, difference) % PRIME == 0
            print("All eight native readings match. The first three guides are empty.")
            print(
                f"Complete physical pair read without a named fiber. Difference={difference}"
            )
            return
    raise AssertionError("No occupied guide")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--diagnostic", action="store_true")
    replay(parser.parse_args().diagnostic)
