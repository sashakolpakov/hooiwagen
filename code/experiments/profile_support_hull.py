"""Exact support-direction cuts on jointly attainable GS profile coordinates."""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import isqrt

from affine_carry_geometry import CarryKernel, boundary_boxes, rational_interval
from bridge_residual_moments import reconstruct
from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from joint_angular_bridge import Profile, distance_to_interval
from snapped_halfspace_histograms import SnappedHistogram, digit_graph
from threshold_contact_join import contact_join


def metric_dot(a, b, diagonal):
    return sum(x * y * q for x, y, q in zip(a, b, diagonal, strict=True))


def interpolate(a, b, t):
    return tuple(x + t * (y - x) for x, y in zip(a, b, strict=True))


def segment_parameter(a, b, diagonal):
    diff = tuple(y - x for x, y in zip(a, b, strict=True))
    square = metric_dot(diff, diff, diagonal)
    if not square:
        return Fraction(0)
    return min(Fraction(1), max(Fraction(0), -metric_dot(a, diff, diagonal) / square))


def support_cut(left, right, center, diagonal, budget, work, steps=8):
    """A capped, rounded minimum-norm iteration with exact certificates.

    Use separate linear minima of the two actual vertex sets. Rounding the
    line step to denominator 256 keeps intermediate heights polynomial in
    the number of iterations. No unsuccessful trial removes a block.
    """
    a, b = left[0], right[0]
    x = tuple(c + l + r for c, l, r in zip(center, a, b, strict=True))
    if len(left) == 1 and len(right) == 2:
        y = tuple(c + l + r for c, l, r in zip(center, a, right[1], strict=True))
        x = interpolate(x, y, segment_parameter(x, y, diagonal))
    for _ in range(steps):
        left_bound = min(metric_dot(x, v, diagonal) for v in left)
        right_bound = min(metric_dot(x, v, diagonal) for v in right)
        work["support_iterations"] += 1
        work["support_vertex_dots"] += len(left) + len(right)
        minimum = metric_dot(x, center, diagonal) + left_bound + right_bound
        norm = metric_dot(x, x, diagonal)
        if minimum > 0 and minimum * minimum > budget * norm:
            return x, minimum * minimum / norm
        if len(left) == 1 and len(right) <= 2:
            break
        a = next(v for v in left if metric_dot(x, v, diagonal) == left_bound)
        b = next(v for v in right if metric_dot(x, v, diagonal) == right_bound)
        work["support_vertex_dots"] += len(left) + len(right)
        y = tuple(c + l + r for c, l, r in zip(center, a, b, strict=True))
        step = Fraction(int(256 * segment_parameter(x, y, diagonal)), 256)
        if not step:
            break
        x = interpolate(x, y, step)
    return None, None


def box_corrections(kernel, profile, shifts, budget, work):
    """Existing rectangular necessary condition, emitting every correction."""
    first = profile.first
    count = len(kernel.basis)
    a = tuple(min(v) for v in zip(*shifts, strict=True))
    b = tuple(max(v) for v in zip(*shifts, strict=True))
    correction = [0] * count

    def visit(i, remaining):
        if i < first:
            yield tuple(
                sum(kernel.mu[j][k] * correction[j] for j in range(k + 1, count))
                + correction[k]
                for k in range(first, count)
            )
            return
        work["rectangular_correction_nodes"] += 1
        later = sum(kernel.mu[j][i] * correction[j] for j in range(i + 1, count))
        left, right = later + a[i - first], later + b[i - first]
        square = kernel.squares[i]
        start = rational_interval(-right, remaining / square)[0]
        stop = rational_interval(-left, remaining / square)[1]
        for z in range(start, stop + 1):
            spent = square * distance_to_interval(left + z, right + z) ** 2
            if spent <= remaining:
                correction[i] = z
                yield from visit(i - 1, remaining - spent)

    yield from visit(count - 1, budget)


def segment_obstruction(points, diagonal, budget):
    """An actual convex false positive on an otherwise failed correction."""
    if any(metric_dot(x, x, diagonal) <= budget for x in points):
        return None
    for x, y in combinations(points, 2):
        t = segment_parameter(x, y, diagonal)
        model = interpolate(x, y, t)
        value = metric_dot(model, model, diagonal)
        if value <= budget:
            return tuple(map(str, (t, value)))
    return None


def preflight(kernel, middle, left, right, target, axes):
    profile = Profile(kernel, axes)
    diagonal = (Fraction(1, kernel.raw_square), *kernel.squares[profile.first:])
    goal = profile.get(target)
    stats = Counter()
    targets = defaultdict(set)
    first_cut = first_hole = None
    for box in boundary_boxes(middle, left, right, target, 31, stats):
        score = box.front[1]
        keys = [
            key for key in box.keys[bisect_left(box.keys, box.low):bisect_right(box.keys, box.high)]
            if (target - score - key) % kernel.divisor == 0
        ]
        if not keys:
            continue
        cap = box.end[0] - box.front[0][0]
        raw_min = distance_to_interval(target - score - keys[-1], target - score - keys[0])
        remaining = cap - Fraction(raw_min * raw_min, kernel.raw_square)
        if remaining < 0:
            continue
        x = (-score, *profile.get(-score))
        points = [(-key, *profile.get(-key)) for key in keys]
        shifts = [
            tuple(a + b + c for a, b, c in zip(goal, x[1:], y[1:], strict=True))
            for y in points
        ]
        corrections = list(box_corrections(kernel, profile, shifts, remaining, stats))
        if not corrections:
            continue
        stats["rectangular_passing_blocks"] += 1
        if len(keys) > 1:
            stats["rectangular_passing_nonleaf"] += 1
        all_cut = True
        last_bound = None
        for correction in corrections:
            center = (target, *(a + b for a, b in zip(goal, correction, strict=True)))
            if len(keys) > 1:
                v, bound = support_cut((x,), points, center, diagonal, cap, stats)
                if v is not None:
                    last_bound = bound
                    continue
                if first_hole is None and len(keys) <= 12:
                    translated = [
                        tuple(a + b + c for a, b, c in zip(center, x, y, strict=True))
                        for y in points
                    ]
                    hole = segment_obstruction(translated, diagonal, cap)
                    if hole is not None:
                        first_hole = {"left": score, "right": keys, "cap": cap, "hole": hole}
            all_cut = False
            break
        if all_cut:
            stats["new_hull_cuts"] += 1
            stats["right_keys_skipped"] += len(keys)
            if first_cut is None:
                first_cut = {"left": score, "right": keys, "cap": cap, "lower_bound": str(last_bound)}
            continue
        targets[cap].update(target - score - key for key in keys)
    stats["literal_deduplicated_targets"] = sum(map(len, targets.values()))
    return targets, dict(stats), first_cut, first_hole


def pooled_preflight(kernel, middle, left, right, target, axes):
    """Use both actual boundary sets in a shared safe enlargement."""
    stats = Counter()
    groups = defaultdict(list)
    for box in boundary_boxes(middle, left, right, target, 31, stats):
        lo = bisect_left(box.keys, box.low)
        hi = bisect_right(box.keys, box.high)
        if lo < hi:
            groups[box.front[0], box.end, id(box.keys)].append(
                (box.front[1], lo, hi, box.keys)
            )
    profile = Profile(kernel, axes)
    diagonal = (Fraction(1, kernel.raw_square), *kernel.squares[profile.first:])
    goal = profile.get(target)
    example = None
    for (origin, end, _), records in groups.items():
        left_keys = sorted({a for a, *_ in records})
        if len(left_keys) < 2:
            continue
        right_indices = []
        for lo, hi in sorted((lo, hi) for _, lo, hi, _ in records):
            if right_indices and lo <= right_indices[-1][1]:
                right_indices[-1][1] = max(right_indices[-1][1], hi)
            else:
                right_indices.append([lo, hi])
        right_keys = [b for lo, hi in right_indices for b in records[0][-1][lo:hi]]
        if len(right_keys) < 2:
            continue
        stats["two_sided_groups"] += 1
        cap = end[0] - origin[0]
        x = [(-a, *profile.get(-a)) for a in left_keys]
        y = [(-b, *profile.get(-b)) for b in right_keys]
        low = tuple(
            value + min(a[i] for a in x) + min(b[i] for b in y)
            for i, value in enumerate(goal, start=1)
        )
        high = tuple(
            value + max(a[i] for a in x) + max(b[i] for b in y)
            for i, value in enumerate(goal, start=1)
        )
        raw_min = distance_to_interval(
            target - left_keys[-1] - right_keys[-1],
            target - left_keys[0] - right_keys[0],
        )
        remaining = cap - Fraction(raw_min**2, kernel.raw_square)
        if remaining < 0:
            continue
        candidates = list(box_corrections(kernel, profile, (low, high), remaining, stats))
        if not candidates:
            continue
        stats["rectangular_passing_groups"] += 1
        bounds = []
        for correction in candidates:
            center = (target, *(a + b for a, b in zip(goal, correction, strict=True)))
            v, lower = support_cut(x, y, center, diagonal, cap, stats)
            if v is None:
                break
            bounds.append(lower)
        if len(bounds) == len(candidates):
            stats["pooled_hull_cuts"] += 1
            stats["skipped_original_pairs"] += sum(hi - lo for _, lo, hi, _ in records)
            stats["safe_enlargement_pairs"] += len(left_keys) * len(right_keys)
            if example is None:
                example = {
                    "left": left_keys, "right": right_keys, "cap": cap,
                    "minimum_separator": str(min(bounds)),
                }
    return dict(stats), example


def replay(p, omega, support_cap, expected, pooled=False):
    n = 16
    powers = [pow(omega, i, p) for i in range(n)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    grade = min(map(energy, native_rows(p, powers))) - 1
    digits = [(1,)] + [tuple(range(-isqrt(grade), isqrt(grade) + 1))] * (n - 1)
    graph, sink = digit_graph(raw, grade, 1, 0, 0, 0, digits)
    tape = SnappedHistogram(graph, sink, 1, support_cap)

    def finish(middle, left, right, target):
        j = len(next(iter(left.values()))[1])
        kernel = CarryKernel(raw[j:j + len(middle)])
        count, word = None, None
        for axes in (2, 4):
            targets, work, example, hole = preflight(kernel, middle, left, right, target, axes)
            count, word, metrics = reconstruct(kernel, middle, left, right, target, targets, 256)
            print(f"p={p} axes={axes} count={count} hull={work} final={dict(metrics)}")
            print(f"  actual_separator={example} actual_convex_hole={hole}")
            assert count == expected and not metrics["geometry_refused"]
            if pooled:
                tables, example = pooled_preflight(kernel, middle, left, right, target, axes)
                print(f"  pooled={tables} actual_two_sided={example}")
        return count, word, {}

    count, word, _ = contact_join(tape, 0, 250, support_cap, finish_gap=finish)
    assert count == expected and dot(raw, word) == 0 and dot(powers, word) % p == 0
    actual = [
        z for z in SplitBall(p, powers, grade).fiber(0, grade)
        if z[0] == 1 and energy(z) == grade and dot(raw, z) == 0
    ]
    assert len(actual) == count and word in actual


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pooled", action="store_true")
    args = parser.parse_args()
    origin = (0, 0)
    witness, lower = support_cut(((2, 0), (0, 2)), ((2, 0), (0, 2)), origin, (1, 1), 5, Counter())
    assert witness is not None and lower == 8
    replay(4166689, 3129791, 256, 1, args.pooled)
    replay(47809, 21588, 128, 4, args.pooled)
