"""Price a fixed native raw carry by an exact affine ellipsoid.

The HNF transformation supplies an integral lift and the full kernel.
After Babai recentering and rational Gram–Schmidt, the affine squared norm
is its orthogonal minimum plus sum_i q_i (z_i-c_i(z_>i))**2. For c_i=a/d,
the interval uses isqrt(floor(R*d*d/q_i)); all boundaries are exact.
If 4R is below every q_i, each suffix digit must be its nearest integer.

Each opened ellipsoid node costs polynomial rational bit work. A capped
run may return genuine words but cannot certify emptiness when it refuses.
For the middle bridge, the raw range and modular support are necessary
conditions conditioned on both exact boundary vertices. The bitset pass
costs O(M) bits per processed arc per left vertex. Indexed right-key probes
only report pairs in the correct raw interval and in an attained residue.
One kernel serves all reported pairs, with one affine solve per distinct
(middle grade, raw target). Every reported word is checked on the actual
trimmed middle graph before its boundary multiplicities are counted.
"""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt
from typing import NamedTuple

from congruence_dither_anchors import ball, dot, energy, native_rows
from flint import fmpz_mat


def centered_integers(lo, hi, numerator, denominator):
    """Visit by distance to numerator/denominator, without sorting the interval."""
    left = min(hi, numerator // denominator)
    right = max(lo, left + 1)
    while left >= lo or right <= hi:
        if right > hi or (
            left >= lo
            and numerator - denominator * left <= denominator * right - numerator
        ):
            yield left
            left -= 1
        else:
            yield right
            right += 1


def rational_interval(center, radius_squared):
    """The integral points of (z-center)^2 <= radius_squared."""
    assert radius_squared >= 0
    a, d = center.numerator, center.denominator
    radius = isqrt(int(radius_squared * d * d))
    return -((radius - a) // d), (a + radius) // d


class CarryKernel:
    def __init__(self, coefficients):
        self.coefficients = tuple(coefficients)
        self.raw_square = energy(self.coefficients)
        if not self.raw_square:
            raise ValueError("the affine carry row must be nonzero")
        column = fmpz_mat([[value] for value in self.coefficients])
        hnf, transform = column.hnf(transform=True)
        self.divisor = int(hnf[0, 0])
        assert self.divisor > 0 and not any(
            hnf[i, 0] for i in range(1, len(self.coefficients))
        )
        rows = transform.tolist()
        self.lift = tuple(map(int, rows[0]))
        self.basis = []
        if len(rows) > 1:
            reduced = fmpz_mat(rows[1:]).lll(delta=0.99, eta=0.51, gram="exact")
            self.basis = [tuple(map(int, row)) for row in reduced.tolist()]
        self.orthogonal, self.squares, self.mu = [], [], []
        for row in self.basis:
            vector = tuple(map(Fraction, row))
            projection = []
            for earlier, square in zip(self.orthogonal, self.squares):
                scale = dot(row, earlier) / square
                projection.append(scale)
                vector = tuple(x - scale * y for x, y in zip(vector, earlier))
            self.orthogonal.append(vector)
            self.squares.append(energy(vector))
            self.mu.append(projection)

    def nearest(self, target):
        """Babai's nearest-plane representative, with exact rational rounding."""
        assert target % self.divisor == 0
        origin = tuple(x * (target // self.divisor) for x in self.lift)
        for row, orthogonal, square in reversed(
            list(zip(self.basis, self.orthogonal, self.squares))
        ):
            shift = round(-dot(orthogonal, origin) / square)
            origin = tuple(x + shift * y for x, y in zip(origin, row))
        return origin

    def solve(self, target, budget, node_cap=None):
        stats = {"nodes": 0, "first": None, "complete": True}
        if (
            budget < 0
            or target % self.divisor
            or target * target > budget * self.raw_square
        ):
            return [], stats
        origin = self.nearest(target)
        stats["origin_square"] = energy(origin)
        orthogonal_square = Fraction(target * target, self.raw_square)
        allowance = budget - orthogonal_square
        if not self.squares or 4 * allowance < min(self.squares):
            # In every suffix coordinate there is at most one legal digit,
            # and it must be the nearest-plane digit. This is an emptiness
            # proof if the representative already exceeds the cap.
            stats["nearest_only"] = True
            if stats["origin_square"] <= budget:
                stats["first"] = 0
                return [origin], stats
            return [], stats
        projections = [
            dot(v, origin) / d for v, d in zip(self.orthogonal, self.squares)
        ]
        assert orthogonal_square == energy(origin) - sum(
            d * c * c for d, c in zip(self.squares, projections)
        )
        coordinates = [0] * len(self.basis)
        solutions = []

        def visit(i, remaining):
            if node_cap is not None and stats["nodes"] >= node_cap:
                stats["complete"] = False
                return
            stats["nodes"] += 1
            if i < 0:
                word = tuple(
                    x + dot(coordinates, col)
                    for x, col in zip(origin, zip(*self.basis))
                )
                assert energy(word) <= budget and dot(self.coefficients, word) == target
                if stats["first"] is None:
                    stats["first"] = stats["nodes"]
                solutions.append(word)
                return
            center = -projections[i] - sum(
                self.mu[j][i] * coordinates[j] for j in range(i + 1, len(self.basis))
            )
            lo, hi = rational_interval(center, remaining / self.squares[i])
            for z in centered_integers(lo, hi, center.numerator, center.denominator):
                coordinates[i] = z
                visit(i - 1, remaining - self.squares[i] * (z - center) ** 2)
                if not stats["complete"]:
                    return

        visit(len(self.basis) - 1, allowance)
        return solutions, stats


def literal_audit(coefficients, target, budget):
    """Independent Cartesian half-ball count, grouped by exact raw sum and energy."""
    midpoint = len(coefficients) // 2
    left, right = coefficients[:midpoint], coefficients[midpoint:]
    scores = defaultdict(Counter)
    points = [0, 0]
    for grade, word in ball(len(left), budget):
        scores[dot(left, word)][grade] += 1
        points[0] += 1
    result = Counter()
    for grade, word in ball(len(right), budget):
        for other, count in scores.get(target - dot(right, word), {}).items():
            if grade + other <= budget:
                result[grade + other] += count
        points[1] += 1
    return result, tuple(points)


def next_digit_witness(coefficients, target, budget):
    """Try one Babai representative in each literal next-digit section."""
    kernel = CarryKernel(coefficients[1:])
    trial = 0
    for digit in range(-isqrt(budget), isqrt(budget) + 1):
        rhs = target - digit * coefficients[0]
        if rhs % kernel.divisor:
            continue
        trial += 1
        word = digit, *kernel.nearest(rhs)
        if energy(word) <= budget:
            assert dot(word, coefficients) == target
            return word, trial
    return None, trial


def power_prefix(keys, degree):
    """Prefix sums of integer powers, including the zeroth power."""
    sums = [[0] for _ in range(degree + 1)]
    for key in keys:
        power = 1
        for column in sums:
            column.append(column[-1] + power)
            power *= key
    return sums


class AngularIndex:
    """Report points in a raw-key interval and a cyclic angular interval."""

    def __init__(self, keys, multiplier, denominator, moment_degree=None):
        self.keys = keys
        self.denominator = denominator
        self.size = 1 << (len(keys) - 1).bit_length()
        self.tree = [[] for _ in range(2 * self.size)]
        for i, key in enumerate(keys):
            node = self.size + i
            while node:
                self.tree[node].append((multiplier * key % denominator, key))
                node //= 2
        for points in self.tree:
            points.sort()
        self.moment_table = (
            None
            if moment_degree is None
            else [
                power_prefix((key for _, key in points), moment_degree)
                for points in self.tree
            ]
        )

    def slices(self, low, high, center, radius):
        denominator = self.denominator
        center %= denominator
        if 2 * radius + 1 >= denominator:
            angular = [(0, denominator - 1)]
        elif center < radius:
            angular = [
                (0, center + radius),
                (denominator + center - radius, denominator - 1),
            ]
        elif center + radius >= denominator:
            angular = [
                (0, center + radius - denominator),
                (center - radius, denominator - 1),
            ]
        else:
            angular = [(center - radius, center + radius)]
        left = self.size + bisect_left(self.keys, low)
        right = self.size + bisect_right(self.keys, high)
        while left < right:
            nodes = []
            if left % 2:
                nodes.append(left)
                left += 1
            if right % 2:
                right -= 1
                nodes.append(right)
            for node in nodes:
                points = self.tree[node]
                for a, b in angular:
                    start = bisect_left(points, a, key=lambda point: point[0])
                    stop = bisect_right(points, b, key=lambda point: point[0])
                    if start < stop:
                        yield node, start, stop
            left //= 2
            right //= 2

    def query(self, low, high, center, radius):
        for node, start, stop in self.slices(low, high, center, radius):
            for _, key in self.tree[node][start:stop]:
                yield key

    def moments(self, low, high, center, radius):
        moments = [0] * len(self.moment_table[0])
        for node, start, stop in self.slices(low, high, center, radius):
            for j, counts in enumerate(self.moment_table[node]):
                moments[j] += counts[stop] - counts[start]
        return moments


class BoundaryBox(NamedTuple):
    front: tuple
    end: tuple
    keys: list
    low: int
    high: int
    angular_index: AngularIndex | None
    center: int
    radius: int


def boundary_boxes(
    middle, forward, backward, target, modulus, stats, angular=None, moment_degree=None
):
    """Screen both exact frontiers using attainable middle residues and extrema."""
    from snapped_halfspace_histograms import Hull, include

    left, right = defaultdict(list), defaultdict(lambda: defaultdict(list))
    for vertex, score in forward:
        left[vertex].append(score)
    divisor = angular[3] if angular else 1
    for vertex, score in sorted(backward):
        right[vertex][score % modulus, score % divisor].append(score)
    angular_indexes = {}
    if angular:
        multiplier, denominator, square, _ = angular
        angular_indexes = {
            (vertex, residue): AngularIndex(
                keys, multiplier, denominator, moment_degree
            )
            for vertex, table in right.items()
            for residue, keys in table.items()
        }
    mask = (1 << modulus) - 1
    for vertex, scores in left.items():
        tables = {vertex: (Hull(0, 0, 0), 1)}
        for layer in middle:
            following = {}
            for u, (hull, bits) in tables.items():
                for v, _, weight in layer.get(u, ()):
                    old_hull, old_bits = following.get(v, (None, 0))
                    k = weight % modulus
                    rotated = ((bits << k) | (bits >> (modulus - k))) & mask
                    following[v] = include(old_hull, hull, weight), old_bits | rotated
                    stats["arc_bitsets"] += 1
            tables = following
        for end, (hull, bits) in tables.items():
            for score in scores:
                for key_residues, keys in right.get(end, {}).items():
                    stats["indexed_probes"] += 1
                    residue, div_residue = key_residues
                    if (target - score - div_residue) % divisor:
                        continue
                    if not (bits >> ((target - score - residue) % modulus) & 1):
                        continue
                    low, high = target - score - hull.high, target - score - hull.low
                    if angular:
                        cap = end[0] - vertex[0]
                        radius = isqrt(int(cap * denominator * denominator / square))
                        center = multiplier * (target - score)
                        stats["angular_queries"] += 1
                        index = angular_indexes[end, key_residues]
                    else:
                        index, center, radius = None, 0, 0
                    yield BoundaryBox(
                        (vertex, score), end, keys, low, high, index, center, radius
                    )


def boundary_ranges(middle, forward, backward, target, modulus, stats, angular=None):
    for box in boundary_boxes(
        middle, forward, backward, target, modulus, stats, angular
    ):
        if box.angular_index is not None:
            result = box.angular_index.query(box.low, box.high, box.center, box.radius)
        else:
            result = box.keys[
                bisect_left(box.keys, box.low) : bisect_right(box.keys, box.high)
            ]
        for key in result:
            stats["pairs"] += 1
            yield box.front, (box.end, key)


def bridge_count(
    raw, middle, forward, backward, target, modulus, node_cap, use_angular=False
):
    """Price surviving named slices with one reusable middle kernel."""
    dimension = len(next(iter(forward.values()))[1])
    midcoeffs = raw[dimension : dimension + len(middle)]
    assert all(
        weight == coefficient * digit
        for coefficient, layer in zip(midcoeffs, middle, strict=True)
        for moves in layer.values()
        for _, digit, weight in moves
    )
    kernel = CarryKernel(midcoeffs)
    angular = None
    if use_angular and kernel.squares:
        square = kernel.squares[-1]
        slope = dot(kernel.lift, kernel.orthogonal[-1]) / square
        angular = (
            slope.numerator,
            slope.denominator * kernel.divisor,
            square,
            kernel.divisor,
        )
    transitions = [
        {
            (tail, digit): head
            for tail, moves in layer.items()
            for head, digit, _ in moves
        }
        for layer in middle
    ]
    counts = Counter()
    memo = {}
    total, witness = 0, None
    for front, back in boundary_ranges(
        middle, forward, backward, target, modulus, counts, angular
    ):
        a, b = front[0], back[0]
        budget, rhs = b[0] - a[0], target - front[1] - back[1]
        if (budget, rhs) not in memo:
            words, stats = kernel.solve(rhs, budget, node_cap)
            memo[budget, rhs] = words
            counts["geometry_nodes"] += stats["nodes"]
            counts["geometry_refused"] += not stats["complete"]
            counts["nearest_only"] += stats.get("nearest_only", False)
            counts["geometry_targets"] += 1
        for word in memo[budget, rhs]:
            if energy(word) != budget:
                continue
            v = a
            for digit, edges in zip(word, transitions, strict=True):
                v = edges.get((v, digit))
                if v is None:
                    break
            if v == b:
                lc, prefix = forward[front]
                rc, reversed_suffix = backward[back]
                total += lc * rc
                witness = (*prefix, *word, *reversed(reversed_suffix))
                assert dot(witness, raw) == target
    counts["min_gs_square"] = str(min(kernel.squares, default=0))
    return (None if counts["geometry_refused"] else total), witness, dict(counts)


def contact_control(raw, grade, bridge=False, angular=False):
    from snapped_halfspace_histograms import SnappedHistogram, digit_graph
    from threshold_contact_join import contact_join, prepare_contact

    cap, support_cap = 250, 256
    alphabet = tuple(range(-isqrt(grade), isqrt(grade) + 1))
    graph, sink = digit_graph(
        raw, grade, 1, 0, 0, 0, [(1,)] + [alphabet] * (len(raw) - 1)
    )
    tape = SnappedHistogram(graph, sink, 1, support_cap)
    catalogue, updates = prepare_contact(tape, support_cap)

    def stop(middle, forward, backward, target):
        return None, None, {"boundary_records": (len(forward), len(backward))}

    count, _, stats = contact_join(
        tape, 0, cap, support_cap, catalog=catalogue, finish_gap=stop
    )
    assert count is None
    keys = (
        "gap_boundaries",
        "boundary_records",
        "arc_attempts",
        "renewal_support_updates",
    )
    print(
        f"contact_refused cap={cap} support_updates={updates} "
        f"{ {key: stats[key] for key in keys} }"
    )
    if bridge or angular:

        def finish(middle, forward, backward, target):
            return bridge_count(
                raw, middle, forward, backward, target, 8192, 32, angular
            )

        count, word, stats = contact_join(
            tape, 0, cap, support_cap, catalog=catalogue, finish_gap=finish
        )
        assert count == 1 and energy(word) == grade
        independent, _ = literal_audit(raw[1:], -raw[0], grade - 1)
        assert count == independent[grade - 1]
        keys = (
            "arc_bitsets",
            "indexed_probes",
            "pairs",
            "geometry_targets",
            "geometry_nodes",
            "geometry_refused",
            "nearest_only",
            "min_gs_square",
        )
        if angular:
            keys += ("angular_queries",)
        print(
            f"conditional_bridge modulus=8192 angular={angular} count={count} "
            f"{ {key: stats[key] for key in keys} } word={word}"
        )


def replay(contact=False, block=False, bridge=False, angular=False):
    n, p, omega = 16, 4166689, 3129791
    powers = [pow(omega, i, p) for i in range(n)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    upper = min(map(energy, native_rows(p, powers)))
    grade = upper - 1
    assert grade == 14 and pow(omega, n, p) == p - 1
    print(f"p={p} omega={omega} input_lll_upper={upper} cap={grade} raw_carry=0")
    if contact or bridge or angular:
        contact_control(raw, grade, bridge, angular)
    kernel = CarryKernel(raw[1:])
    print(
        f"tail_divisor={kernel.divisor} rank={len(kernel.basis)} "
        f"basis_squares={tuple(map(energy, kernel.basis))}"
    )
    for value in range(1, isqrt(grade) + 1):
        budget = grade - value * value
        words, stats = kernel.solve(-value * raw[0], budget)
        assert stats["complete"] and len(set(words)) == len(words)
        powers_count, audited = literal_audit(raw[1:], -value * raw[0], budget)
        assert Counter(map(energy, words)) == powers_count
        assert all(
            dot((value, *word), raw) == 0 and dot((value, *word), powers) % p == 0
            for word in words
        )
        print(
            f"pivot={value} affine={stats} audited_halves={audited} "
            f"energy_counts={dict(sorted((e + value * value, c) for e, c in powers_count.items()))}"
        )
        if words:
            print(f"  witness={(value, *words[0])}")
    if block:
        words, stats = kernel.solve(-raw[0], grade - 1, node_cap=32)
        assert not stats["complete"] and not words
        word, trials = next_digit_witness(raw[1:], -raw[0], grade - 1)
        assert word is not None and energy(word) + 1 == grade
        print(
            f"capped_affine={stats} next_digit_rank=13 babai_trials={trials} "
            f"witness={(1, *word)}"
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--contact-control", action="store_true")
    parser.add_argument("--short-block", action="store_true")
    parser.add_argument("--conditional-bridge", action="store_true")
    parser.add_argument("--angular-bridge", action="store_true")
    args = parser.parse_args()
    replay(
        args.contact_control,
        args.short_block,
        args.conditional_bridge,
        args.angular_bridge,
    )
