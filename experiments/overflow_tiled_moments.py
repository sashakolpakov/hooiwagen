"""Price every occupied exact raw-key tile at a paid native overflow."""

import argparse
from collections import Counter
from fractions import Fraction
from heapq import heappop, heappush
from itertools import count

from congruence_dither_anchors import SplitBall, energy
from overflow_regression_cuts import first_overflow, terminal_targets, translated


def normalized_edges(edges, prime, scale):
    rows = []
    for layer in edges:
        row = []
        for source, dest, digit, err in layer:
            key, leftover = divmod(err + prime * (dest[1] - source[1]), scale)
            assert not leftover
            row.append((source, dest, digit, key))
        rows.append(row)
    return rows


class RangeTape:
    def __init__(self, edges, first, last, end, sign, degree):
        self.first, self.last = first, last
        self.degree = degree
        self.outgoing = {}
        self.suffix = {(last, end): (0, 0, [1] + [0] * degree)}
        for site in range(last - 1, first - 1, -1):
            for source, dest, digit, raw in edges[site]:
                out = site + 1, dest
                if out not in self.suffix:
                    continue
                here = site, source
                shift = sign * raw
                self.outgoing.setdefault(here, []).append((out, digit, shift))
                lo, hi, tail = self.suffix[out]
                scores = translated(tail, shift)
                lo, hi = lo + shift, hi + shift
                if here in self.suffix:
                    old_low, old_high, old_scores = self.suffix[here]
                    lo, hi = min(lo, old_low), max(hi, old_high)
                    scores = [x + y for x, y in zip(scores, old_scores)]
                self.suffix[here] = lo, hi, scores
        self.population = {}
        for node in self.suffix:
            self.population[node] = 1 + sum(
                self.population[out] for out, _, _ in self.outgoing.get(node, ())
            )
        self.loads = {}

    def load(self, root, width):
        if width in self.loads:
            return Fraction(self.loads[width][root], width)
        numerators = {}
        for node in self.suffix:
            low, high, _ = self.suffix[node]
            numerators[node] = min(width, high - low) + sum(
                numerators[out] for out, _, _ in self.outgoing.get(node, ())
            )
        self.loads[width] = numerators
        return Fraction(numerators[root], width)

    def tiles(self, root, offset, width, shift, work):
        buckets = {}

        def visit(node, reading):
            work["range_visits"] += 1
            low, high, moments = self.suffix[node]
            first = (reading + low - shift) // width
            last = (reading + high - shift) // width
            if first == last:
                work["cylinders"] += 1
                center = shift + first * width
                values = translated(moments, reading - center)
                if first in buckets:
                    values = [x + y for x, y in zip(values, buckets[first])]
                buckets[first] = values
                return
            work["straddlers"] += 1
            for out, _, addend in self.outgoing[node]:
                visit(out, reading + addend)

        if root in self.suffix:
            visit(root, offset)
        return buckets

    def range_query(self, node, reading, low, high, work):
        """Obtain moments about the lower endpoint under fixed physical pins."""
        work["prefix_range_visits"] += 1
        left, right, moments = self.suffix[node]
        if reading + right < low or reading + left > high:
            return [0] * (self.degree + 1)
        if low <= reading + left and reading + right <= high:
            return translated(moments, reading - low)
        total = [0] * (self.degree + 1)
        for out, _, addend in self.outgoing[node]:
            values = self.range_query(out, reading + addend, low, high, work)
            total = [x + y for x, y in zip(total, values)]
        return total

    def read_fibre(self, root, offset, low, high, indicator, work):
        def visit(node, reading, word):
            moments = self.range_query(node, reading, low, high, work)
            count = sum(p * m for p, m in zip(indicator, moments))
            assert count >= 0 and count.denominator == 1
            if not count:
                return
            if node[0] == self.last:
                assert count == 1
                yield word
                return
            for out, digit, addend in self.outgoing[node]:
                yield from visit(out, reading + addend, word + (digit,))

        return visit(root, offset, ())


class TileCursor:
    def __init__(self, tape, root, offset, work):
        self.tape = tape
        self.work = work
        self.pending = []
        self.serials = count()
        self.push(root, offset)

    def push(self, node, reading):
        low, high, _ = self.tape.suffix[node]
        heappush(
            self.pending,
            (reading + low, next(self.serials), reading + high, node, reading),
        )
        self.work["heap_pushes"] += 1
        self.work["heap_peak"] = max(self.work["heap_peak"], len(self.pending))

    def split(self, node, reading):
        self.work["straddlers"] += 1
        for out, _, addend in self.tape.outgoing[node]:
            self.push(out, reading + addend)

    def next_tile(self, width, shift):
        first = self.pending[0][0]
        return (first - shift) // width

    def seek(self, lower):
        self.work["successor_queries"] += 1
        while self.pending and self.pending[0][0] < lower:
            _, _, upper, node, reading = heappop(self.pending)
            self.work["heap_pops"] += 1
            if upper < lower:
                self.work["discarded_cylinders"] += 1
                continue
            self.split(node, reading)

    def take(self, lower, upper):
        total = [0] * (self.tape.degree + 1)
        while self.pending and self.pending[0][0] <= upper:
            low, _, high, node, reading = heappop(self.pending)
            self.work["heap_pops"] += 1
            assert low >= lower
            if high > upper:
                self.split(node, reading)
            else:
                self.work["cylinders"] += 1
                moments = self.tape.suffix[node][2]
                total = [
                    a + b for a, b in zip(total, translated(moments, reading - lower))
                ]
        assert total[0]
        return total


def common_tiles(left, right, width, shift, work):
    while left.pending and right.pending:
        li, ri = left.next_tile(width, shift), right.next_tile(width, shift)
        if li < ri:
            left.seek(shift + ri * width)
            continue
        if ri < li:
            right.seek(shift + li * width)
            continue
        lower = shift + li * width
        upper = lower + width - 1
        work["matched_tile_queries"] += 1
        yield li, left.take(lower, upper), right.take(lower, upper)


def local_indicators(width):
    indicators = []
    for target in range(width):
        polynomial = [1]
        denominator = 1
        for i in range(width):
            if i == target:
                continue
            extended = [0] * (len(polynomial) + 1)
            for j, value in enumerate(polynomial):
                extended[j] -= i * value
                extended[j + 1] += value
            polynomial = extended
            denominator *= target - i
        indicators.append(tuple(Fraction(c, denominator) for c in polynomial))
    return indicators


def exact_tape_counts(raw, indicators):
    values = [sum(a * b for a, b in zip(mark, raw)) for mark in indicators]
    assert all(v >= 0 and v.denominator == 1 for v in values)
    assert sum(values) == raw[0]
    return [int(v) for v in values]


def audit_average(component, root, offset, width):
    observed = 0
    for shift in range(width):
        work = Counter()
        component.tiles(root, offset, width, shift, work)
        observed += work["straddlers"]
    assert Fraction(observed, width) == component.load(root, width)


def replay(n, prime, root, grade, cap, width, shift, lazy=False):
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    scale, live, errors, _, overflow = first_overflow(weights, prime, grade, cap)
    edges = normalized_edges(errors, prime, scale)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    indicators = local_indicators(width)
    result = set()
    work = Counter()
    expected = Fraction(0)
    reverse = [
        [(dest, source, digit, raw) for source, dest, digit, raw in row]
        for row in reversed(edges[:layer])
    ]
    left = RangeTape(reverse, 0, layer, (0, 0), 1, width - 1)
    work["suffix_states"] += len(left.suffix)
    right_cache = {}
    for terminal, target in terminal_targets(errors, prime, scale):
        offset, rem = divmod(target + prime * terminal[1], scale)
        assert not rem and offset % prime == 0
        if terminal not in right_cache:
            right_cache[terminal] = RangeTape(edges, layer, n, terminal, -1, width - 1)
            work["suffix_states"] += len(right_cache[terminal].suffix)
        right = right_cache[terminal]
        for bridge in sorted(live[layer]):
            lroot, rroot = (0, bridge), (layer, bridge)
            if lroot not in left.suffix or rroot not in right.suffix:
                continue
            work["charts"] += 1
            work["full_prefix_population"] += (
                left.population[lroot] + right.population[rroot]
            )
            before = left.suffix[lroot][2][0] * right.suffix[rroot][2][0]
            work["all_pairs"] += before
            expected += left.load(lroot, width) + right.load(rroot, width)
            if work["charts"] == 1:
                audit_average(left, lroot, 0, width)
                audit_average(right, rroot, offset, width)
            if lazy:
                joined = common_tiles(
                    TileCursor(left, lroot, 0, work),
                    TileCursor(right, rroot, offset, work),
                    width,
                    shift,
                    work,
                )
            else:
                l_tiles = left.tiles(lroot, 0, width, shift, work)
                r_tiles = right.tiles(rroot, offset, width, shift, work)
                work["one_side_tiles"] += len(l_tiles.keys() ^ r_tiles.keys())
                joined = (
                    (tile, l_tiles[tile], r_tiles[tile])
                    for tile in sorted(l_tiles.keys() & r_tiles.keys())
                )
            for tile, lv, rv in joined:
                work["common_tiles"] += 1
                work["retained_pairs"] += lv[0] * rv[0]
                left_counts = exact_tape_counts(lv, indicators)
                right_counts = exact_tape_counts(rv, indicators)
                center = shift + tile * width
                end = center + width - 1
                for i, (a, b) in enumerate(zip(left_counts, right_counts)):
                    if not a or not b:
                        continue
                    work["matched_pairs"] += a * b
                    work["matched_keys"] += 1
                    first = list(
                        left.read_fibre(lroot, 0, center, end, indicators[i], work)
                    )
                    second = list(
                        right.read_fibre(
                            rroot, offset, center, end, indicators[i], work
                        )
                    )
                    assert len(first) == a and len(second) == b
                    result.update(x[::-1] + y for x in first for y in second)
    truth = {
        word for word in SplitBall(prime, weights, grade).fiber(0, grade) if any(word)
    }
    assert result == truth and all(energy(word) == grade for word in result)
    print(
        prime,
        "overflow",
        scale,
        overflow,
        "tile width",
        width,
        "shift",
        shift,
        "lazy",
        lazy,
        "expected straddlers",
        float(expected),
        "verified words",
        len(result),
        dict(work),
        flush=True,
    )


class SuccessorCap(Exception):
    pass


class CappedQueries(Counter):
    def __init__(self, limit):
        super().__init__()
        self.limit = limit

    def __setitem__(self, key, value):
        if key == "successor_queries" and value > self.limit:
            raise SuccessorCap
        super().__setitem__(key, value)


def wide_control(widths, budget, shift=None):
    n, prime, root = 32, 79228162514264337593544297601, 10036722331269305444635444603
    grade, layer, bridge = 15, 16, (7, 0)
    assert grade ** (n // 2) < prime
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    scale, live, errors, _, overflow = first_overflow(weights, prime, grade, 16)
    terminal = grade, 0
    assert scale == 2 and bridge in live[layer]
    assert (terminal, 0) in set(terminal_targets(errors, prime, scale))
    edges = normalized_edges(errors, prime, scale)
    reverse = [
        [(dest, source, digit, raw) for source, dest, digit, raw in row]
        for row in reversed(edges[:layer])
    ]
    left = RangeTape(reverse, 0, layer, (0, 0), 1, 0)
    right = RangeTape(edges, layer, n, terminal, -1, 0)
    lroot, rroot = (0, bridge), (layer, bridge)
    print(
        "Empty cap",
        prime,
        grade,
        "overflow",
        scale,
        overflow,
        "child paths",
        left.suffix[lroot][2][0],
        right.suffix[rroot][2][0],
        "suffix states",
        len(left.suffix) + len(right.suffix),
        flush=True,
    )
    for width in widths:
        work = CappedQueries(budget)
        planned = left.load(lroot, width) + right.load(rroot, width)
        pairs = 0
        chosen = width // 2 if shift is None else shift % width
        try:
            for _, lm, rm in common_tiles(
                TileCursor(left, lroot, 0, work),
                TileCursor(right, rroot, 0, work),
                width,
                chosen,
                work,
            ):
                pairs += lm[0] * rm[0]
        except SuccessorCap:
            status = "capped"
        else:
            status = "finished"
        print(
            "width",
            width,
            "status",
            status,
            "planned splits",
            float(planned),
            "seen co-tiled pairs",
            pairs,
            dict(work),
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width", type=int, nargs="+", default=[1, 4, 16])
    parser.add_argument("--shift", type=int)
    parser.add_argument("--lazy", action="store_true")
    parser.add_argument(
        "--fixture", choices=("small", "medium", "wide"), default="small"
    )
    parser.add_argument("--successor-cap", type=int, default=50_000)
    args = parser.parse_args()
    if args.fixture == "wide":
        wide_control(args.width, args.successor_cap, args.shift)
        raise SystemExit
    fixtures = (
        ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100))
        if args.fixture == "small"
        else ((16, 47809, 21588, 8, 500),)
    )
    for fixture in fixtures:
        for width in args.width:
            assert width > 0
            shift = width // 2 if args.shift is None else args.shift % width
            replay(*fixture, width, shift, args.lazy)
