#!/usr/bin/env python3
"""Rank and unrank a rounded rational ellipsoid in a product of progressions."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import isqrt, lcm
from random import Random


def ceil_div(a, b):
    return -((-a) // b)


@dataclass(frozen=True)
class Axis:
    offset: int
    stride: int
    low: int
    high: int

    def __post_init__(self):
        if self.stride <= 0 or self.low > self.high:
            raise ValueError("invalid progression")

    def value(self, k):
        return self.offset + self.stride * k

    def interval(self, max_abs):
        low = max(self.low, ceil_div(-max_abs - self.offset, self.stride))
        high = min(self.high, (max_abs - self.offset) // self.stride)
        return (low, high) if low <= high else None

    def min_square(self):
        k = (-self.offset) // self.stride
        return min(self.value(min(max(i, self.low), self.high)) ** 2
                   for i in (k, k + 1))


class RoundedCell:
    def __init__(self, weights, cap, axes):
        self.axes = tuple(axes)
        if not axes or len(weights) != len(axes) or min(weights) <= 0:
            raise ValueError("expected one positive weight per coordinate")
        quantities = list(map(Fraction, (*weights, cap)))
        scale = lcm(*(v.denominator for v in quantities))
        self.weights = [int(v * scale) for v in quantities[:-1]]
        self.cap = int(quantities[-1] * scale)
        minimum = [axis.min_square() for axis in axes]
        baseline = sum(w * s for w, s in zip(self.weights, minimum))
        residual = self.cap - baseline
        self.limit = 4 * len(axes) ** 2 if residual > 0 else 0
        self.bands = []
        for axis, weight, min_square in zip(axes, self.weights, minimum):
            bands = []
            previous = None
            if residual >= 0:
                for cost in range(self.limit + 1):
                    excess = (((cost + 1) * residual - 1) //
                              (self.limit * weight)) if residual else 0
                    current = axis.interval(isqrt(min_square + excess))
                    assert current is not None
                    low, high = current
                    if previous is None:
                        bands.append((cost, low, high))
                    else:
                        left, right = previous
                        if low < left:
                            bands.append((cost, low, left - 1))
                        if high > right:
                            bands.append((cost, right + 1, high))
                    previous = current
            self.bands.append(bands)
        self.tables = [None] * len(axes) + [[1] * (self.limit + 1)]
        self.transitions = 0
        for i in reversed(range(len(axes))):
            counts = [0] * (self.limit + 1)
            for cost, low, high in self.bands[i]:
                for left in range(cost, self.limit + 1):
                    counts[left] += (high - low + 1) * self.tables[i + 1][left - cost]
                    self.transitions += 1
            self.tables[i] = counts
        self.count = self.tables[0][self.limit]

    def exact(self, word):
        return sum(w * y * y for w, y in zip(self.weights, word)) <= self.cap

    def unrank(self, index):
        if not 0 <= index < self.count:
            raise IndexError(index)
        left = self.limit
        word = []
        for i, axis in enumerate(self.axes):
            for cost, low, high in self.bands[i]:
                if cost > left:
                    break
                suffix = self.tables[i + 1][left - cost]
                block = (high - low + 1) * suffix
                if index >= block:
                    index -= block
                    continue
                offset, index = divmod(index, suffix)
                word.append(axis.value(low + offset))
                left -= cost
                break
            else:
                raise AssertionError("incomplete suffix table")
        assert len(word) == len(self.axes) and index == 0
        return tuple(word)

    def rank(self, word):
        if len(word) != len(self.axes):
            raise ValueError("dimension mismatch")
        index, left = 0, self.limit
        for i, (axis, y) in enumerate(zip(self.axes, word)):
            k, residue = divmod(y - axis.offset, axis.stride)
            if residue:
                raise ValueError("outside progression")
            for cost, low, high in self.bands[i]:
                if cost > left:
                    raise ValueError("outside rounded ball")
                suffix = self.tables[i + 1][left - cost]
                if low <= k <= high:
                    index += (k - low) * suffix
                    left -= cost
                    break
                index += (high - low + 1) * suffix
            else:
                raise ValueError("outside progression or budget")
        return index


def signed_cell(weights, cap, i):
    d = len(weights)
    width = 4 * d
    bounds = [isqrt((width + 1) * cap // (width * w)) for w in weights]
    axes = [Axis(0, 1, -end, end) for end in bounds]
    threshold = 1 + isqrt((cap - 1) // (width * weights[i]))
    if threshold > bounds[i]:
        return None
    axes[i] = Axis(0, 1, threshold, bounds[i])
    return RoundedCell(weights, cap, axes)


def check_small_cells():
    rng = Random(42)
    checked = 0
    for _ in range(60):
        d = rng.randrange(1, 5)
        axes = [Axis(rng.randrange(-3, 4), rng.randrange(1, 5),
                     -rng.randrange(4), rng.randrange(4)) for _ in range(d)]
        weights = [Fraction(rng.randrange(1, 12), rng.randrange(1, 5)) for _ in axes]
        cap = Fraction(rng.randrange(70), rng.randrange(1, 5))
        cell = RoundedCell(weights, cap, axes)
        exact = {word for word in product(*[[a.value(k) for k in range(a.low, a.high + 1)]
                                            for a in axes]) if cell.exact(word)}
        decoded = set()
        for index in range(cell.count):
            word = cell.unrank(index)
            assert cell.rank(word) == index
            decoded.add(word)
        assert len(decoded) == cell.count and exact <= decoded
        assert cell.count <= (3 * d + 1) * len(exact)
        checked += len(decoded)
    tie = RoundedCell([1], 1, [Axis(1, 2, -5, 5)])
    assert {tie.unrank(i) for i in range(tie.count)} == {(-1,), (1,)}
    print(f"60 small rational cells: {checked} rank/unrank checks; zero-residual tie passed")


def check_wide_cell():
    weights = (3, 2**114 + 11, 2**115 + 9)
    cap = 2**120 + 389
    axes = (Axis(5, 7, -2**70, 2**70), Axis(-3, 2, -32, 32), Axis(2, 5, -7, 6))
    cell = RoundedCell(weights, cap, axes)
    exact = 0
    for k, h in product(range(-32, 33), range(-7, 7)):
        remainder = cap - weights[1] * axes[1].value(k)**2 - weights[2] * axes[2].value(h)**2
        if remainder < 0:
            continue
        span = axes[0].interval(isqrt(remainder // weights[0]))
        if span:
            exact += span[1] - span[0] + 1
    assert 0 < exact <= cell.count <= 10 * exact
    rng = Random(901)
    probes = [0, cell.count - 1] + [rng.randrange(cell.count) for _ in range(200)]
    assert all(cell.rank(cell.unrank(i)) == i for i in probes)
    print(f"wide progression: rounded={cell.count}, exact={exact}, "
          f"bands={sum(map(len, cell.bands))}, count updates={cell.transitions}, "
          f"{len(probes)} inversions, independent exact count from 910 short-axis pairs")


def two_gate_records(word):
    # At this fixture's coarse cap all absolute digits are 0 or 1.
    # The exact-cap Boolean function there is NAND(OR(b0,b1),b2).
    b0, b1, b2 = map(abs, word)
    assert max(b0, b1, b2) <= 1
    for first0, first1 in product(range(2), repeat=2):
        output = first0 | first1
        for second0, second1 in ((0, 0), (0, 1), (1, 0)):
            yield (first0 - b0, first1 - b1, second0 - output, second1 - b2)


def check_collisions(weights, row, modulus, cap, *, actual_circuit):
    d = len(row)
    physical_box = [range(-isqrt(cap // w), isqrt(cap // w) + 1) for w in weights]
    energy = lambda word: sum(w * x*x for w, x in zip(weights, word))
    native = lambda word: sum(a*x for a, x in zip(row, word)) % modulus == 0
    affordable = [x for x in product(*physical_box) if any(x) and native(x) and energy(x) <= cap]
    assert affordable and all(energy(x) == cap for x in affordable)
    bounds = [isqrt((4*d+1)*cap // (4*d*w)) for w in weights]
    slack = ceil_div(sum(abs(a)*m for a, m in zip(row, bounds)), modulus)
    title = "two-gate verifier" if actual_circuit else "synthetic faults"
    print(f"{title}: cap={cap}, independently verified minima={affordable}, slack +/-{slack}")
    for i in range(d):
        cell = signed_cell(weights, cap, i)
        if cell is None:
            continue
        words = [cell.unrank(j) for j in range(cell.count)]
        assert all(cell.rank(w) == j for j, w in enumerate(words))
        exact = sum(map(cell.exact, words))
        table = defaultdict(list)
        for sign in (1, -1):
            for word in words:
                y = tuple(sign * z for z in word)
                if actual_circuit:
                    faults = list(two_gate_records(y))
                    zero = (0,)*4
                    assert len(set(faults)) == 12 and ((zero in faults) == cell.exact(y))
                else:
                    faults = [(1,), (2,)] + ([(0,)] if cell.exact(y) else [])
                    zero = (0,)
                for fault in faults:
                    for k in (range(-slack, slack + 1) if sign == 1 else (0,)):
                        key = (tuple(z % 2 for z in y),
                               sum(a*z for a, z in zip(row, y)) - 2*modulus*k,
                               fault if sign == 1 else zero, fault if sign == -1 else zero)
                        table[key].append((sign, y, k))
        doubles = [records for records in table.values() if len(records) >= 2]
        assert all(len(records) == 2 and records[0][0] == 1 and records[1][0] == -1 and
                   records[0][1] == tuple(-z for z in records[1][1]) for records in doubles)
        assert {records[0][1] for records in doubles} == set(affordable).intersection(words)
        print(f"  chart {i}: rounded/exact={cell.count}/{exact}, count updates={cell.transitions}, "
              f"records={sum(map(len, table.values()))}, distinct labels={len(table)}, doubles={len(doubles)}")


if __name__ == "__main__":
    check_small_cells()
    check_wide_cell()
    h = 2**96
    check_collisions((h+1, h+3, h+11), (1, 4, 7), 13, 5*h+45, actual_circuit=False)
    check_collisions((100, 101, 103), (3, 2, 1), 5, 201, actual_circuit=True)
