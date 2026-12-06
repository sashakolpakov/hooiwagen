"""Uniform rank/unrank for independent prime lines and one shared binary interval.

Each written row constrains one complete signed doubling cycle and the same
incomplete interval. The long case is a structured synthetic system of modular
checks. The output state consists of physical input bits satisfying those checks.
"""

from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from math import prod
from random import Random


@dataclass(frozen=True)
class Row:
    shared: int
    cycle: int
    target: int
    negative_bits: int = 0


def cycle_parameters(p):
    value = 2 % p
    length = 1
    while value not in (1, p - 1):
        value = 2 * value % p
        length += 1
    sign = 1 if value == 1 else -1
    baseline = ((1 << length) - sign) // p
    return length, sign, baseline


class CycleState:
    def __init__(self, p, shared_bits, shared_negative_bits, rows):
        self.p = p
        self.length, sign, baseline = cycle_parameters(p)
        self.interval = 1 << shared_bits
        self.cycle_size = 1 << self.length
        self.shared_negative_bits = shared_negative_bits
        self.rows = tuple(rows)
        self.stats = Counter()
        assert 0 <= shared_negative_bits < self.interval
        exceptional_cycle_residue = 0 if sign == 1 else p - 1
        constant = 1
        triggers = Counter()
        self.normal = []
        for row in self.rows:
            assert row.cycle % p and 0 <= row.negative_bits < self.cycle_size
            inv = pow(row.cycle, -1, p)
            adjusted = row.target + row.cycle * row.negative_bits + row.shared * shared_negative_bits
            intercept = inv * adjusted % p
            slope = -inv * row.shared % p
            self.normal.append((intercept, slope))
            if slope == 0:
                constant *= baseline + sign * (intercept == exceptional_cycle_residue)
            else:
                trigger = (exceptional_cycle_residue - intercept) * pow(slope, -1, p) % p
                triggers[trigger] += 1
                constant *= baseline
        self.baseline = constant
        # Store the change of multiplicity at each exceptional residue, then
        # price any initial t interval by period division and a binary search.
        self.residues = sorted(triggers)
        self.cumulative = [0]
        for residue in self.residues:
            k = triggers[residue]
            at_point = constant // (baseline**k) * (baseline + sign)**k
            self.cumulative.append(self.cumulative[-1] + at_point - constant)
        self.total = self.prefix(self.interval)

    def prefix(self, stop):
        assert 0 <= stop <= self.interval
        self.stats["weighted t-prefix prices"] += 1
        whole, tail = divmod(stop, self.p)
        return (stop * self.baseline + whole * self.cumulative[-1]
                + self.cumulative[bisect_right(self.residues, tail - 1)])

    def fiber(self, t):
        fibers = []
        for intercept, slope in self.normal:
            residue = (intercept + slope * t) % self.p
            size = (self.cycle_size - 1 - residue) // self.p + 1
            fibers.append((residue, size))
        self.stats["line fibers priced"] += len(fibers)
        return fibers

    def unrank(self, rank):
        if not 0 <= rank < self.total:
            raise ValueError("rank outside satisfying assignments")
        low, high = 0, self.interval
        while low + 1 < high:
            middle = (low + high) // 2
            if self.prefix(middle) <= rank:
                low = middle
            else:
                high = middle
        t = low
        remaining = rank - self.prefix(t)
        fibers = self.fiber(t)
        digits = []
        for row, (residue, size) in reversed(list(zip(self.rows, fibers))):
            remaining, k = divmod(remaining, size)
            digits.append((residue + self.p * k) ^ row.negative_bits)
        assert remaining == 0
        return (t ^ self.shared_negative_bits, *reversed(digits))

    def rank(self, raw):
        if len(raw) != len(self.rows) + 1 or not 0 <= raw[0] < self.interval:
            raise ValueError("invalid bit registers")
        t = raw[0] ^ self.shared_negative_bits
        within = 0
        for row, digit, (residue, size) in zip(self.rows, raw[1:], self.fiber(t)):
            if not 0 <= digit < self.cycle_size:
                raise ValueError("invalid cycle register")
            z = digit ^ row.negative_bits
            k, remainder = divmod(z - residue, self.p)
            if remainder or not 0 <= k < size:
                raise ValueError("unsatisfied line")
            within = size * within + k
        return self.prefix(t) + within

    def verify_written_bits(self, raw):
        # Evaluate signed columns directly, separately from mask normalization.
        shared = sum(((-1 if self.shared_negative_bits >> j & 1 else 1) << j)
                     for j in range(self.interval.bit_length() - 1) if raw[0] >> j & 1)
        for digit, row in zip(raw[1:], self.rows):
            cycle = sum(((-1 if row.negative_bits >> j & 1 else 1) << j)
                        for j in range(self.length) if digit >> j & 1)
            if (row.shared * shared + row.cycle * cycle - row.target) % self.p:
                return False
        return True


def small_audit():
    cases = [
        (3, 3, 5, [Row(2, 2, 1, 1), Row(1, 1, 0)]),
        (5, 4, 6, [Row(1, 2, 4, 3), Row(-2, 1, 1, 2)]),
        (5, 2, 0, [Row(0, 1, 4)]),
        (7, 5, 19, [Row(4, 3, 0, 2), Row(0, 6, 5, 7)]),
        (11, 3, 2, [Row(6, 10, 8, 29), Row(1, 3, 10, 4)]),
        (13, 3, 1, [Row(5, 4, 2, 17), Row(-2, 11, 7, 45)]),
    ]
    scanned = satisfying = 0
    counts = []
    for p, shared_bits, mask, rows in cases:
        state = CycleState(p, shared_bits, mask, rows)
        brute = []
        histogram = Counter()
        for raw in product(range(state.interval), *[range(state.cycle_size) for _ in rows]):
            scanned += 1
            if state.verify_written_bits(raw):
                brute.append(raw)
                histogram[raw[0] ^ mask] += 1
        brute.sort(key=lambda raw: (raw[0] ^ mask, *(z ^ row.negative_bits
                                                     for z, row in zip(raw[1:], rows))))
        assert state.total == len(brute)
        count = 0
        for t in range(state.interval + 1):
            assert state.prefix(t) == count
            count += histogram[t]
        for r, raw in enumerate(brute):
            assert state.unrank(r) == raw and state.rank(raw) == r
        satisfying += len(brute)
        counts.append(len(brute))
    print("Small complete cubes:", len(cases), "assignments checked:", scanned)
    print("Per-cube satisfying counts:", counts, "round trips:", satisfying)


def long_audit():
    p = 2**31 - 1
    shared_bits = 29
    interval = 1 << shared_bits
    shared_mask = int("101101" * 5, 2) % interval
    rows = []
    for i in range(64):
        shared = 1 + pow(7, i + 2, p - 1)
        cycle = 1 + pow(13, i + 5, p - 1)
        mask = ((i + 1) * 0x47CDE359) % (1 << 31)
        # Exercise co-located exceptions, end points, and out-of-interval
        # exceptions. These are synthetic input choices, never ground labels.
        if i < 12:
            event = 0
        elif i < 22:
            event = interval - 1
        elif i < 50:
            event = 1 + ((i // 2 + 17)**4 % (interval - 2))
        else:
            event = interval + (i * 13007) % (p - interval)
        target = (shared * (event - shared_mask) - cycle * mask) % p
        rows.append(Row(shared, cycle, target, mask))

    state = CycleState(p, shared_bits, shared_mask, rows)
    assert state.length == 31 and state.cycle_size == p + 1
    # A separate count uses the written raw equations at the doubled cycle
    # residues, ignoring the kernel's stored breakpoints and prefix sums.
    coincident = defaultdict(list)
    for i, row in enumerate(rows):
        t = (shared_mask + (row.target + row.cycle * row.negative_bits)
             * pow(row.shared, -1, p)) % p
        if t < interval:
            coincident[t].append(i)
    independent = interval + sum((1 << len(lines)) - 1 for lines in coincident.values())
    assert state.total == independent
    ranks = {0, 1, state.total - 2, state.total - 1}
    for t, group in coincident.items():
        before = t + sum((1 << len(lines)) - 1
                         for tau, lines in coincident.items() if tau < t)
        ranks.update(r for r in (before - 1, before, before + (1 << len(group)) - 1,
                                 before + (1 << len(group))) if 0 <= r < independent)
    rng = Random(71309)
    ranks.update(rng.randrange(independent) for _ in range(128))
    seen = set()
    for r in sorted(ranks):
        raw = state.unrank(r)
        assert state.verify_written_bits(raw) and state.rank(raw) == r and raw not in seen
        seen.add(raw)
    print("Structured large system: rows =", len(rows),
          "physical bits =", shared_bits + state.length * len(rows))
    print("Ordinary t bins:", interval - len(coincident), "in-range exceptional t bins:", len(coincident))
    print("Distinct exceptional residues stored:", len(state.residues),
          "largest exceptional fiber:", 1 << max(map(len, coincident.values())))
    print("Satisfying assignments:", state.total, "independent count:", independent)
    print(f"Normalized amplitude per assignment: 1/sqrt({state.total})")
    print("Verified large rank/unrank round trips:", len(ranks), "replay prices:", dict(state.stats))


if __name__ == "__main__":
    small_audit()
    long_audit()
