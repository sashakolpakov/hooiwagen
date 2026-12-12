"""Prepare physical words from complementary interval readings on two native children.

Both orders receive the same exact child statistics, before any native audit.
A split costs one interval reading per side. The other half follows by subtraction.
Run this file directly to replay the finite examples.
"""

import argparse
from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from heapq import heappop, heappush
from itertools import accumulate
from math import sqrt

from native_extended_divisor_cut import is_prime
from tower_seed import ball, energy, evaluate, interleave, orbit


class QuarterBin:
    """Two sorted copies give one contiguous slice for every modular interval."""

    def __init__(self, records, prime):
        ordered = sorted(records)
        self.words = [word for _, word in ordered]
        self.index = {word: i for i, word in enumerate(self.words)}
        keys = [key for key, _ in ordered]
        self.keys = [key - prime for key in keys] + keys
        self.sums = list(accumulate(self.keys, initial=0))
        self.squares = list(accumulate((key * key for key in self.keys), initial=0))

    def bounds(self, key, lo, hi):
        return bisect_left(self.keys, lo - key), bisect_left(self.keys, hi - key)


class Child:
    def __init__(self, quarter_grades, first_factor, half_root, prime):
        self.first_factor = first_factor
        self.half_root = half_root
        self.prime = prime
        second_factor = first_factor * half_root
        self.first = []
        self.second = []
        for grade in quarter_grades:
            self.first.append([(first_factor * key % prime, word) for key, word in grade])
            second_records = [(second_factor * key % prime, word) for key, word in grade]
            self.second.append(QuarterBin(second_records, prime))
        self.range_queries = 0
        self.rank_queries = 0

    def key(self, word):
        return self.first_factor * evaluate(word, self.half_root, self.prime) % self.prime

    def read(self, lo, hi, cap):
        """Counts and first two moments of ordinary residues at each child energy."""
        totals = [[0, 0, 0] for _ in range(cap + 1)]
        for e in range(cap + 1):
            for b in range(cap - e + 1):
                second = self.second[b]
                row = totals[e + b]
                for key, _ in self.first[e]:
                    i, j = second.bounds(key, lo, hi)
                    count = j - i
                    raw_sum = second.sums[j] - second.sums[i]
                    row[0] += count
                    row[1] += raw_sum + key * count
                    raw_square = second.squares[j] - second.squares[i]
                    row[2] += raw_square + 2 * key * raw_sum + key * key * count
                self.range_queries += len(self.first[e])
        return totals

    def slices(self, grade, lo, hi):
        for e in range(grade + 1):
            second = self.second[grade - e]
            for key, first_word in self.first[e]:
                self.rank_queries += 1
                i, j = second.bounds(key, lo, hi)
                if j > i:
                    yield first_word, second, i, j

    def unrank(self, grade, lo, hi, rank):
        for first_word, second, i, j in self.slices(grade, lo, hi):
            if rank < j - i:
                return interleave(first_word, second.words[(i + rank) % len(second.words)])
            rank -= j - i
        raise ValueError("child rank outside interval")

    def rank(self, grade, lo, hi, word):
        offset = 0
        for first_word, second, i, j in self.slices(grade, lo, hi):
            if first_word == word[::2]:
                index = second.index.get(word[1::2])
                if index is not None:
                    index += len(second.words) if index < i else 0
                    if i <= index < j:
                        return offset + index - i
            offset += j - i
        raise ValueError("child word outside interval")


def children(n, prime, omega, cap):
    quarter_grades = [[] for _ in range(cap + 1)]
    quarter_root = pow(omega, 4, prime)
    for word in ball(n // 4, cap):
        quarter_grades[energy(word)].append((evaluate(word, quarter_root, prime), word))
    half_root = pow(omega, 2, prime)
    even = Child(quarter_grades, 1, half_root, prime)
    odd = Child(quarter_grades, -omega, half_root, prime)
    return even, odd


def constant_key(moment):
    count, total, square = moment
    if count and count * square == total * total:
        return total // count
    return None


@dataclass
class Cell:
    lo: int
    hi: int
    left: list
    right: list

    def blocks(self):
        """Disjoint energy splits in this cell, with a flag for proved native pairs."""
        for e, (left, right) in enumerate(zip(self.left, reversed(self.right), strict=True)):
            if left[0] and right[0]:
                a, b = constant_key(left), constant_key(right)
                if a is None or b is None or a == b:
                    yield e, left[0] * right[0], a is not None and a == b


def subtract(parent, part):
    return [
        [a - b for a, b in zip(row, sub, strict=True)]
        for row, sub in zip(parent, part, strict=True)
    ]


class Acquisition:
    def __init__(self, sides, prime, grade, order):
        self.sides = sides
        self.grade = grade
        self.order = order
        self.queue = []
        self.cells = {}
        self.certified = 0
        self.candidates = 0
        self.splits = 0
        left, right = (side.read(0, prime, grade) for side in sides)
        self.add(Cell(0, prime, left, right), 0)

    def add(self, cell, depth):
        total = certified = 0
        for _, size, known in cell.blocks():
            total += size
            if known:
                certified += size
        self.certified += certified
        self.candidates += total
        if total:
            self.cells[cell.lo] = cell
        unresolved = total - certified
        if unresolved:
            assert cell.hi - cell.lo > 1
            priority = -unresolved if self.order == "mass" else depth
            heappush(self.queue, (priority, cell.lo, depth))

    def split(self):
        _, lo, depth = heappop(self.queue)
        cell = self.cells.pop(lo)
        for _, size, certified in cell.blocks():
            self.candidates -= size
            if certified:
                self.certified -= size
        mid = (lo + cell.hi) // 2
        left, right = (side.read(lo, mid, self.grade) for side in self.sides)
        self.add(Cell(lo, mid, left, right), depth + 1)
        upper = Cell(mid, cell.hi, subtract(cell.left, left), subtract(cell.right, right))
        self.add(upper, depth + 1)
        self.splits += 1

    def proposal(self):
        cells = tuple(sorted(self.cells.values(), key=lambda cell: cell.lo))
        return Proposal(self.sides, self.grade, cells, self.certified, self.candidates, self.splits)


@dataclass(frozen=True)
class Proposal:
    sides: tuple
    grade: int
    cells: tuple
    certified: int
    candidates: int
    splits: int

    def blocks(self, certified=None):
        for cell in self.cells:
            for even_energy, size, known in cell.blocks():
                if certified is None or known == certified:
                    yield cell, even_energy, size

    def unrank(self, index, certified=None):
        if index < 0:
            raise ValueError("rank must be nonnegative")
        for cell, e, size in self.blocks(certified):
            if index < size:
                odd_e = self.grade - e
                i, j = divmod(index, cell.right[odd_e][0])
                left = self.sides[0].unrank(e, cell.lo, cell.hi, i)
                right = self.sides[1].unrank(odd_e, cell.lo, cell.hi, j)
                return interleave(left, right)
            index -= size
        raise ValueError("rank outside proposal")

    def rank(self, word, certified=None):
        left, right = word[::2], word[1::2]
        even_e = energy(left)
        even_key = self.sides[0].key(left)
        offset = 0
        for cell, e, size in self.blocks(certified):
            if cell.lo <= even_key < cell.hi and e == even_e:
                odd_e = self.grade - e
                i = self.sides[0].rank(e, cell.lo, cell.hi, left)
                j = self.sides[1].rank(odd_e, cell.lo, cell.hi, right)
                return offset + i * cell.right[odd_e][0] + j
            offset += size
        raise ValueError("word outside proposal")

    def is_certified(self, word):
        left, right = word[::2], word[1::2]
        e, b = energy(left), energy(right)
        if e + b != self.grade:
            return False
        key = self.sides[0].key(left)
        if key != self.sides[1].key(right):
            return False
        for cell in self.cells:
            if cell.lo <= key < cell.hi:
                return constant_key(cell.left[e]) == key == constant_key(cell.right[b])
        return False


@dataclass
class Run:
    budgeted: Proposal
    budget_ranges: int
    first_split: int
    first_ranges: int
    readout_ranges: int
    witness: tuple
    full: Proposal
    full_ranges: int
    empty_splits: int


def search(sides, prime, orbit_size, cap, budget, order):
    """Record a fixed-budget state, the first hit, and an orbit coverage certificate."""
    empty_cost = 0
    start = sum(side.range_queries for side in sides)
    start_readout = sum(side.rank_queries for side in sides)
    for grade in range(1, cap + 1):
        tree = Acquisition(sides, prime, grade, order)
        witness = budgeted = full = None
        while tree.candidates >= orbit_size:
            reads = sum(side.range_queries for side in sides) - start
            if tree.certified and witness is None:
                first_split, first_ranges = tree.splits, reads
                witness = tree.proposal().unrank(0, certified=True)
                readout = sum(side.rank_queries for side in sides) - start_readout
            if tree.certified and full is None:
                if tree.candidates < 2 * orbit_size or tree.candidates - tree.certified < orbit_size:
                    full, full_ranges = tree.proposal(), reads
            if budgeted is None and (tree.splits == budget or not tree.queue):
                budgeted, budget_ranges = tree.proposal(), reads
            if full is not None and budgeted is not None:
                return Run(budgeted, budget_ranges, first_split, first_ranges, readout, witness,
                           full, full_ranges, empty_cost)
            tree.split()
        assert not tree.certified
        empty_cost += tree.splits
    return None


def native_histograms(n, prime, omega, grade):
    """Independent half-word audit, only after the preparation orders have run."""
    left = [Counter() for _ in range(grade + 1)]
    right = [Counter() for _ in range(grade + 1)]
    half_root = pow(omega, 2, prime)
    for word in ball(n // 2, grade):
        e = energy(word)
        key = evaluate(word, half_root, prime)
        left[e][key] += 1
        right[e][-omega * key % prime] += 1
    return left, right


def replay(n, prime, omega, cap, budget):
    if n < 4 or n & (n - 1) or prime <= 2 or not is_prime(prime) or pow(omega, n, prime) != prime - 1:
        raise ValueError("expected a dyadic degree >= 4 and a primitive root at a supplied odd prime")
    if cap < 1 or budget < 0:
        raise ValueError("expected positive energy cap and nonnegative split budget")
    sides = children(n, prime, omega, cap)
    print(f"n={n} p={prime} omega={omega} cap={cap} quarter records={sum(map(len, sides[0].first))} per list")
    runs = {}
    for order in ("breadth", "mass"):
        runs[order] = search(sides, prime, 2 * n, cap, budget, order)

    result = runs["mass"]
    assert (result is None) == (runs["breadth"] is None)
    grade = result.budgeted.grade if result else cap
    left, right = native_histograms(n, prime, omega, grade)
    for b in range(1, grade + 1):
        native = sum(count * right[b - e][key] for e in range(b + 1)
                     for key, count in left[e].items())
        assert (native > 0) == (result is not None and b == grade)
    if result is None:
        print(f"certified empty through energy {cap}")
        return
    ambient = sum(left[e].total() * right[grade - e].total() for e in range(grade + 1))
    print(f"first grade={grade} native={native} ambient={ambient}")
    for order, run in runs.items():
        source = run.budgeted
        assert energy(run.witness) == grade and evaluate(run.witness, omega, prime) == 0
        assert source.grade == grade and source.certified <= native <= source.candidates
        seen = Counter()
        for cell in source.cells:
            for e, size, known in cell.blocks():
                even, odd = left[e], right[grade - e]
                even_slice = [(k, v) for k, v in even.items() if cell.lo <= k < cell.hi]
                count_r = sum(v for k, v in odd.items() if cell.lo <= k < cell.hi)
                assert count_r * sum(v for _, v in even_slice) == size
                hits = sum(v * odd[k] for k, v in even_slice)
                if known:
                    assert hits == size
                    seen["certified"] += hits
                seen["native"] += hits
                seen["candidates"] += size
        assert (seen["certified"], seen["native"], seen["candidates"]) == (source.certified, native, source.candidates)
        for certified, size in [(True, source.certified), (False, source.candidates - source.certified),
                                (None, source.candidates)]:
            ranks = range(size) if size <= 1024 else sorted({i * (size - 1) // 32 for i in range(33)})
            for rank in ranks:
                word = source.unrank(rank, certified)
                assert source.rank(word, certified) == rank and energy(word) == grade
                if certified:
                    assert evaluate(word, omega, prime) == 0
        print(f"{order}: empty splits={run.empty_splits}, first certified split={run.first_split}, "
              f"quarter ranges to first certificate={run.first_ranges}, witness unrank ranges={run.readout_ranges}, "
              f"budgeted splits={source.splits}, quarter ranges to budget={run.budget_ranges}, certified={source.certified}, "
              f"candidates={source.candidates}, verifier probability={Fraction(native, source.candidates)}")
        full = run.full
        if full.candidates < 4 * n:
            shell = set(orbit(run.witness))
            assert len(shell) == 2 * n
        else:
            assert full.candidates - full.certified < 2 * n
            shell = set()
            for rank in range(full.certified):
                seed = full.unrank(rank, certified=True)
                points = orbit(seed)
                if seed == min(word for word in points if full.is_certified(word)):
                    assert len(points) == 2 * n and shell.isdisjoint(points)
                    shell.update(points)
        assert len(shell) == native
        assert all(energy(x) == grade and evaluate(x, omega, prime) == 0 for x in shell)
        print(f"  complete shell: split={full.splits}, certified={full.certified}, "
              f"candidates={full.candidates}, quarter ranges to certificate={run.full_ranges}")
        if source.certified:
            c, u = source.certified, source.candidates
            ratio = sqrt(c / u)
            floor = 2 * ratio / (1 + ratio)
            weight = (1 + ratio) / 2
            overlap = sqrt(c * weight / native)
            if c < u:
                overlap += (native - c) * sqrt((1 - weight) / ((u - c) * native))
            assert overlap**2 + 1e-12 >= floor
            print(f"  coherent combination: squared fidelity >= {floor:.6f}, audited {overlap**2:.6f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instance", type=int, nargs=3, metavar=("N", "P", "ROOT"))
    parser.add_argument("--cap", type=int, default=6)
    parser.add_argument("--splits", type=int, default=64)
    args = parser.parse_args()
    for fixture in ([args.instance] if args.instance else [(8, 337, 191), (16, 257, 136), (32, 5953, 2840)]):
        replay(*fixture, args.cap, args.splits)
