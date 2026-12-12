"""Exact raw-score counts via acquired constant-weight progression runs."""

from collections import defaultdict
from dataclasses import dataclass
from heapq import heappop, heappush
from itertools import pairwise
from math import gcd

from flint import fmpz
from native_ap_edge_separator import (
    edge_count,
    is_native,
    physical_edges,
    progressive_schedule,
)


@dataclass(frozen=True)
class Term:
    low: int
    high: int
    step: int
    weight: int

    @property
    def size(self):
        return 1 + (self.high - self.low) // self.step

    def shifted(self, value):
        return Term(self.low + value, self.high + value, self.step, self.weight)

    def clipped(self, low, high):
        low = max(low, self.low)
        high = min(high, self.high)
        first = low + (self.low - low) % self.step
        if first > high:
            return None
        last = high - (high - first) % self.step
        return Term(first, last, self.step, self.weight)

    def count_at(self, score):
        return (
            self.weight
            if self.low <= score <= self.high and (score - self.low) % self.step == 0
            else 0
        )


@dataclass
class Work:
    imports: int = 0
    crt: int = 0
    sums: int = 0
    tests: int = 0
    maximum: int = 0
    folds: int = 0
    trie_nodes: int = 0
    trie_updates: int = 0


def intersection(left, right):
    common = gcd(left.step, right.step)
    difference = right.low - left.low
    if difference % common:
        return None
    quotient = right.step // common
    adjust = (
        0
        if quotient == 1
        else (difference // common) * pow(left.step // common, -1, quotient) % quotient
    )
    combined = left.low + left.step * adjust
    stride = left.step * quotient
    low = max(left.low, right.low)
    high = min(left.high, right.high)
    first = low + (combined - low) % stride
    if first > high:
        return None
    return Term(
        first, high - (high - first) % stride, stride, left.weight * right.weight
    )


def support_hull(terms):
    low = min(term.low for term in terms)
    high = max(term.high for term in terms)
    stride = 0
    for term in terms:
        stride = gcd(stride, term.low - low, term.step if term.size > 1 else 0)
    return low, high, stride or 1


def squared_terms(terms, work):
    squared = []
    for i, first in enumerate(terms):
        for j in range(i, len(terms)):
            work.crt += 1
            part = intersection(first, terms[j])
            if part is not None:
                weight = part.weight * (1 if i == j else 2)
                squared.append(Term(part.low, part.high, part.step, weight))
    return squared


def interval_sum(terms, low, high, work):
    total = 0
    for term in terms:
        work.sums += 1
        piece = term.clipped(low, high)
        if piece is not None:
            total += piece.size * term.weight
    return total


def runs_on_hull(terms, cap, work, squared=None):
    if not terms:
        return []
    low, high, stride = support_hull(terms)
    squared = squared_terms(terms, work) if squared is None else squared
    result = []
    left = 0
    length = (high - low) // stride + 1

    def value(index):
        return low + index * stride

    def is_constant(first, last, count):
        work.tests += 1
        start, stop = value(first), value(last)
        linear = interval_sum(terms, start, stop, work)
        if not count:
            return linear == 0
        quadratic = interval_sum(squared, start, stop, work)
        return quadratic - 2 * count * linear + count * count * (last - first + 1) == 0

    while left < length:
        start = value(left)
        count = sum(term.count_at(start) for term in terms)
        work.sums += len(terms)
        if count and len(result) == cap:
            return None

        bottom, top = left, length - 1
        if is_constant(left, top, count):
            bottom = top
        else:
            while bottom + 1 < top:
                middle = (bottom + top) // 2
                if is_constant(left, middle, count):
                    bottom = middle
                else:
                    top = middle
        if count:
            result.append(Term(start, value(bottom), stride, count))
        left = bottom + 1
    return result


def fold_equal_terms(terms, cap, work):
    current = dict(enumerate(terms))
    menu = []

    def propose(i, j):
        left, right = current[i], current[j]
        if left.weight != right.weight:
            return
        work.crt += 1
        if intersection(left, right) is not None:
            return
        low, high, stride = support_hull((left, right))
        if (high - low) // stride + 1 == left.size + right.size:
            heappush(menu, (-stride, low, i, j, high, left.weight))

    for i in current:
        for j in range(i):
            propose(j, i)

    next_id = len(current)
    while len(current) > cap and menu:
        negative_stride, low, i, j, high, weight = heappop(menu)
        if i not in current or j not in current:
            continue
        del current[i], current[j]
        previous = tuple(current)
        current[next_id] = Term(low, high, -negative_stride, weight)
        work.folds += 1
        for i in previous:
            propose(i, next_id)
        next_id += 1
    return list(current.values())


def dyadic_box_terms(terms, cap, work):
    low, high, grid = support_hull(terms)
    length = (high - low) // grid + 1
    rows = []
    for term in terms:
        lo = (term.low - low) // grid
        hi = (term.high - low) // grid
        if term.size == 1:
            period = 1
            while period <= length and (lo >= period or lo + period < length):
                period *= 2
        else:
            period = term.step // grid
        if period <= 0 or period > length or period & (period - 1):
            return None
        residue = lo % period
        if lo != residue or hi != length - 1 - (length - 1 - residue) % period:
            return None
        rows.append((residue, period.bit_length() - 1, term.weight))

    children = [[-1, -1]]
    local = [0]
    for residue, depth, weight in rows:
        node = 0
        for i in range(depth):
            work.trie_updates += 1
            bit = (residue >> i) & 1
            if children[node][bit] < 0:
                children[node][bit] = len(children)
                children.append([-1, -1])
                local.append(0)
            node = children[node][bit]
        local[node] += weight
    work.trie_nodes += len(children)
    uniform = [None] * len(children)
    for node in reversed(range(len(children))):
        left, right = (0 if i < 0 else uniform[i] for i in children[node])
        if left is not None and left == right:
            uniform[node] = local[node] + left

    result = []
    pending = [(0, 0, 1, 0)]
    while pending:
        node, residue, period, inherited = pending.pop()
        value = uniform[node] if node >= 0 else 0
        if value is not None:
            if inherited + value:
                if len(result) == cap:
                    return None
                end = length - 1 - (length - 1 - residue) % period
                result.append(
                    Term(
                        low + grid * residue,
                        low + grid * end,
                        grid * period,
                        inherited + value,
                    )
                )
            continue
        for bit, child in enumerate(children[node]):
            pending.append(
                (child, residue + bit * period, 2 * period, inherited + local[node])
            )
    return result


def acquire_terms(terms, cap, work, dyadic=True):
    if len(terms) <= cap:
        return terms
    if dyadic:
        compressed = dyadic_box_terms(terms, cap, work)
        if compressed is not None:
            return compressed
    squared = squared_terms(terms, work)
    compressed = runs_on_hull(terms, cap, work, squared)
    if compressed is not None:
        return compressed
    terms = fold_equal_terms(terms, cap, work)
    if len(terms) <= cap:
        return terms
    boundaries = sorted({x for term in terms for x in (term.low, term.high + 1)})
    result = []
    for low, next_low in pairwise(boundaries):
        active = []
        for term in terms:
            work.sums += 1
            clip = term.clipped(low, next_low - 1)
            if clip is not None:
                active.append(clip)
        part = runs_on_hull(active, cap - len(result), work)
        if part is None:
            return None
        result.extend(part)
    return result


def suffix_histograms(graph, cap, dyadic=True):
    n = len(graph)
    work = Work()
    tables = [None] * (n + 1)
    end = {target for _, target, _, _ in graph[-1]}
    tables[n] = {v: [Term(0, 0, 1, 1)] for v in end}
    for i in range(n - 1, -1, -1):
        data = defaultdict(list)
        for source, target, _, delta in graph[i]:
            pieces = tables[i + 1].get(target, ())
            work.imports += len(pieces)
            data[source].extend(term.shifted(delta) for term in pieces)
        table = {}
        for source, imported in data.items():
            pieces = acquire_terms(imported, cap, work, dyadic)
            if pieces is None:
                return None, work
            if pieces:
                table[source] = pieces
                work.maximum = max(work.maximum, len(pieces))
        tables[i] = table
    return tables, work


def residue_count(terms, target, prime):
    answer = 0
    for term in terms:
        difference = (target - term.low) % prime
        step = term.step % prime
        if not step:
            if not difference:
                answer += term.size * term.weight
            continue
        first = difference * pow(step, -1, prime) % prime
        if first < term.size:
            answer += (1 + (term.size - 1 - first) // prime) * term.weight
    return answer


def path_at_rank(graph, histograms, source, target, prime, rank):
    assert 0 <= rank < residue_count(histograms[0].get(source, ()), target, prime)
    word = []
    for i, edges in enumerate(graph):
        for start, finish, digit, delta in edges:
            if start != source:
                continue
            count = residue_count(
                histograms[i + 1].get(finish, ()), target - delta, prime
            )
            if rank < count:
                word.append(digit)
                source = finish
                target -= delta
                break
            rank -= count
        else:
            raise AssertionError("rank fell outside its exact histogram")
    assert target % prime == 0 and rank == 0
    return tuple(word)


def rank_of_path(graph, histograms, source, target, prime, word):
    rank = 0
    for i, (edges, actual_digit) in enumerate(zip(graph, word)):
        for start, finish, digit, delta in edges:
            if start != source:
                continue
            if digit == actual_digit:
                source = finish
                target -= delta
                break
            rank += residue_count(
                histograms[i + 1].get(finish, ()), target - delta, prime
            )
        else:
            raise AssertionError("word is absent from its unique digit graph")
    assert target % prime == 0
    return rank


def sign_grade_demo():
    n = 64
    p = 67_280_421_310_721
    assert fmpz(p).is_prime() and pow(2, n, p) == p - 1
    graph = [[(0, 0, digit, digit * (1 << i)) for digit in (-1, 1)] for i in range(n)]
    tables, work = suffix_histograms(graph, 1, dyadic=False)
    assert tables is not None
    assert all(tables[i][0][0].size == 1 << (n - i) for i in range(n + 1))
    assert tables[0][0] == [Term(1 - (1 << n), (1 << n) - 1, 2, 1)]
    dyadic_tables, dyadic_work = suffix_histograms(graph, 1)
    assert dyadic_tables == tables
    count = residue_count(tables[0][0], 0, p)
    assert count == 274_176
    for rank in (0, 137_087, 137_088, count - 1):
        word = path_at_rank(graph, tables, 0, 0, p, rank)
        assert sum(x * x for x in word) == 64
        assert is_native(word, [pow(2, i, p) for i in range(n)], p)
        assert rank_of_path(graph, tables, 0, 0, p, word) == rank
    print(
        f"degree64 exact sign grade, count={count}, raw width=2^{n}, moments={work}, trie={dyadic_work}"
    )


def interleaved_phase_demo():
    width = 1 << 54
    period = 128
    terms = [
        Term(r, width - period + r, period, 1 + (r % 2 == 0)) for r in range(period)
    ]
    work = Work()
    assert runs_on_hull(terms, 2, Work()) is None
    output = acquire_terms(terms, 2, work)
    assert output is not None
    assert set(output) == {Term(0, width - 2, 2, 2), Term(1, width - 1, 2, 1)}
    assert work.trie_nodes == 255 and work.trie_updates == 896 and not work.crt
    compare = Work()
    assert set(acquire_terms(terms, 2, compare, dyadic=False)) == set(output)
    assert compare.folds == 126
    print(
        f"interleaved weight classes, 128->2 terms at 54-bit width, trie={work}, fallback={compare}"
    )


def native_cut_demo():
    n, p, root, grade = 8, 3217, 279, 11
    weights = tuple(pow(root, i, p) for i in range(n))
    raw = tuple((r + p // 2) % p - p // 2 for r in weights)
    original = physical_edges(n, grade, 6, 6)
    menu = [(2, modulus) for modulus in (1, 3, 5, 7, 11)]
    narrowed, _, charges = progressive_schedule(
        original, p, weights, grade, menu, True, 32
    )
    graph = [
        [(u, v, digit, digit * raw[i]) for u, v, digit in edges]
        for i, edges in enumerate(narrowed)
    ]
    assert edge_count(narrowed) > 0
    tables, work = suffix_histograms(graph, 32)
    assert tables is not None
    count = residue_count(tables[0][(0, 0)], 0, p)
    assert count == 2
    for rank in range(count):
        word = path_at_rank(graph, tables, (0, 0), 0, p, rank)
        assert sum(x * x for x in word) == grade and is_native(word, weights, p)
        assert rank_of_path(graph, tables, (0, 0), 0, p, word) == rank
    print(
        f"degree8 true minimum chart, count={count}, preprocessing={charges}, work={work}"
    )


if __name__ == "__main__":
    sign_grade_demo()
    interleaved_phase_demo()
    native_cut_demo()
