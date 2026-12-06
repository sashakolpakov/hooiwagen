"""Exact classical rank/unrank replay for a pair of orthant child envelopes."""

from itertools import product
from math import isqrt
from random import Random


def first_digit(c, h, buckets):
    """Least nonnegative integer z with buckets * z² >= c * h."""
    return 0 if c == 0 else 1 + isqrt((c * h - 1) // buckets)


class ChildEnvelope:
    def __init__(self, dimension, threshold):
        if dimension < 1 or threshold < 1:
            raise ValueError("dimension and threshold must be positive")
        self.dimension = dimension
        self.h = (threshold + 1) // 2
        self.buckets = (self.h if self.h <= 64 * (2 * dimension + 1) ** 3
                        else 4 * (dimension + 1) ** 2)
        k = self.buckets
        self.starts = [first_digit(c, self.h, k) for c in range(k + 2)]
        self.occupied = [(c, self.starts[c + 1] - self.starts[c])
                         for c in range(k + 1) if self.starts[c] < self.starts[c + 1]]
        self.counts = [[1] * (k + 1)]
        for _ in range(dimension):
            previous = self.counts[-1]
            current = [sum(width * previous[available - c]
                           for c, width in self.occupied if c <= available)
                       for available in range(k + 1)]
            self.counts.append(current)
        self.total = self.counts[-1][k]

    def unrank(self, index):
        if not 0 <= index < self.total:
            raise ValueError("rank outside envelope")
        available = self.buckets
        digits = []
        for suffix in range(self.dimension - 1, -1, -1):
            for c, width in self.occupied:
                if c > available:
                    break
                per_digit = self.counts[suffix][available - c]
                if index < width * per_digit:
                    offset, index = divmod(index, per_digit)
                    digits.append(self.starts[c] + offset)
                    available -= c
                    break
                index -= width * per_digit
            else:
                raise AssertionError("inconsistent suffix counts")
        assert len(digits) == self.dimension and index == 0
        return tuple(digits)

    def rank(self, digits):
        if len(digits) != self.dimension or min(digits) < 0:
            raise ValueError("invalid orthant tuple")
        index = 0
        available = self.buckets
        for position, digit in enumerate(digits):
            grade = self.buckets * digit * digit // self.h
            if grade > available:
                raise ValueError("tuple outside envelope")
            suffix = self.dimension - position - 1
            for c, width in self.occupied:
                if c >= grade:
                    break
                index += width * self.counts[suffix][available - c]
            index += (digit - self.starts[grade]) * self.counts[suffix][available - grade]
            available -= grade
        return index


def q(word):
    return sum(x * x for x in word)


def admissible(a, b, threshold, pivot):
    h = (threshold + 1) // 2
    qa, qb = q(a), q(b)
    return (qa <= h and qb <= h and a[pivot] + b[pivot] > 0
            and qa + qb + 2 * a[pivot] * b[pivot] <= threshold)


def exact_audit(d, threshold):
    table = ChildEnvelope(d, threshold)
    upper = table.starts[-1]
    brute = [a for a in product(range(upper), repeat=d)
             if sum(table.buckets * x * x // table.h for x in a) <= table.buckets]
    assert len(brute) == table.total
    for i, word in enumerate(brute):
        assert table.unrank(i) == word and table.rank(word) == i
    pivot = d // 2
    decoded = [table.unrank(i) for i in range(table.total)]
    hits = sum(admissible(a, b, threshold, pivot) for a in decoded for b in decoded)
    # Count independently using the energy of a joint tuple with two disjoint
    # copies of the nonpivot coordinates and a shared pivot.
    direct_hits = 0
    for a in brute:
        for b in brute:
            shared = a[pivot] + b[pivot]
            full = a[:pivot] + a[pivot + 1:] + b[:pivot] + b[pivot + 1:] + (shared,)
            if shared and max(q(a), q(b)) <= table.h and q(full) <= threshold:
                direct_hits += 1
    assert hits == direct_hits
    print(f"d={d} T={threshold} h={table.h} K={table.buckets} "
          f"capacity={table.total} exact_acceptance={hits}/{table.total**2}")


def large_audit():
    d, threshold = 6, 2**180 + 12345
    table = ChildEnvelope(d, threshold)
    assert threshold.bit_length() == 181
    assert table.buckets == 4 * (d + 1) ** 2
    k = table.buckets
    for c, width in table.occupied:
        lo = table.starts[c]
        for x in (lo, lo + width - 1):
            assert k * x * x // table.h == c
    for i in (0, table.total - 1):
        assert table.rank(table.unrank(i)) == i
    rand = Random(20261203)
    both_feasible = nonzero_pivot = hits = 0
    for _ in range(2000):
        left_index = rand.randrange(table.total)
        right_index = rand.randrange(table.total)
        a, b = table.unrank(left_index), table.unrank(right_index)
        assert table.rank(a) == left_index and table.rank(b) == right_index
        both_feasible += max(q(a), q(b)) <= table.h
        nonzero_pivot += a[0] + b[0] > 0
        hits += admissible(a, b, threshold, 0)
    print(f"d={d} T_bits={threshold.bit_length()} K={k} "
          f"count_entries={(d+1)*(k+1)} capacity={table.total} "
          f"pair_count_bits={(table.total**2).bit_length()} "
          f"draws=2000 both_feasible={both_feasible} nonzero_pivot={nonzero_pivot} "
          f"accepted={hits} seed=20261203")


if __name__ == "__main__":
    for case in ((1, 1), (1, 3), (2, 4), (3, 7), (4, 12)):
        exact_audit(*case)
    large_audit()
