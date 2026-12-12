"""Exact graded conductor joins using Boolean powers of multiplicative labels.

The default replay runs factor-free integer-score CRT and a separate original
prime-character check on (8,337,191). No residue table is used for acquisition.
An ordinary original-prime residue DP runs afterwards as an independent audit.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import isqrt


def insert(pivots, value):
    """Extend an echelon basis of binary vectors packed as integers."""
    while value:
        index = value.bit_length() - 1
        if index not in pivots:
            pivots[index] = value
            return True
        value ^= pivots[index]
    return False


def basis(values):
    pivots = {}
    for value in values:
        insert(pivots, value)
    return tuple(pivots.values())


def linear_kernel(rows, images):
    """Independent combinations of independent rows whose images vanish."""
    pivots = {}
    kernel = []
    for row, value in zip(rows, images):
        while value:
            index = value.bit_length() - 1
            if index not in pivots:
                pivots[index] = (value, row)
                break
            previous, preimage = pivots[index]
            value ^= previous
            row ^= preimage
        else:
            kernel.append(row)
    return tuple(kernel)


def intersection(first, second):
    pivots = {v.bit_length() - 1: (v, 0) for v in basis(second)}
    common = []
    for row in basis(first):
        value = row
        while value:
            index = value.bit_length() - 1
            if index not in pivots:
                pivots[index] = (value, row)
                break
            previous, preimage = pivots[index]
            value ^= previous
            row ^= preimage
        else:
            common.append(row)
    return tuple(common)


class RawCRT:
    def __init__(self, height):
        self.moduli = []
        self.order = 1
        candidate = 3
        while self.order <= 2 * height:
            if all(candidate % j for j in range(3, isqrt(candidate) + 1, 2)):
                self.moduli.append(candidate)
                self.order *= candidate
            candidate += 2
        self.dimension = sum(self.moduli)
        self.blocks = []
        offset = 0
        for modulus in self.moduli:
            other = self.order // modulus
            self.blocks.append((offset, modulus, other * pow(other, -1, modulus)))
            offset += modulus

    def encode(self, score):
        return score % self.order

    def multiply(self, a, b):
        return (a + b) % self.order

    def inverse(self, a):
        return -a % self.order

    def bits(self, score):
        return sum(1 << (offset + score % modulus)
                   for offset, modulus, _ in self.blocks)

    def decode(self, bits):
        result = 0
        for offset, modulus, coefficient in self.blocks:
            block = (bits >> offset) & ((1 << modulus) - 1)
            if block.bit_count() != 1:
                return None
            result += (block.bit_length() - 1) * coefficient
        return result % self.order


class PrimeCharacter:
    """Binary field for the independent p=337 replay only."""
    def __init__(self, p):
        if p != 337:
            raise ValueError("the supplied field certificate is for p=337")
        self.dimension = 21
        self.modulus = (1 << 21) + (1 << 6) + (1 << 5) + (1 << 2) + 1
        self.p = p
        self.size = 1 << self.dimension
        self.root = self.power(2, (self.size - 1) // p)
        if self.root == 1 or self.power(self.root, p) != 1:
            raise ArithmeticError("failed order certificate")

    def multiply(self, a, b):
        value = 0
        while b:
            if b & 1:
                value ^= a
            b >>= 1
            a <<= 1
            if a & self.size:
                a ^= self.modulus
        return value

    def power(self, a, exponent):
        value = 1
        while exponent:
            if exponent & 1:
                value = self.multiply(value, a)
            a = self.multiply(a, a)
            exponent >>= 1
        return value

    @lru_cache(None)
    def encode(self, score):
        return self.power(self.root, score % self.p)

    @lru_cache(None)
    def inverse(self, a):
        # Only p-torsion elements enter, so this uses the order certificate.
        return self.power(a, self.p - 1)

    def bits(self, element):
        return element

    def decode(self, bits):
        return bits if self.power(bits, self.p) == 1 else None


class BooleanPowers:
    def __init__(self, dimension, degree):
        self.dimension = dimension
        self.degree = degree
        self.monomials = [m for k in range(degree + 1)
                          for m in combinations(range(dimension), k)]
        self.indices = {m: i for i, m in enumerate(self.monomials)}
        self.lower = [m for m in self.monomials if len(m) < degree]
        self.lower_mask = (1 << len(self.lower)) - 1
        self.extended_rows = [
            [self.indices[tuple(sorted(set(m) | {k}))] for m in self.lower]
            for k in range(dimension)
        ]

    @lru_cache(None)
    def at(self, bits):
        ones = [i for i in range(self.dimension) if (bits >> i) & 1]
        return sum(1 << self.indices[m] for k in range(self.degree + 1)
                   for m in combinations(ones, k))

    @lru_cache(maxsize=8192)
    def multiplied(self, row, bit):
        return sum(((row >> index) & 1) << j
                   for j, index in enumerate(self.extended_rows[bit]))

    def candidates(self, rows, max_extra, stats):
        if not any(row & 1 for row in rows):
            return []
        kernel = linear_kernel(rows, (row & self.lower_mask for row in rows))
        remaining = set(range(self.dimension))
        extra = []
        while kernel:
            if len(extra) >= max_extra:
                raise RuntimeError("paid bit budget exceeded; join unresolved")
            bit = max(sorted(remaining), key=lambda i: len(basis(
                self.multiplied(row, i) for row in kernel)))
            new_kernel = linear_kernel(kernel, (self.multiplied(row, bit)
                                                for row in kernel))
            if len(new_kernel) == len(kernel):
                raise ArithmeticError("a nonzero top-degree direction has no bit")
            kernel = new_kernel
            extra.append(bit)
            remaining.remove(bit)
        stats["largest_paid_bit_count"] = max(stats["largest_paid_bit_count"],
                                              len(extra))
        frontier = [(0, rows)]
        for bit in extra + sorted(remaining):
            following = []
            for prefix, parent_rows in frontier:
                multiplied = [self.multiplied(row, bit) for row in parent_rows]
                children_rank = 0
                for digit in (0, 1):
                    images = multiplied if digit == 0 else [
                        m ^ (row & self.lower_mask)
                        for m, row in zip(multiplied, parent_rows)
                    ]
                    child = linear_kernel(parent_rows, images)
                    stats["bit_branches"] += 1
                    children_rank += len(child)
                    if any(row & 1 for row in child):
                        following.append((prefix | (digit << bit), child))
                if bit not in extra:
                    assert children_rank <= len(parent_rows)
            frontier = following
        return [bits for bits, _ in frontier]


class Solver:
    def __init__(self, weights, encoding, degree, max_extra):
        self.weights = weights
        self.encoding = encoding
        self.features = BooleanPowers(encoding.dimension, degree)
        self.max_extra = max_extra
        self.stats = Counter()
        self.root_records = []
        self.leaf_words = {}
        self.occupied_splits = {}

    @lru_cache(None)
    def table(self, sites, energy, orientation):
        enc = self.encoding
        if len(sites) == 1:
            digit = isqrt(energy)
            if digit * digit != energy:
                return ()
            weight = orientation * self.weights[sites[0]]
            candidates = (enc.encode(d * weight) for d in sorted({digit, -digit}))
        else:
            left, right = sites[::2], sites[1::2]
            candidates = (enc.multiply(a, b) for grade in range(energy + 1)
                          for a in self.table(left, grade, orientation)
                          for b in self.table(right, energy - grade, orientation))
        pivots = {}
        representatives = []
        for value in candidates:
            if len(sites) > 1:
                self.stats["basis_pairs"] += 1
            if insert(pivots, self.features.at(enc.bits(value))):
                representatives.append(value)
        return tuple(representatives)

    @lru_cache(None)
    def solve(self, sites, energy, target):
        self.stats["target_calls"] += 1
        enc = self.encoding
        if len(sites) == 1:
            digit = isqrt(energy)
            words = [(d,) for d in sorted({digit, -digit})
                     if d * d == energy and enc.encode(d * self.weights[sites[0]]) == target]
            self.leaf_words[sites, energy, target] = words
            return len(words), next(iter(words), None)
        total, witness = 0, None
        branches = []
        for grade in range(energy + 1):
            left = self.table(sites[::2], grade, 1)
            inverse_right = self.table(sites[1::2], energy - grade, -1)
            left_features = [self.features.at(enc.bits(x)) for x in left]
            right_features = [self.features.at(enc.bits(enc.multiply(target, y)))
                              for y in inverse_right]
            joined = intersection(left_features, right_features)
            self.stats["splits"] += 1
            self.stats["largest_intersection"] = max(self.stats["largest_intersection"],
                                                      len(joined))
            bits_list = self.features.candidates(joined, self.max_extra, self.stats)
            self.stats["candidate_keys"] += len(bits_list)
            if len(sites) == len(self.weights):
                first_degree_mask = (1 << (enc.dimension + 1)) - 1
                linear = intersection([v & first_degree_mask for v in left_features],
                                      [v & first_degree_mask for v in right_features])
                self.root_records.append((energy, target, grade, len(linear),
                                          len(joined), len(bits_list)))
            for bits in bits_list:
                a = enc.decode(bits)
                if a is None:
                    continue
                b = enc.multiply(target, enc.inverse(a))
                left_count, left_word = self.solve(sites[::2], grade, a)
                if not left_count:
                    continue
                right_count, right_word = self.solve(sites[1::2], energy - grade, b)
                if not right_count:
                    continue
                branches.append((grade, a, b, left_count, right_count))
                total += left_count * right_count
                if witness is None:
                    witness = tuple(d for pair in zip(left_word, right_word) for d in pair)
        self.occupied_splits[sites, energy, target] = branches
        return total, witness

    def unrank(self, sites, energy, target, index):
        if index < 0:
            raise IndexError("negative rank")
        if len(sites) == 1:
            return self.leaf_words[sites, energy, target][index]
        for grade, a, b, left_count, right_count in self.occupied_splits[sites, energy, target]:
            size = left_count * right_count
            if index < size:
                il, ir = divmod(index, right_count)
                left = self.unrank(sites[::2], grade, a, il)
                right = self.unrank(sites[1::2], energy - grade, b, ir)
                return tuple(d for pair in zip(left, right) for d in pair)
            index -= size
        raise IndexError("rank exceeds the count")

    def rank(self, sites, energy, target, word):
        if len(sites) == 1:
            return self.leaf_words[sites, energy, target].index(word)
        left, right = word[::2], word[1::2]
        left_grade = sum(d * d for d in left)
        left_key = self.encoding.encode(sum(self.weights[i] * d
                                            for i, d in zip(sites[::2], left)))
        offset = 0
        for grade, a, b, left_count, right_count in self.occupied_splits[sites, energy, target]:
            if (grade, a) == (left_grade, left_key):
                il = self.rank(sites[::2], grade, a, left)
                ir = self.rank(sites[1::2], energy - grade, b, right)
                return offset + il * right_count + ir
            offset += left_count * right_count
        raise ValueError("word outside the priced target")


def independent_counts(weights, p, cap):
    table = {(0, 0): 1}
    for weight in weights:
        following = Counter()
        for (grade, residue), count in table.items():
            radius = isqrt(cap - grade)
            for digit in range(-radius, radius + 1):
                following[grade + digit * digit, (residue + weight * digit) % p] += count
        table = following
    return [table.get((grade, 0), 0) for grade in range(1, cap + 1)]


def replay(n, p, omega, cap, degree, max_extra, mode):
    if n < 2 or n & (n - 1) or cap < 1 or degree < 1:
        raise ValueError("expected a dyadic degree >=2, positive grade and feature degree")
    if pow(omega, n, p) != p - 1:
        raise ValueError("root does not satisfy the native equation")
    weights = [((pow(omega, i, p) + p // 2) % p) - p // 2 for i in range(n)]
    max_weight = max(map(abs, weights))
    height = max_weight * min(cap, isqrt(n * cap))
    encoding = RawCRT(height) if mode == "raw" else PrimeCharacter(p)
    solver = Solver(weights, encoding, degree, max_extra)
    counts = []
    first_word = None
    first_addresses = []
    largest_raw_target_count = 0
    sites = tuple(range(n))
    for energy in range(1, cap + 1):
        if mode == "raw":
            height_e = max_weight * min(energy, isqrt(n * energy))
            bound = height_e // p
            targets = [encoding.encode(p * k) for k in range(-bound, bound + 1)]
        else:
            targets = [encoding.encode(0)]
        largest_raw_target_count = max(largest_raw_target_count, len(targets))
        total = 0
        occupied = []
        for target in targets:
            size, word = solver.solve(sites, energy, target)
            total += size
            if word is not None:
                occupied.append((target, size))
                assert sum(x * x for x in word) == energy
                assert sum(x * w for x, w in zip(word, weights)) % p == 0
                if first_word is None:
                    first_word = word
        counts.append(total)
        if occupied and not first_addresses:
            first_addresses = [(energy, key, size) for key, size in occupied]
    audit = independent_counts(weights, p, cap)
    assert counts == audit
    recovered = set()
    for energy, target, size in first_addresses:
        for index in range(size):
            word = solver.unrank(sites, energy, target, index)
            assert solver.rank(sites, energy, target, word) == index
            assert word not in recovered and sum(x * x for x in word) == energy
            assert sum(x * w for x, w in zip(word, weights)) % p == 0
            recovered.add(word)
    print(mode, "n/p/omega", n, p, omega, "counts", counts, "first word", first_word)
    print("first-shell rank/unrank checks", len(recovered))
    print("embedding dimension", encoding.dimension, "features", len(solver.features.monomials),
          "largest number of root targets per grade", largest_raw_target_count)
    if mode == "raw":
        print("CRT moduli", encoding.moduli, "order", encoding.order, "height", height)
    print("costs", dict(sorted(solver.stats.items())))
    root = [r for r in solver.root_records if r[0] == cap and r[1] == encoding.encode(0)]
    print("last grade, zero target (left grade, linear rank, lifted rank, candidates)",
          [r[2:] for r in root])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=8)
    parser.add_argument("--p", type=int, default=337)
    parser.add_argument("--omega", type=int, default=191)
    parser.add_argument("--cap", type=int, default=6)
    parser.add_argument("--degree", type=int, default=2)
    parser.add_argument("--max-extra", type=int, default=6)
    parser.add_argument("--mode", choices=["both", "raw", "field"], default="both")
    options = parser.parse_args()
    for choice in (["field", "raw"] if options.mode == "both" else [options.mode]):
        replay(options.n, options.p, options.omega, options.cap,
               options.degree, options.max_extra, choice)
