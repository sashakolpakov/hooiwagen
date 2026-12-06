"""Exact untagged readout of a raw binary sum using its 2-adic valuation groups.

A small one-step numerator bounds the number of free bits. The decoder uses only
the original signed weights, the score offset, and the desired raw score.
"""

from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from math import comb


def valuation(exponent):
    return (exponent & -exponent).bit_length() - 1


def sparse_difference(coefficients, step, prime):
    difference = Counter()
    for degree, value in coefficients.items():
        difference[degree % prime] += value
        difference[(degree + step) % prime] -= value
    return {degree: value for degree, value in difference.items() if value}


def unwrap_one_step(difference, step, width, prime):
    """Input keys have already been translated to put the raw left endpoint at 0."""
    assert 0 <= width < prime // 4 and step % prime
    h = step % prime
    if h > prime // 2:
        h -= prime
    if abs(h) > width:
        # F is nonnegative. Its translate has disjoint support in this case.
        histogram = {degree: value for degree, value in difference.items()
                     if 0 <= degree <= width}
        knots = sparse_difference(histogram, 1, prime)
        assert len(knots) <= len(difference)
        return 1, knots
    if h < 0:
        knots = {(degree - h) % prime: -value
                 for degree, value in difference.items()}
        h = -h
    else:
        knots = dict(difference)
    assert all(0 <= degree <= width + h for degree in knots)
    return h, knots


def audit_sparse_bound(weights, numerator, h, coefficient_prime=None):
    """Check sparse Vandermonde, derivative branching, and the free-bit bound."""
    counts = Counter(valuation(abs(weight)) for weight in weights if weight)
    support = dict(numerator)
    if coefficient_prime is not None:
        support = {degree: value % coefficient_prime for degree, value in support.items()
                   if value % coefficient_prime}
    modulus = coefficient_prime

    def reduce_value(value):
        return value if modulus is None else value % modulus

    assert reduce_value(sum(support.values())) == 0
    derivative = {degree: reduce_value(degree * value) for degree, value in support.items()}
    derivative_at_one = reduce_value(sum(derivative.values()))
    assert derivative_at_one == reduce_value(-h * (1 << len(weights)))
    assert derivative_at_one
    bad_levels = [j for j, count in sorted(counts.items()) if count >= 2]
    free = sum(counts[j] - 1 for j in bad_levels)
    k = len(support)
    for index, j in enumerate(bad_levels):
        mask = (1 << j) - 1
        terms_by_class = Counter(x & mask for x in support)
        assert min(terms_by_class.values()) >= counts[j] + 1
        children = defaultdict(lambda: [0, 0])
        for degree, value in derivative.items():
            children[degree & mask][(degree >> j) & 1] += value
        for u, v in children.values():
            assert reduce_value(u - v) == 0
        live = sum(reduce_value(u + v) != 0 for u, v in children.values())
        assert live >= 1 << index
        assert (counts[j] + 1) * (1 << index) <= k
    assert (1 << len(bad_levels)) <= k and free < 2 * k
    return k, bad_levels, free


@dataclass
class Fiber:
    physical_minus: int
    free_indices: tuple
    zero_indices: tuple
    free_codes: list
    positive_masks: list

    @property
    def count(self):
        return len(self.free_codes) << len(self.zero_indices)

    def unrank(self, rank):
        if not 0 <= rank < self.count:
            raise IndexError(rank)
        z = len(self.zero_indices)
        positive = self.positive_masks[rank >> z]
        zero_bits = sum(((rank >> j) & 1) << pos for j, pos in enumerate(self.zero_indices))
        return (positive ^ self.physical_minus) | zero_bits

    def rank(self, physical):
        positive = physical ^ self.physical_minus
        code = sum(((positive >> i) & 1) << j for j, i in enumerate(self.free_indices))
        index = bisect_left(self.free_codes, code)
        zero_part = sum(((physical >> i) & 1) << j for j, i in enumerate(self.zero_indices))
        result = (index << len(self.zero_indices)) | zero_part
        if result >= self.count or self.unrank(result) != physical:
            raise ValueError("word is outside the target fiber")
        return result


class BinaryScore:
    def __init__(self, weights, offset=0):
        self.weights = tuple(weights)
        self.offset = offset
        self.left = offset + sum(min(0, weight) for weight in weights)
        self.minus = sum(1 << i for i, weight in enumerate(weights) if weight < 0)
        self.zeros = tuple(i for i, weight in enumerate(weights) if weight == 0)
        groups = defaultdict(list)
        for i, weight in enumerate(weights):
            if weight:
                groups[valuation(abs(weight))].append((i, abs(weight)))
        self.groups = [(j, members[-1], members[:-1]) for j, members in sorted(groups.items())]
        self.free = tuple(i for _, _, extras in self.groups for i, _ in extras)

    def value(self, mask):
        return self.offset + sum(w for i, w in enumerate(self.weights) if mask & (1 << i))

    def at(self, target):
        """One exact trial per free-bit assignment, with zero weights kept symbolic."""
        codes, words = [], []
        width = sum(map(abs, self.weights))
        if self.left <= target <= self.left + width:
            for code in range(1 << len(self.free)):
                residual = target - self.left
                mask = 0
                remaining_code = code
                for j, (forced_index, forced_weight), extras in self.groups:
                    # No unread weight can repair a failed lower bit.
                    if residual < 0 or residual % (1 << j):
                        break
                    for i, weight in extras:
                        if remaining_code & 1:
                            mask |= 1 << i
                            residual -= weight
                        remaining_code >>= 1
                    if (residual >> j) & 1:
                        mask |= 1 << forced_index
                        residual -= forced_weight
                else:
                    if residual == 0:
                        codes.append(code)
                        words.append(mask)
        return Fiber(self.minus, self.free, self.zeros, codes, words)


def small_checks():
    cases = [
        ((1, -3, 2, 4, 0, 2), -5),
        ((-10, 4, -8, 6, 0, 0, 32), 19),
        ((8, 24, 40, -4, -12, 0), 2),
        ((0, 0, 0), 11),
        ((), -2),
    ]
    counters = [0, 0]
    prime = 1009
    for weights, offset in cases:
        score = BinaryScore(weights, offset)
        truth = defaultdict(set)
        for bits in product((0, 1), repeat=len(weights)):
            mask = sum(bit << i for i, bit in enumerate(bits))
            truth[score.value(mask)].add(mask)
        width = sum(map(abs, weights))
        raw = {key - score.left: len(masks) for key, masks in truth.items()}
        for step in (1, -1, 3, -7, prime // 2):
            diff = sparse_difference(raw, step, prime)
            h, numerator = unwrap_one_step(diff, step, width, prime)
            assert numerator == sparse_difference(raw, h, prime)
            for modulus in (None, prime):
                audit_sparse_bound(weights, numerator, h, modulus)
                counters[1] += 1
        for target in range(score.left - 1, score.left + width + 2):
            fiber = score.at(target)
            recovered = {fiber.unrank(r) for r in range(fiber.count)}
            assert recovered == truth.get(target, set())
            for word in recovered:
                assert fiber.unrank(fiber.rank(word)) == word
            counters[0] += 1
    print(f"small exhaustive checks: {counters[0]} target fibers, "
          f"{counters[1]} signed-step integer/finite-field audits")


def large_interval():
    # The AP has 2^52 elements. Its numerator is obtained by telescoping.
    # Keeping only the 14 extra factors explicit gives an independent reference.
    length = 1 << 52
    extras = [1] * 10 + [4] * 4
    positive = [1 << j for j in range(52)] + extras + [0] * 17
    # Reorder and flip actual input weights; no positive factor order reaches the decoder.
    permuted = [positive[(37 * j) % len(positive)] for j in range(len(positive))]
    weights = tuple(-w if i % 4 == 1 else w for i, w in enumerate(permuted))
    score = BinaryScore(weights, offset=-17)
    width = sum(map(abs, weights))
    zero_factor = 1 << len(score.zeros)
    extra_coeff = Counter()
    for i in range(11):
        for j in range(5):
            extra_coeff[i + 4 * j] += comb(10, i) * comb(4, j)
    raw_numerator = Counter()
    for degree, coeff in extra_coeff.items():
        raw_numerator[degree] += zero_factor * coeff
        raw_numerator[degree + length] -= zero_factor * coeff
    prime = (1 << 61) - 1
    # Present negative step in the cyclic score coordinate, including the signed offset.
    observed = {(degree - 1 + score.left) % prime: -value
                for degree, value in raw_numerator.items()}
    centered = {(degree - score.left) % prime: value for degree, value in observed.items()}
    h, numerator = unwrap_one_step(centered, -1, width, prime)
    assert numerator == raw_numerator
    k, levels, free = audit_sparse_bound(weights, numerator, h, prime)
    assert (levels, free) == ([0, 2], 14)
    print(f"interval: {len(weights)} written bits, 2^52 consecutive raw base values, "
          f"{k} one-step knots, bad levels {levels}, {free} guessed bits, "
          f"{len(score.zeros)} independent zero bits")
    for raw_target in (0, 11, length // 3, width + 1):
        target = score.left + raw_target
        fiber = score.at(target)
        reference = zero_factor * sum(count for j, count in extra_coeff.items()
                                      if 0 <= raw_target - j < length)
        assert fiber.count == reference
        for rank in sorted({0, reference // 2, reference - 1}):
            if 0 <= rank < reference:
                physical = fiber.unrank(rank)
                assert score.value(physical) == target and fiber.rank(physical) == rank
        print(f"  raw target {raw_target}: {fiber.count} assignments, "
              f"{len(fiber.free_codes)} accepted free-bit strings")


if __name__ == "__main__":
    small_checks()
    large_interval()
