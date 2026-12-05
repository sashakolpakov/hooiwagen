"""Count independent wide-carry histories without enumerating their endpoints."""

from collections import Counter
from dataclasses import dataclass
from itertools import pairwise, product
from math import comb, gcd, lcm, prod
from random import Random

from scalar_replica_windows import (
    assemble,
    check,
    independent_audit,
    make_replicas,
    merge_congruence,
    q,
)


@dataclass(frozen=True)
class CountPiece:
    lower: int
    upper: int
    coefficients: tuple
    stride: int = 1
    origin: int = 0

    def value(self, x):
        if self.lower <= x <= self.upper and (x - self.origin) % self.stride == 0:
            return sum(value * x**j for j, value in enumerate(self.coefficients))
        return 0


class CarryDigits:
    def __init__(self, radices, tolerances):
        assert len(radices) == len(tolerances) and all(
            0 <= 2 * e < k for k, e in zip(radices, tolerances)
        )
        self.radices = tuple(radices)
        self.radius = tuple(tolerances)
        self.suffix = tuple(
            prod(2 * e + 1 for e in self.radius[j:]) for j in range(len(radices) + 1)
        )

    def scores(self, rank):
        assert 0 <= rank < self.suffix[0]
        scores = [0]
        for j, (k, e) in enumerate(zip(self.radices, self.radius)):
            index, rank = divmod(rank, self.suffix[j + 1])
            scores.append(k * scores[-1] + index - e)
        return tuple(scores)

    def first_at_least(self, stage, target):
        lo, hi = 0, self.suffix[0]
        while lo < hi:
            middle = (lo + hi) // 2
            if self.scores(middle)[stage] < target:
                lo = middle + 1
            else:
                hi = middle
        return lo

    def boxes(self, lo, hi, j=0, prefix=()):
        if lo == 0 and hi == self.suffix[j] - 1:
            yield prefix + tuple((-e, e) for e in self.radius[j:])
            return
        stride = self.suffix[j + 1]
        a, low_tail = divmod(lo, stride)
        b, high_tail = divmod(hi, stride)
        e = self.radius[j]
        if a == b:
            yield from self.boxes(
                low_tail, high_tail, j + 1, prefix + ((a - e, a - e),)
            )
            return
        yield from self.boxes(low_tail, stride - 1, j + 1, prefix + ((a - e, a - e),))
        if a + 1 < b:
            yield (
                prefix
                + ((a + 1 - e, b - 1 - e),)
                + tuple((-d, d) for d in self.radius[j + 1 :])
            )
        yield from self.boxes(0, high_tail, j + 1, prefix + ((b - e, b - e),))


def polynomial_product(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def moments(length, first, stride, degree):
    sums = []
    for j in range(degree + 1):
        numerator = length ** (j + 1) - sum(
            comb(j + 1, i) * x for i, x in enumerate(sums)
        )
        assert numerator % (j + 1) == 0
        sums.append(numerator // (j + 1))
    return [
        sum(comb(j, i) * first ** (j - i) * stride**i * sums[i] for i in range(j + 1))
        for j in range(degree + 1)
    ]


def sum_over_digits(poly, k, lower, upper, stride, origin):
    first = lower + (origin - lower) % stride
    if first > upper:
        return [0] * len(poly)
    count = (upper - first) // stride + 1
    sums = moments(count, first, stride, len(poly) - 1)
    return [
        k**j
        * sum(
            value * comb(i, j) * sums[i - j] for i, value in enumerate(poly) if i >= j
        )
        for j in range(len(poly))
    ]


class WeightedCarryCount:
    def __init__(self, digits, profiles):
        self.digits = digits
        self.profiles = profiles
        assert len(profiles) == len(digits.radices) + 1
        assert all(piece.stride > 0 for row in profiles for piece in row)
        self.work = Counter()
        cuts = {0, digits.suffix[0]}
        spans = []
        for stage, pieces in enumerate(profiles):
            intervals = []
            for piece in pieces:
                lo = digits.first_at_least(stage, piece.lower)
                hi = digits.first_at_least(stage, piece.upper + 1)
                if lo < hi:
                    cuts.update((lo, hi))
                    intervals.append((lo, hi, piece))
                self.work["profile interval pullbacks"] += 1
            spans.append(intervals)
        self.blocks = []
        cuts = sorted(cuts)
        for a, b in pairwise(cuts):
            active = [
                tuple(piece for lo, hi, piece in span if lo <= a < hi) for span in spans
            ]
            if all(active):
                periods = [1] * len(active)
                for j in reversed(range(len(digits.radices))):
                    common = lcm(
                        periods[j + 1], *(piece.stride for piece in active[j + 1])
                    )
                    periods[j] = common // gcd(common, digits.radices[j])
                self.work["largest residual period"] = max(
                    self.work["largest residual period"], *periods
                )
                self.blocks.append((a, b - 1, active, periods))

    def price_box(self, box, active, periods):
        current = [[1]]
        for j in reversed(range(len(box))):
            lower, upper = box[j]
            radix = self.digits.radices[j]
            parts = []
            for piece in active[j + 1]:
                for state, poly in enumerate(current):
                    hit = merge_congruence(
                        piece.origin, piece.stride, state, periods[j + 1]
                    )
                    if hit is not None:
                        origin, stride = hit
                        parts.append(
                            (
                                polynomial_product(poly, piece.coefficients),
                                origin,
                                stride,
                            )
                        )
            length = max((len(term) for term, _, _ in parts), default=1)
            current = []
            for state in range(periods[j]):
                total = [0] * length
                for term, origin, stride in parts:
                    contribution = sum_over_digits(
                        term, radix, lower, upper, stride, origin - radix * state
                    )
                    for i, value in enumerate(contribution):
                        total[i] += value
                    self.work["polynomial AP summations"] += 1
                current.append(total)
        return current[0][0] * sum(piece.value(0) for piece in active[0])

    def total(self, lo=0, hi=None):
        if hi is None:
            hi = self.digits.suffix[0] - 1
        answer = 0
        self.work["interval prices"] += 1
        for a, b, active, periods in self.blocks:
            first, last = max(a, lo), min(b, hi)
            if first > last:
                continue
            for box in self.digits.boxes(first, last):
                answer += self.price_box(box, active, periods)
                self.work["digit boxes"] += 1
        return answer

    def weights(self, scores):
        return [
            sum(piece.value(x) for piece in row)
            for x, row in zip(scores, self.profiles)
        ]

    def unrank(self, ticket):
        lo, hi = 0, self.digits.suffix[0] - 1
        assert 0 <= ticket < self.total()
        while lo < hi:
            middle = (lo + hi) // 2
            count = self.total(lo, middle)
            if ticket < count:
                hi = middle
            else:
                lo, ticket = middle + 1, ticket - count
        scores = self.digits.scores(lo)
        offsets = []
        for width in self.weights(scores):
            ticket, rank = divmod(ticket, width)
            offsets.append(rank)
        assert ticket == 0
        return scores, tuple(offsets)


def finite_controls():
    rng = Random(65537)
    for _ in range(250):
        radices = rng.choices((4, 6, 8, 12), k=rng.randrange(1, 5))
        digits = CarryDigits(
            radices, [rng.randint(0, min(2, (k - 1) // 2)) for k in radices]
        )
        profiles = [[CountPiece(0, 0, (rng.randrange(1, 4),))]]
        for k in radices:
            layer = []
            for _ in range(rng.randrange(1, 5)):
                lower = rng.choice((-200, -30, -2, 0, 7, 50))
                layer.append(
                    CountPiece(
                        lower,
                        lower + rng.choice((3, 20, 80, 500)),
                        (rng.randrange(1, 6), 0, rng.randrange(3)),
                        rng.choice((1, 2, k, 3 * k)),
                        rng.randrange(k),
                    )
                )
            profiles.append(layer)
        counter = WeightedCarryCount(digits, profiles)
        weights = [
            prod(counter.weights(digits.scores(i))) for i in range(digits.suffix[0])
        ]
        assert counter.total() == sum(weights)
        for _ in range(3):
            lo, hi = sorted(rng.choices(range(len(weights)), k=2))
            assert counter.total(lo, hi) == sum(weights[lo : hi + 1])
        if sum(weights):
            ticket = rng.randrange(sum(weights))
            scores, offsets = counter.unrank(ticket)
            index = next(i for i in range(len(weights)) if digits.scores(i) == scores)
            assert sum(weights[:index]) <= ticket < sum(weights[: index + 1])
            assert all(0 <= x < y for x, y in zip(offsets, counter.weights(scores)))
    print(
        "250 random weighted controls with exact counts, prefixes and physical rank boxes"
    )


def large_height_control():
    radix = 1 << 80
    tolerance = (radix - 1) // 4
    cap = radix**3 // 3
    strides = (3 << 42, 3 << 53, 3 << 61)
    digits = CarryDigits([radix] * 3, [tolerance] * 3)
    profiles = [[CountPiece(0, 0, (3,))]] + [
        [CountPiece(-cap, cap, (1, 0, 1) if j == 2 else (1,), stride)]
        for j, stride in enumerate(strides)
    ]
    counter = WeightedCarryCount(digits, profiles)
    widths = [tolerance // stride for stride in strides]
    counts = [2 * width + 1 for width in widths]
    variance = 0
    for j, (width, stride) in enumerate(zip(widths, strides)):
        moment = stride**2 * width * (width + 1) * (2 * width + 1) // 3
        variance += radix ** (2 * (2 - j)) * moment * prod(counts[:j] + counts[j + 1 :])
    expected = 3 * (prod(counts) + variance)
    assert counter.total() == expected
    scores, _ = counter.unrank(expected // 2)
    assert all(value for value in counter.weights(scores))
    print(
        f"large AP control terminal_span_bits={cap.bit_length()} unweighted_digit_space_bits={digits.suffix[0].bit_length()} "
        f"count_bits={expected.bit_length()} work={dict(counter.work)}"
    )


def native_control():
    n, prime, omega, cap = 16, 1153, 194, 4
    height, scale = 50, 9
    error = (scale - 1) // 4
    assert (
        2 * (scale + 1) * height < prime
        and height * (scale - 1) + error * scale**2 < (scale - 1) * scale**2
    )
    weights = [pow(omega, j, prime) for j in range(n)]
    assert independent_audit(weights, prime) == {cap: 32}
    prep = Counter()
    arms = make_replicas(weights, prime, cap, height + 1, [1, scale, scale**2], prep)
    audit_work = Counter()
    histograms = [arm.histogram(audit_work) for arm in arms]
    # Only the first physical source is allowed to be native.
    profiles = [
        [
            CountPiece(value, value, (count,))
            for value, count in sorted(hist.items())
            if not j or value
        ]
        for j, hist in enumerate(histograms)
    ]
    digits = CarryDigits([scale] * 2, [error] * 2)
    counter = WeightedCarryCount(digits, profiles)
    expected = sum(
        histograms[0][0] * histograms[1][a] * histograms[2][scale * a + b]
        for a, b in product(range(-error, error + 1), repeat=2)
        if a and scale * a + b
    )
    assert expected > 0 and counter.total() == expected
    scores, offsets = counter.unrank(expected // 2)
    named_work = Counter()
    for j, (arm, score, offset) in enumerate(zip(arms, scores, offsets)):
        pair = next(
            pair for i, pair in enumerate(arm.named(score, named_work)) if i == offset
        )
        word = assemble(pair, n)
        assert q(word) == cap and (check(word, weights, prime) == 0) == (j == 0)
    print(
        f"native p={prime} verified_energy={cap} tuple_count={expected} one_sample={scores} "
        f"prep={dict(prep)} audit={dict(audit_work)} named={dict(named_work)}"
    )


if __name__ == "__main__":
    finite_controls()
    large_height_control()
    native_control()
