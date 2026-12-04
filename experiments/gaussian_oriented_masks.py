"""Check oriented Gaussian norms and bounded word readings on a complete native ball."""

from dataclasses import dataclass
from itertools import combinations, product
from math import isqrt

from dyadic_quartic_inverse import multiply, sigma
from reflected_quartic_pair import (
    add,
    evaluate,
    norm_to_half,
    reciprocal,
    split_gaussian_polynomial,
    subtract,
    unpack_radix,
)


def crt(residue, modulus, other_residue, other_modulus):
    multiplier = (other_residue - residue) * pow(modulus, -1, other_modulus)
    return residue + modulus * (multiplier % other_modulus)


def centered(value, modulus):
    return (value + modulus // 2) % modulus - modulus // 2


def dot(row, word):
    return sum(x * y for x, y in zip(row, word, strict=True))


def words_through_four(n):
    for energy in range(1, 5):
        for sites in combinations(range(n), energy):
            for signs in product((-1, 1), repeat=energy):
                word = [0] * n
                for site, sign in zip(sites, signs, strict=True):
                    word[site] = sign
                yield energy, tuple(word)
        if energy == 4:
            for site in range(n):
                for value in (-2, 2):
                    word = [0] * n
                    word[site] = value
                    yield energy, tuple(word)


def idempotent(n, p, omega):
    return tuple(pow(omega, -j, p) * pow(n, -1, p) % p for j in range(n))


@dataclass(frozen=True)
class Chart:
    n: int
    p: int
    omega: int
    k: int
    cap: int
    tag_bound: int
    shift: int
    step: int

    @classmethod
    def build(cls, n, p, omega, w, cap, tag_bound):
        b = n // 2
        log_b = b.bit_length() - 1
        assert 2**log_b == b
        k = w + log_b
        m2 = 2 ** (2 * k)
        period = p * m2
        step = (4 * tag_bound // period + 1) * period
        coeff_bound = (1 + tag_bound) ** b
        threshold = max(2 * coeff_bound, 2 * n * (step * cap + tag_bound))
        seed = crt(1, m2, 0, p)
        shift = seed + max(0, (threshold - seed) // period + 1) * period
        assert shift > threshold and step > 4 * tag_bound
        return cls(n, p, omega, k, cap, tag_bound, shift, step)

    @property
    def b(self):
        return self.n // 2

    def stages(self, tag, energy):
        t = self.shift + energy * self.step
        value = subtract((t,) + (0,) * (self.n - 1), tag)
        yield 1, value
        while len(value) > 2:
            value = norm_to_half(value)
            yield self.n // len(value), value

    def target(self, tag, energy):
        return next(value for j, value in self.stages(tag, energy) if j == self.b)

    def reading(self, target):
        stride = self.b * 2**self.k
        numerator = 1 - target[0]
        assert numerator % stride == 0
        return (numerator // stride) % (2**self.k // self.b)

    def native_residue(self, target):
        return evaluate(target, pow(self.omega, self.b, self.p), self.p)

    def energy_from_target(self, target):
        radius = 2 * self.b * self.tag_bound * self.shift ** (self.b - 1)
        lo, hi = 1, self.cap
        while lo < hi:
            mid = (lo + hi) // 2
            t = self.shift + self.step * mid
            if target[0] > t**self.b + radius:
                lo = mid + 1
            else:
                hi = mid
        center = (self.shift + self.step * lo) ** self.b
        if abs(target[0] - center) > radius:
            raise ValueError("Point misses all affordable energy bands")
        return lo

    def recover(self, target, encode, invert_root):
        energy = self.energy_from_target(target)
        t = self.shift + energy * self.step
        coefficients = unpack_radix(target, self.b, t)
        words = set()
        for root in split_gaussian_polynomial(coefficients, self.n):
            word = invert_root(root)
            if word is None or dot(word, word) != energy:
                continue
            if evaluate(word, self.omega, self.p) != 0:
                continue
            if encode(word) == root and self.target(root, energy) == target:
                words.add(word)
        return words


def affine_chart(n, p, omega, w, cap, row):
    eps = idempotent(n, p, omega)
    a = (row[0], *(-row[n - j] for j in range(1, n)))
    k = w + (n // 2).bit_length() - 1
    m2 = 2 ** (2 * k)
    c = tuple(crt((2**k * x) % m2, m2, z, p) for x, z in zip(a, eps, strict=True))
    d = tuple(crt(0, m2, (j == 0) - z, p) for j, z in enumerate(eps))
    inv_c = reciprocal(c)
    l1_bound = isqrt(n * cap) + int(isqrt(n * cap) ** 2 < n * cap)
    bound = sum(map(abs, d)) + sum(map(abs, c)) * l1_bound

    def encode(word):
        return add(d, multiply(c, word))

    def invert_root(root):
        candidate = multiply(inv_c, subtract(root, d))
        if any(value.denominator != 1 for value in candidate):
            return None
        return tuple(int(value) for value in candidate)

    return Chart.build(n, p, omega, w, cap, bound), encode, invert_root


def nonlinear_chart(n, p, omega, w, cap, mask):
    k = w + (n // 2).bit_length() - 1
    m2 = 2 ** (2 * k)
    m = 2 * p * (isqrt(cap) + 2) + 1
    eps = idempotent(n, p, omega)

    def encode(word):
        symbol = mask(word)
        at_p = add(multiply(eps, word), tuple((j == 0) - x for j, x in enumerate(eps)))
        low = (2**k * symbol,) + (0,) * (n - 1)
        return tuple(
            crt(crt(x, m2, y, p), m2 * p, digit, m)
            for x, y, digit in zip(low, at_p, word, strict=True)
        )

    def invert_root(root):
        return tuple(centered(x, m) for x in root)

    return Chart.build(n, p, omega, w, cap, n * m * p * m2), encode, invert_root


def bit_plane_chart(n, p, omega, cap, rows):
    width = len(rows)
    weights = [2**i for i in range(width - 1)] + [-(2 ** (width - 1))]
    w = 1 + sum(sum(map(abs, row)) for row in rows).bit_length()
    k = w + (n // 2).bit_length() - 1
    m2 = 2 ** (2 * k)
    m = 2 * p * (isqrt(cap) + 2) + 1
    eps = idempotent(n, p, omega)

    def lift(dyadic, odd, recovery):
        return crt(crt(dyadic % m2, m2, odd, p), m2 * p, recovery, m)

    d = tuple(lift(0, (j == 0) - x, 0) for j, x in enumerate(eps))
    channels = []
    for row, weight in zip(rows, weights, strict=True):
        dual = (row[0], *(-row[n - j] for j in range(1, n)))
        coefficients = tuple(
            lift(2**k * x, weight * z, weight if j == 0 else 0)
            for j, (x, z) in enumerate(zip(dual, eps, strict=True))
        )
        channels.append(coefficients)
    bound = sum(map(abs, d)) + n * sum(sum(map(abs, c)) for c in channels)

    def planes(word):
        return [tuple((digit >> index) & 1 for digit in word) for index in range(width)]

    def encode(word):
        tag = d
        for channel, bits in zip(channels, planes(word), strict=True):
            tag = add(tag, multiply(channel, bits))
        return tag

    def score(word):
        return sum(dot(row, bits) for row, bits in zip(rows, planes(word), strict=True))

    def invert_root(root):
        return tuple(centered(x, m) for x in root)

    return Chart.build(n, p, omega, w, cap, bound), encode, invert_root, score, 2**w


def main():
    n, p, omega, cap = 8, 97, 8, 4
    primary_row = (1, -1, 2, 1, 3, -2, 1, 4)
    chart, encode, invert = affine_chart(n, p, omega, 5, cap, primary_row)
    row7 = (-3, 0, 1, 2, -1, -2, 3, 1)
    row11 = (4, -3, 1, 5, 4, -2, -5, 0)
    radix = 64
    packed_row = tuple(x + radix * y for x, y in zip(row7, row11, strict=True))
    packed, pack_word, _ = affine_chart(n, p, omega, 12, cap, packed_row)

    def digit_mask(word):
        return (
            sum(
                (j + 1) * (digit < 0) + (2 * j + 3) * (abs(digit) % 2)
                for j, digit in enumerate(word)
            )
            % 7
        )

    nonlinear, encode_digits, invert_digits = nonlinear_chart(
        n, p, omega, 3, cap, digit_mask
    )
    bit_rows = [tuple((3 * j + index) % 7 - 3 for j in range(n)) for index in range(4)]
    plane_chart, plane_word, invert_plane, bit_score, score_modulus = bit_plane_chart(
        n, p, omega, cap, bit_rows
    )
    a = (primary_row[0], *(-primary_row[n - j] for j in range(1, n)))
    count = 0
    shells = [0] * (cap + 1)
    distance_ranges = [None] * (cap + 1)
    winner = None
    for energy, word in words_through_four(n):
        count += 1
        native = evaluate(word, omega, p)
        physical_rows = multiply(a, word)
        stages = list(chart.stages(encode(word), energy))
        for j, value in stages:
            assert evaluate(value, pow(omega, j, p), p) == (-1) ** j * native % p
            for site, coefficient in enumerate(value):
                expected = (site == 0) - 2**chart.k * j * physical_rows[site * j]
                assert (coefficient - expected) % (2 ** (2 * chart.k)) == 0
        target = stages[-1][1]
        assert chart.native_residue(target) == native
        assert chart.reading(target) == dot(primary_row, word) % 32
        assert chart.energy_from_target(target) == energy
        distance = (target[0] - chart.shift**chart.b) ** 2 + target[1] ** 2
        old = distance_ranges[energy]
        if old is None:
            distance_ranges[energy] = (distance, distance)
        else:
            distance_ranges[energy] = (min(old[0], distance), max(old[1], distance))

        pair_target = packed.target(pack_word(word), energy)
        assert packed.native_residue(pair_target) == native
        score = packed.reading(pair_target)
        first = centered(score, radix)
        second = centered((score - first) // radix, radix)
        assert (first, second) == (dot(row7, word), dot(row11, word))
        assert (first % 7, second % 11) == (dot(row7, word) % 7, dot(row11, word) % 11)

        nonlinear_target = nonlinear.target(encode_digits(word), energy)
        assert nonlinear.native_residue(nonlinear_target) == native
        assert nonlinear.reading(nonlinear_target) == digit_mask(word)
        assert nonlinear.energy_from_target(nonlinear_target) == energy
        plane_target = plane_chart.target(plane_word(word), energy)
        assert plane_chart.native_residue(plane_target) == native
        assert centered(plane_chart.reading(plane_target), score_modulus) == bit_score(
            word
        )
        if native == 0:
            shells[energy] += 1
            if winner is None or distance < winner[0]:
                winner = (distance, word, target, nonlinear_target)

    assert count == 1712 and shells[1:] == [0, 0, 0, 16]
    assert all(distance_ranges[e][1] < distance_ranges[e + 1][0] for e in range(1, cap))
    _, winning_word, winning_target, winning_digit_target = winner
    words = chart.recover(winning_target, encode, invert)
    digit_words = nonlinear.recover(winning_digit_target, encode_digits, invert_digits)
    assert winning_word in words and winning_word in digit_words
    plane_target = plane_chart.target(plane_word(winning_word), cap)
    plane_words = plane_chart.recover(plane_target, plane_word, invert_plane)
    assert winning_word in plane_words

    foreign = (-1, 1, 0, 0, 0, 1, 0, 1)
    native_conjugate = sigma(foreign, -3 * (1 + n))
    assert chart.native_residue(chart.target(encode(foreign), cap)) == 1
    assert chart.native_residue(chart.target(encode(native_conjugate), cap)) == 0

    print("Physical words checked; native counts by energy:", count, shells[1:])
    print(
        "Min/max distance squared bit lengths by shell:",
        [(lo.bit_length(), hi.bit_length()) for lo, hi in distance_ranges[1:]],
    )
    print(
        "Supplied affine / nonlinear target native preimages:",
        len(words),
        len(digit_words),
    )
    print("Affine bit-plane target native preimages:", len(plane_words))
    print(
        "Winning physical word; original / conjugated control residues:",
        winning_word,
        (1, 0),
    )


if __name__ == "__main__":
    main()
