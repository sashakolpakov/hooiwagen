"""Verify balanced integer splits and native first-shell multiplicity bounds."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt, prod

from flint import arb, ctx


def energy(word):
    return sum(value * value for value in word)


def split_targets(word):
    support = [i for i, value in enumerate(word) if value]
    weights = [word[i] ** 2 for i in support]
    total = sum(weights)
    low = total // 2
    high = (total + 1) // 2
    outputs = Counter()
    for start in range(1 << len(support)):
        mask = start
        left = sum(weight for j, weight in enumerate(weights) if mask & (1 << j))
        shared = None
        for j, weight in enumerate(weights):
            if low <= left <= high:
                break
            following = left + (weight if not mask & (1 << j) else -weight)
            if (left < low and following > high) or (left > high and following < low):
                mask &= ~(1 << j)
                left = min(left, following)
                a = high - left
                b = high - (total - left - weight)
                coefficient = word[support[j]]
                piece = abs(coefficient) - isqrt(b)
                assert 0 < piece < abs(coefficient) and piece <= isqrt(a)
                shared = support[j], piece if coefficient > 0 else -piece
                break
            mask ^= 1 << j
            left = following
        else:
            assert low <= left <= high
        u = [0] * len(word)
        for j, i in enumerate(support):
            if mask & (1 << j):
                u[i] = word[i]
        if shared:
            u[shared[0]] = shared[1]
        v = tuple(a - b for a, b in zip(u, word))
        assert energy(u) <= high and energy(v) <= high
        assert sum(a != 0 and b != 0 for a, b in zip(u, v)) <= 1
        outputs[tuple(u), v] += 1
    assert max(outputs.values()) <= len(support) + 1
    assert len(outputs) * (len(support) + 1) >= 1 << len(support)
    return outputs


def allocation_splits(word):
    support = tuple(j for j, c in enumerate(word) if c)
    digits = tuple(abs(word[j]) for j in support)
    cap = (energy(word) + 1) // 2
    starts = prod(c + 1 for c in digits)
    outputs = Counter()
    for initial in product(*(range(c + 1) for c in digits)):
        left = list(initial)
        qa = energy(left)
        qb = energy([c - a for a, c in zip(left, digits)])
        for i, c in enumerate(digits):
            if max(qa, qb) <= cap:
                break
            a = left[i]
            next_a = qa - a * a + (c - a) ** 2
            next_b = qb - (c - a) ** 2 + a * a
            if (qa > cap and next_b > cap) or (qb > cap and next_a > cap):
                room_a = cap - (qa - a * a)
                room_b = cap - (qb - (c - a) ** 2)
                assert room_a >= 0 and room_b >= 0
                left[i] = max(0, c - isqrt(room_b))
                assert left[i] <= isqrt(room_a)
                break
            left[i] = c - a
            qa, qb = next_a, next_b
        u = [0] * len(word)
        for i, value in zip(support, left):
            u[i] = value if word[i] > 0 else -value
        v = tuple(a - b for a, b in zip(u, word))
        assert energy(u) <= cap and energy(v) <= cap
        outputs[tuple(u), v] += 1
    denominator = 1 + 2 * len(support) + sum(digits)
    assert sum(outputs.values()) == starts and max(outputs.values()) <= denominator
    assert len(outputs) * denominator >= starts
    return outputs


def all_digit_control():
    checked = 0
    examples = ((51, -3, 2, 1, 1), (1, -83, 1, 1, 1), (-12, 0, 11, 10, 1))
    for word in product(range(-3, 4), repeat=5):
        if any(word):
            split_targets(word)
            checked += 1
    for word in examples:
        split_targets(word)
        checked += 1
    for word in product(range(4), repeat=5):
        if any(word):
            allocation_splits(word)
    for word in examples:
        allocation_splits(word)
    return checked, 1023 + len(examples)


def integer_ball(dimension, cap, prefix=(), used=0):
    if len(prefix) == dimension:
        yield used, prefix
        return
    radius = isqrt(cap - used)
    for digit in range(-radius, radius + 1):
        yield from integer_ball(dimension, cap, (*prefix, digit), used + digit * digit)


def native_control(dimension, prime, root, minimum):
    powers = tuple(pow(root, j, prime) for j in range(dimension))
    assert pow(root, dimension, prime) == prime - 1

    def residue(word):
        return sum(digit * weight for digit, weight in zip(word, powers)) % prime

    reference = set()
    for grade, word in integer_ball(dimension, minimum):
        if grade and residue(word) == 0:
            assert grade == minimum
            reference.add(word)

    fibers = defaultdict(list)
    for _, word in integer_ball(dimension, (minimum + 1) // 2):
        fibers[residue(word)].append(word)
    found = Counter()
    for words in fibers.values():
        assert len(words) <= 2 * dimension + 1
        for i, u in enumerate(words):
            for v in words[i + 1 :]:
                difference = tuple(a - b for a, b in zip(u, v))
                grade = energy(difference)
                assert grade >= minimum
                if grade == minimum:
                    found[difference] += 1
                    found[tuple(-a for a in difference)] += 1
    assert set(found) == reference
    lower = Fraction(0)
    for word in reference:
        support = sum(value != 0 for value in word)
        lower += Fraction(1 << support, support + 1)
        assert found[word] >= max(
            len(split_targets(word)), len(allocation_splits(word))
        )
    size = sum(map(len, fibers.values()))
    assert lower <= sum(found.values()) <= 2 * dimension * size
    return len(reference), size, max(map(len, fibers.values())), sum(found.values())


def near_shell_control():
    dimension, minimum, cap = 4, 64, 72
    radius = (cap + 1) // 2
    t = (2 * radius - minimum) // 2
    assert 64 * dimension * t**2 == minimum**2

    def label(word):
        x, y, z, w = word
        return (8 * x - y) % 64, y % 8, z % 8, w % 8

    reference = {
        word
        for grade, word in integer_ball(dimension, cap)
        if grade and label(word) == (0, 0, 0, 0)
    }
    assert {energy(word) for word in reference} == {64, 65}

    fibers = defaultdict(list)
    for _, word in integer_ball(dimension, radius):
        fibers[label(word)].append(word)
    found = Counter()
    max_dot = 0
    for words in fibers.values():
        assert len(words) <= 1 + 4 * dimension * isqrt(dimension)
        for i, u in enumerate(words):
            for v in words[i + 1 :]:
                max_dot = max(max_dot, sum(a * b for a, b in zip(u, v)))
                difference = tuple(a - b for a, b in zip(u, v))
                grade = energy(difference)
                assert grade >= minimum
                if grade <= cap:
                    found[difference] += 1
                    found[tuple(-a for a in difference)] += 1
    assert set(found) == reference and 0 < max_dot <= t
    assert all(found[word] >= len(split_targets(word)) for word in reference)
    return len(reference), max(map(len, fibers.values())), max_dot, sum(found.values())


def theta_upper(z, last=8):
    return (
        1
        + 2 * sum(z ** (j * j) for j in range(1, last + 1))
        + 2 * z ** ((last + 1) ** 2) / (1 - z ** (2 * last + 3))
    )


def entropy_control():
    ctx.prec = 100

    def interval(value):
        value = Fraction(value)
        return arb(value.numerator) / value.denominator

    def log2(value):
        return interval(value).log() / arb(2).log()

    def low_support_bound(support, z, cap):
        bits = -interval(support) * log2(support) - interval(1 - support) * log2(
            1 - support
        )
        term = theta_upper(z) - 1
        assert 0 < support / ((1 - support) * term) < 1
        return bits + interval(support) * log2(term) - interval(cap) * log2(z)

    cap = Fraction(6731, 100000)
    h = log2(theta_upper(Fraction(1, 57))) + interval(cap / 2) * log2(57)
    small = low_support_bound(Fraction(24, 1000), Fraction(39, 50), cap)
    typical = low_support_bound(Fraction(286, 10000), Fraction(3, 4), cap)
    assert h < arb("0.2460593")
    assert small < arb("0.2201")
    assert typical < arb("0.2498")
    assert h - arb("0.024") < arb("0.2221")
    assert h - arb("0.0286") < arb("0.2175")

    def allocation_bound(power, threshold):
        u = interval(power)
        summation = 1 + 2 * sum(arb(j) ** (-u) for j in range(2, 65))
        summation += 2 * arb(64) ** (1 - u) / (u - 1)
        return u * interval(threshold) + summation.log() / arb(2).log()

    uniform_weight = Fraction(2828, 100000)
    typical_weight = Fraction(33465, 1000000)
    weighted = allocation_bound(Fraction(19, 3), uniform_weight)
    rare_weight = allocation_bound(6, typical_weight)
    assert weighted < arb("0.2178") and h - interval(uniform_weight) < arb("0.2178")
    assert rare_weight < arb("0.24999") and h - interval(typical_weight) < arb("0.2126")
    return h, small, typical, weighted, rare_weight


def main():
    words, allocations = all_digit_control()
    print(
        f"All-digit whole-site paths verified on {words} words; full allocations on {allocations}"
    )
    for fixture in ((8, 881, 767, 7), (8, 10193, 3604, 11), (16, 1601, 109, 5)):
        print(
            f"{fixture}: (minima, half-ball words, max fiber, ordered pairs) {native_control(*fixture)}"
        )
    print(
        f"Near-shell control (words, max fiber, max dot, ordered pairs) {near_shell_control()}"
    )
    print(
        f"Certified rates for half-ball, low support and rare support {entropy_control()}"
    )


if __name__ == "__main__":
    main()
