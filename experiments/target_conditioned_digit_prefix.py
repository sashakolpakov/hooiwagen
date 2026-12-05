"""Count a named exact raw carry without listing the signed score support."""

from collections import Counter
from itertools import product
from math import comb, prod

from joint_raw_target import brute_words
from overflow_regression_cuts import first_overflow, terminal_targets


def digits(value, base, width):
    row = []
    for _ in range(width):
        value, digit = divmod(value, base)
        row.append(digit)
    assert value == 0
    return row


def count_exact(weights, target, base, pin=()):
    absolute = [abs(a) for a in weights]
    rhs, remainder = divmod(sum(absolute) + target, 2)
    if remainder or not 0 <= rhs <= sum(absolute):
        return 0, 0
    upper = sum(absolute)
    width = 1
    while upper >= base:
        upper //= base
        width += 1
    target_digits = digits(rhs, base, width)
    fixed = {
        i: int(sign * (1 if weights[i] >= 0 else -1) > 0) for i, sign in enumerate(pin)
    }
    births = [Counter() for _ in range(width)]
    pinned_one = [Counter() for _ in range(width)]
    free_births = [Counter() for _ in range(width)]
    free_zero = 0
    for i, a in enumerate(absolute):
        if not a:
            free_zero += i not in fixed
            continue
        row = 0
        while a % base == 0:
            a //= base
            row += 1
        births[row][a] += 1
        if i in fixed:
            pinned_one[row][a] += fixed[i]
        else:
            free_births[row][a] += 1

    states = Counter({(0, ()): 1})
    active = Counter()
    peak = 1
    for row in range(width):
        old_types = sorted(active)
        new_types = sorted(births[row])
        combined_types = sorted(set(old_types) | set(new_types))
        next_active = Counter()
        for u, multiplicity in (active + births[row]).items():
            if u >= base:
                next_active[u // base] += multiplicity
        next_types = sorted(next_active)
        possible = []
        for free_selected in product(
            *(range(free_births[row][u] + 1) for u in new_types)
        ):
            fresh = {
                u: n + pinned_one[row][u] for u, n in zip(new_types, free_selected)
            }
            ways = prod(
                comb(free_births[row][u], n) for u, n in zip(new_types, free_selected)
            )
            possible.append((fresh, ways))
        new = Counter()
        for (carry, bits), count in states.items():
            old = dict(zip(old_types, bits))
            for fresh, multiplicity in possible:
                assigned = {u: old.get(u, 0) + fresh.get(u, 0) for u in combined_types}
                partial = carry + sum((u % base) * v for u, v in assigned.items())
                next_carry, rem = divmod(partial - target_digits[row], base)
                if rem or not 0 <= next_carry <= len(weights):
                    continue
                merged = Counter()
                for u, selected in assigned.items():
                    if u >= base:
                        merged[u // base] += selected
                state_bits = tuple(merged[u] for u in next_types)
                new[next_carry, state_bits] += count * multiplicity
        active, states = next_active, new
        peak = max(peak, len(states))
    assert not active
    return states[0, ()] << free_zero, peak


def words_at(weights, target, base):
    live = [()]
    for _ in weights:
        live = [
            prefix + (sign,)
            for prefix in live
            for sign in (-1, 1)
            if count_exact(weights, target, base, prefix + (sign,))[0]
        ]
    return live


def main():
    n, prime, root, grade = 16, 65537, 2, 19
    ordinary = [pow(root, i, prime) for i in range(n)]
    magnitudes = [1] * (n - 1) + [2]
    scale, _, edges, _, width = first_overflow(ordinary, prime, grade, 1)
    assert scale == 1
    weights = []
    state = (0, 0)
    for size, row in zip(magnitudes, edges):
        choices = {(source, digit): (dest, error) for source, dest, digit, error in row}
        plus, minus = choices[state, size], choices[state, -size]
        assert plus == (minus[0], -minus[1])
        state = plus[0]
        weights.append(plus[1])
    assert state == (grade, 0) and (state, 0) in set(
        terminal_targets(edges, prime, scale)
    )
    assert weights == [2**i for i in range(n - 1)] + [-1]
    count, peak = count_exact(weights, 0, 2)
    assert count == 2 and peak <= 2
    words = words_at(weights, 0, 2)
    assert len(words) == count
    for signs in words:
        word = [x * a for x, a in zip(signs, magnitudes)]
        assert sum(x * x for x in word) == grade
        assert sum(x * b for x, b in zip(signs, weights)) == 0
        assert sum(x * a for x, a in zip(word, ordinary)) % prime == 0
    exact_low = [
        sum(x * x for x in word)
        for word in brute_words(n, 5)
        if any(word) and sum(x * a for x, a in zip(word, ordinary)) % prime == 0
    ]
    assert min(exact_low) == 5
    print(
        f"native n={n} first rounded Q={scale}, original width {width}, grade {grade}"
    )
    print(
        f"{2**n:,} actual paths, {count} exact carry-zero words, maximum live carry width {peak}"
    )


def common_large_tail():
    size = 72
    weights = [(1 << size) + (1 << i) for i in range(size)]
    planted = tuple(1 if i % 3 == 0 else -1 for i in range(size))
    target = sum(a * x for a, x in zip(weights, planted))
    count, peak = count_exact(weights, target, 2)
    assert count == 1 and words_at(weights, target, 2) == [planted]
    print(
        f"{size} crossing signs with the common large tail: one exact word, maximum width {peak}"
    )


if __name__ == "__main__":
    main()
    common_large_tail()
