"""Check one-fiber transport and shortest witnesses on a native half-ball."""

from collections import defaultdict
from math import isqrt


def integer_ball(dimension, cap):
    word = [0] * dimension

    def walk(position, remaining):
        if position == dimension:
            yield tuple(word), cap - remaining
            return
        radius = isqrt(remaining)
        for digit in range(-radius, radius + 1):
            word[position] = digit
            yield from walk(position + 1, remaining - digit * digit)

    yield from walk(0, cap)


def difference(left, right):
    return tuple(a - b for a, b in zip(left, right))


def length(word):
    return sum(digit * digit for digit in word)


def unit_neighbors(word, half_words):
    yield word
    for index in range(len(word)):
        for step in (-1, 1):
            moved = word[:index] + (word[index] + step,) + word[index + 1 :]
            if moved in half_words:
                yield moved


def replay(dimension, prime, root, known_cap):
    weights = [pow(root, j, prime) for j in range(dimension)]

    def key(word):
        return sum(a * b for a, b in zip(weights, word)) % prime

    minima = [
        grade
        for word, grade in integer_ball(dimension, known_cap)
        if grade and key(word) == 0
    ]
    minimum = min(minima)
    half_cap = (minimum + 1) // 2
    overshoot = half_cap + 1 + 2 * isqrt(half_cap)
    half_words = {}
    light = defaultdict(list)
    enlarged = defaultdict(list)
    for word, grade in integer_ball(dimension, overshoot):
        value = key(word)
        enlarged[value].append(word)
        if grade <= half_cap:
            half_words[word] = value
            light[value].append(word)

    no_cut = None
    transport = None
    first_shell_sources = sum(
        any(length(difference(left, right)) == minimum for right in same_key)
        for same_key in light.values()
        for left in same_key
    )
    for anchor, value in half_words.items():
        if not length(anchor) or len(light[value]) != 1:
            continue
        neighbors = tuple(unit_neighbors(anchor, half_words))
        if len(enlarged[value]) == 1 and len(neighbors) > 1 and no_cut is None:
            assert all(len(light[half_words[x]]) == 1 for x in neighbors)
            no_cut = anchor, len(neighbors)
        direct = {
            difference(x, v) for x in neighbors for v in light[half_words[x]] if v != x
        }
        transported = set()
        for y in enlarged[value]:
            if y == anchor:
                continue
            native = difference(anchor, y)
            assert key(native) == 0
            if any(difference(x, native) in half_words for x in neighbors):
                transported.add(native)
        assert direct == transported
        if transport is None and any(length(native) == minimum for native in direct):
            transport = anchor, len(enlarged[value]), len(direct)

    print(
        f"degree {dimension}, prime {prime}, minimum {minimum}, "
        f"half cap {half_cap}, overshoot {overshoot}, half words {len(half_words)}"
    )
    print(f"certified rejected neighborhood {no_cut}")
    print(f"failed ordinary anchor and transported minimum {transport}")
    print(f"first-shell one-sided mass {first_shell_sources}/{len(half_words)}")
    return no_cut, transport


if __name__ == "__main__":
    _, positive = replay(8, 65_537, 4, 17)
    negative, _ = replay(4, 673, 64, 31)
    assert positive is not None and negative is not None
