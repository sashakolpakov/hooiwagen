"""Exact variance and translated subwindow pricing for greedy interval sections.

Run python3 experiments/greedy_window_variance.py. The shared rope prices
without expanding the interval. Small replays check every subwindow against
direct decoding. A translated copy preserves differences and variance; its
absolute residue can change, so it cannot stand in for a prescribed target.
"""

from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction

if __package__:
    from .overflow_word_exchange import add, blocks, decode, dot, negative, norm, search
else:
    from overflow_word_exchange import add, blocks, decode, dot, negative, norm, search


@dataclass(frozen=True)
class Stats:
    size: int
    total: tuple
    squares: int

    def shift(self, move):
        total = tuple(a + self.size * b for a, b in zip(self.total, move))
        return Stats(self.size, total, self.squares + 2 * dot(move, self.total) + self.size * norm(move))

    def plus(self, other):
        return Stats(self.size + other.size, add(self.total, other.total), self.squares + other.squares)

    def variance(self):
        return Fraction(self.size * self.squares - norm(self.total), self.size ** 2)


@dataclass(eq=False, frozen=True)
class Node:
    stats: Stats
    children: tuple = ()


@dataclass(frozen=True)
class Ref:
    node: Node
    offset: tuple

    def shift(self, move):
        return Ref(self.node, add(self.offset, move))

    def stats(self):
        return self.node.stats.shift(self.offset)

    def children(self):
        return tuple(child.shift(self.offset) for child in self.node.children)


def join(left, right):
    node = Node(left.stats().plus(right.stats()), (left, right))
    return Ref(node, (0,) * len(left.offset))


def subrope(ref, start, end):
    if start == 0 and end == ref.node.stats.size:
        return ref
    left, right = ref.children()
    cut = left.node.stats.size
    if end <= cut:
        return subrope(left, start, end)
    if start >= cut:
        return subrope(right, start - cut, end - cut)
    return join(subrope(left, start, cut), subrope(right, 0, end - cut))


def build(base, chain):
    ref = Ref(Node(Stats(1, base, norm(base))), (0,) * len(base))
    for step, move, previous in chain:
        size = ref.node.stats.size
        assert previous == size - 1 and 1 <= step <= size
        # Above the old last index, greedy backtracking uses its final 'step' entries.
        ref = join(ref, subrope(ref, size - step, size).shift(move))
    return ref


def grid(limit, keep):
    points = [1]
    while points[-1] < limit:
        points.append(min(limit, points[-1] * keep.denominator // keep.numerator + 1))
    return points


def catalog(root, keep):
    """One actual occurrence per shared node; intervals use half-open indices."""
    locations, windows = {}, set()
    stack = [(root.node, 0)]
    while stack:
        node, start = stack.pop()
        if node in locations:
            continue
        locations[node] = start
        if not node.children:
            windows.add((start, start + 1))
            continue
        left, right = (child.node for child in node.children)
        cut = start + left.stats.size
        windows.update((cut - a, cut + b) for a in grid(left.stats.size, keep)
                       for b in grid(right.stats.size, keep))
        stack.extend(((right, cut), (left, start)))
    return locations, windows


def trimmed_pair(root, start, end, locations, keep):
    """Locate the smallest crossing node and map its trim to the canonical copy."""
    node, origin = root.node, 0
    while node.children:
        left, right = (child.node for child in node.children)
        cut = origin + left.stats.size
        if end <= cut:
            node = left
        elif start >= cut:
            node, origin = right, cut
        else:
            def down(wanted, limit):
                points = grid(limit, keep)
                return points[bisect_right(points, wanted) - 1]
            start = cut - down(cut - start, left.stats.size)
            end = cut + down(end - cut, right.stats.size)
            break
    shift = locations[node] - origin
    return (start, end), (start + shift, end + shift)


def make_chain(step_moves):
    chain, previous = [], 0
    for step, move in step_moves:
        chain.append((step, move, previous))
        previous += step
    return chain


def direct_stats(words):
    total = tuple(sum(column) for column in zip(*words))
    return Stats(len(words), total, sum(map(norm, words)))


def check_small(label, base, chain, keep, native=None):
    root = build(base, chain)
    size = root.node.stats.size
    words = [decode(base, chain, j, False) for j in range(size)]
    locations, windows = catalog(root, keep)
    shortened = moved = key_changes = 0
    for i in range(size):
        for j in range(i + 1, size + 1):
            expected = direct_stats(words[i:j])
            assert subrope(root, i, j).stats() == expected
            (a, b), (c, d) = trimmed_pair(root, i, j, locations, keep)
            assert (c, d) in windows and i <= a < b <= j
            assert b - a == d - c and b - a >= keep * (j - i)
            move = add(words[c], negative(words[a]))
            assert all(add(x, move) == y for x, y in zip(words[a:b], words[c:d]))
            priced = subrope(root, c, d).stats()
            assert priced == direct_stats(words[a:b]).shift(move)
            assert keep * priced.variance() <= expected.variance()
            shortened += (b - a != j - i)
            moved += any(move)
            if native:
                heights, prime = native
                key_changes += dot(heights, move) % prime != 0
    print(f"{label}: {size} words, {len(locations)} shared nodes, {len(windows)} candidate windows, "
          f"{size*(size+1)//2} checked, {shortened} trimmed, {moved} translated")
    return shortened, moved, key_changes


def native_chain():
    n, p, omega = 8, 97, 8
    status, _, energy, details, _, _ = search(n, p, omega, 3, n, (1, 2, 3))
    assert status == "exchange"
    _, x, y, (scale, expected_steps, _, _, _) = details
    heights = tuple(pow(omega, i, p) for i in range(n))
    base, steps = x, []
    for move in blocks(x, y, energy):
        step = scale * dot(heights, move) % p
        if step > p // 2:
            base, move, step = add(base, move), negative(move), p - step
        if step:
            steps.append((step, move))
    retained, size = [], 1
    for step, move in sorted(steps):
        if step <= size:
            retained.append((step, move))
            size += step
    assert tuple(step for step, _ in retained) == expected_steps == (1, 2)
    return base, make_chain(retained), (heights, p)


def main():
    keep = Fraction(3, 4)
    for steps in ((1, 1, 2, 3, 5, 8, 13), (1, 2, 3, 7, 9, 16, 18)):
        chain = make_chain((step, (j - 2, (-1) ** j, j * j)) for j, step in enumerate(steps))
        shortened, moved, _ = check_small("Synthetic", (4, -3, 1), chain, keep)
        assert shortened and moved
    base, chain, native = native_chain()
    _, _, key_changes = check_small("Native p=97", base, chain, keep, native)
    assert key_changes > 0
    print(f"  {key_changes} canonical substitutions change the native key")

    moves = [(j + 1, (-1) ** j) for j in range(70)]
    large = build((0, 0), make_chain((1 << j, move) for j, move in enumerate(moves)))
    assert large.node.stats.size == 1 << 70
    assert large.stats().variance() == Fraction(sum(map(norm, moves)), 4)
    assert subrope(large, 1 << 69, 1 << 70).stats().variance() == Fraction(sum(map(norm, moves[:-1])), 4)
    print("PASS: exact full and half-window variances at length 2^70 without expansion")


if __name__ == "__main__":
    main()
