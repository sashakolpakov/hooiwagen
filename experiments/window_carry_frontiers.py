"""Exact subset-fiber search with bounded normalized group and CRT frontiers.

Each height stores up to two distinct physical words, enough to detect whether
a prescribed residue has a nonzero lift. An exceeded cap is inconclusive.
The algorithm does not compare energies of words dropped at a tied height.
"""

from dataclasses import dataclass
from itertools import chain
from math import gcd, lcm


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def two(words):
    kept = []
    for word in words:
        if word not in kept:
            kept.append(word)
            if len(kept) == 2:
                break
    return tuple(kept)


def group_table(items, base):
    table = {0: (base,)}
    for step, word in items:
        new = dict(table)
        for h, lifts in table.items():
            at = h + step
            new[at] = two(chain(new.get(at, ()), (add(x, word) for x in lifts)))
        table = new
    return table


@dataclass(frozen=True)
class Cut:
    left: int
    right: int
    left_gcd: int
    right_gcd: int

    def width(self):
        period = lcm(self.left_gcd, self.right_gcd)
        return 1 + min(self.left, self.right) // period if period else 1

    def heights(self, target):
        if not self.left_gcd:
            return (0,)
        if not self.right_gcd:
            return (target,)
        g, h = self.left_gcd, self.right_gcd
        common = gcd(g, h)
        if target % common:
            return ()
        modulus = h // common
        residue = 0 if modulus == 1 else g * (target // common * pow(g // common, -1, modulus) % modulus)
        period = g * modulus
        low, high = max(0, target - self.right), min(self.left, target)
        return range(low + (residue - low) % period, high + 1, period)


def partition(steps, group_cap, width_cap):
    prefix, g, suffix_g = [0], [0], [0]
    for step in steps:
        prefix.append(prefix[-1] + step)
        g.append(gcd(g[-1], step))
    for step in reversed(steps):
        suffix_g.append(gcd(suffix_g[-1], step))
    cuts = [Cut(total, prefix[-1] - total, g[i], suffix_g[len(steps) - i])
            for i, total in enumerate(prefix)]
    best = {0: (0, None)}
    for i, divisor in enumerate(steps):
        if i not in best:
            continue
        length = 0
        for j in range(i, len(steps)):
            unit, rem = divmod(steps[j], divisor)
            if rem or unit > length + 1 or length + unit > group_cap:
                break
            length += unit
            count = best[i][0] + 1
            if cuts[j + 1].width() <= width_cap and (j + 1 not in best or count < best[j + 1][0]):
                best[j + 1] = count, i
    end = len(steps)
    if end not in best:
        raise OverflowError("no partition meets both caps")
    groups = []
    while end:
        start = best[end][1]
        groups.append((start, end, cuts[end]))
        end = start
    return list(reversed(groups))


class CarrySearch:
    def __init__(self, p, row, scale, base, moves, group_cap, width_cap):
        assert p > 1 and gcd(scale, p) == 1 and min(group_cap, width_cap) >= 1
        positive, zeros = [], []
        for move in moves:
            h = scale * dot(row, move) % p
            if 2 * h > p:
                base = add(base, move)
                move = tuple(-x for x in move)
                h = p - h
            (positive if h else zeros).append((h, move))
        positive.sort(key=lambda item: item[0])
        steps = [h for h, _ in positive]
        self.groups = []
        origin = (0,) * len(base)
        for i, j, cut in partition(steps, group_cap, width_cap):
            divisor = steps[i]
            items = [(h // divisor, w) for h, w in positive[i:j]]
            table = group_table(items, origin)
            assert len(table) == 1 + sum(h for h, _ in items)
            self.groups.append((divisor, table, cut))
        self.base_lifts = group_table(zeros, base)[0]
        self.base_residue = dot(row, base) % p
        self.p, self.row, self.scale, self.total = p, row, scale, sum(steps)

    def query(self, residue):
        first = self.scale * (residue - self.base_residue) % self.p
        result = ()
        peak, probes, totals = 0, 0, 0
        for target in range(first, self.total + 1, self.p):
            totals += 1
            previous = {0: self.base_lifts}
            for divisor, table, cut in self.groups:
                allowed = cut.heights(target)
                assert len(allowed) <= cut.width()
                peak = max(peak, len(allowed))
                current = {}
                for at in allowed:
                    lifts = ()
                    for q, right in table.items():
                        probes += 1
                        left = previous.get(at - divisor * q, ())
                        lifts = two(chain(lifts, (add(x, y) for x in left for y in right)))
                        if len(lifts) == 2:
                            break
                    if lifts:
                        current[at] = lifts
                previous = current
                if not previous:
                    break
            result = two(chain(result, previous.get(target, ())))
        assert all(dot(self.row, x) % self.p == residue % self.p for x in result)
        return result, (totals, peak, probes)


def compare(p, row, base, moves, scales):
    words = {base}
    for move in moves:
        words |= {add(word, move) for word in words}
    reference = {}
    for word in words:
        reference.setdefault(dot(row, word) % p, set()).add(word)
    for scale in scales:
        search = CarrySearch(p, row, scale, base, moves, 32, 1 + p * len(moves))
        for residue in range(p):
            got, _ = search.query(residue)
            true = reference.get(residue, set())
            assert set(got) <= true and len(got) == min(2, len(true))
            assert any(any(w) for w in got) == any(any(w) for w in true)
    return p * len(scales)


def unit(n, j):
    return tuple(int(i == j) for i in range(n))


def ladder(top):
    p = 2**127 - 1
    row = tuple(8**j for j in range(1, top + 1))
    moves = [unit(top, j) for j in range(top)
             for _ in range(16 if j == top - 1 else (2 if j % 2 == 0 else 9))]
    search = CarrySearch(p, row, 1, (0,) * top, moves, 16, 3)
    target = 1 if top == 41 else sum(row)
    hits, (totals, peak, probes) = search.query(target)
    assert hits and all(any(w) for w in hits)
    if top == 41:
        assert p < search.total < 2 * p and totals == 2
        assert all(dot(row, w) == p + 1 for w in hits)
    zero, _ = search.query(0)
    assert zero == ((0,) * top,)
    print(f"ladder {top}: 2^{len(moves)} subsets, {len(search.groups)} groups, "
          f"{totals} totals, peak frontier {peak}, {probes} probes")


if __name__ == "__main__":
    checks = compare(17, (1, 1), (0, 0), [(1, 0), (0, -1)], [1, 5])
    checks += compare(17, (1, 1), (0, 0), [(1, -1), (-2, 2)], [3])
    checks += compare(31, (1, 4, 8), (2, -1, 0),
                      [(1, 0, 0), (1, 0, 0), (0, -1, 0), (1, 0, 1), (-3, 1, -1)], [1, 3, 15])
    row = tuple(pow(8, i, 97) for i in range(8))
    checks += compare(97, row, (0,) * 8, [unit(8, i) for i in range(8)], [1, 3])
    try:
        CarrySearch(17, (1,), 1, (0,), [(1,), (1,), (1,)], 1, 1)
    except OverflowError:
        pass
    else:
        raise AssertionError("insufficient caps should be inconclusive")
    print(f"PASS {checks} exhaustive residue queries and one cap overflow")
    for degree in (8, 20, 41):
        ladder(degree)
