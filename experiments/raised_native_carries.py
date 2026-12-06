"""Compare changing two native coefficient lifts with explicitly grading their corrections.

Run with python-flint. Target calls use centered carry and energy bounds. Each
named score is checked on the actual four physical digits by a two-pair join.
Full eight-dimensional enumeration is used only for the final independent audit.
"""

from collections import defaultdict
from dataclasses import dataclass, field
from functools import cache
from itertools import product
from math import isqrt

from joint_raw_target import Features, brute_words
from joint_score_pencil import Summary, select


N, P, OMEGA, CAP = 8, 113, 35, 5
LARGE = 2**150
PERIODS = (7, 13)
CHECK = tuple((pow(OMEGA, j, P) + P // 2) % P - P // 2 for j in range(N))
CORRECTION = (0, 1, 1, 0, 0, 0, 0, 0)
RAISED = tuple(h + P * LARGE * t for h, t in zip(CHECK, CORRECTION))
ZERO = (0,) * N


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def integer_carries(lo, hi):
    return range(-((-lo) // P), hi // P + 1)


class Child:
    """Span representatives at (energy, optional physical correction grade)."""

    def __init__(self, row, tags):
        self.row = tuple(row)
        self.tags = tuple(tags)
        self.grades = self.compile_summaries()
        # This named-target oracle is specific to four physical coordinates.
        assert len(row) == 4
        self.first = self.pair_index(row[:2], tags[:2])
        self.last = self.pair_index(row[2:], tags[2:])

    def compile_summaries(self):
        feature = Features(1, PERIODS)
        layer = {(0, 0): Summary((0,), 0, 0)}
        for h, a in zip(self.row, self.tags):
            candidates = defaultdict(list)
            ranges = {}
            for (e, grade), summary in layer.items():
                b = isqrt(CAP - e)
                for digit in range(-b, b+1):
                    key = (e + digit*digit, grade + digit*a)
                    change = digit*h
                    candidates[key].extend(y + change for y in summary.points)
                    lo, hi = summary.low + change, summary.high + change
                    if key in ranges:
                        old_lo, old_hi = ranges[key]
                        lo, hi = min(old_lo, lo), max(old_hi, hi)
                    ranges[key] = (lo, hi)
            layer = {k: Summary(feature.representatives(ys), *ranges[k])
                     for k, ys in candidates.items()}
        by_energy = [dict() for _ in range(CAP+1)]
        for (e, t), summary in layer.items():
            by_energy[e][t] = summary
        return by_energy

    @staticmethod
    def pair_index(row, tags):
        index = defaultdict(list)
        b = isqrt(CAP)
        for pair in product(range(-b, b+1), repeat=2):
            e = dot(pair, pair)
            if e <= CAP:
                index[e, dot(row, pair), dot(tags, pair)].append(pair)
        return index

    @cache
    def lift(self, energy, score, grade):
        words = []
        for (e, a, t), heads in self.first.items():
            tails = self.last.get((energy-e, score-a, grade-t), ())
            words.extend(first + last for first in heads for last in tails)
        return tuple(words)


def children(row, tags):
    return Child(row[::2], tags[::2]), Child(row[1::2], tags[1::2])


@dataclass
class Result:
    calls: int = 0
    unknown: int = 0
    candidates: int = 0
    words: set = field(default_factory=set)
    balanced: list = field(default_factory=list)


def scan(shell, original, actual, mode):
    result = Result()
    left, right = actual
    for i in range(shell+1):
        j = shell-i
        for lt, ls in left.grades[i].items():
            for rt, rs in right.grades[j].items():
                if mode == "raised":
                    ls0, rs0 = original[0].grades[i][0], original[1].grades[j][0]
                    carry_range = integer_carries(ls0.low + rs0.low, ls0.high + rs0.high)
                    # One selected digit in each child, at grades i and j.
                    b = isqrt(i) + isqrt(j)
                    corrections = range(-b, b+1)
                else:
                    carry_range = integer_carries(ls.low + rs.low, ls.high + rs.high)
                    corrections = (lt+rt,)
                for c in carry_range:
                    for k in corrections:
                        target = P*c + (P*LARGE*k if mode == "raised" else 0)
                        keys, info = select(ls, rs, target, PERIODS, degree=1, free_cap=0,
                                            lift_cap=int(mode == "centered"))
                        result.calls += 1
                        if shell == 5 and i == 2 and c == -1:
                            result.balanced.append((lt, rt, k, keys, info))
                        if keys is None:
                            result.unknown += 1
                            continue
                        result.candidates += len(keys)
                        for y in keys:
                            for x, z in product(left.lift(i, y, lt), right.lift(j, target-y, rt)):
                                word = tuple(v for pair in zip(x, z) for v in pair)
                                assert dot(word, word) == shell and dot(CHECK, word) == P*c
                                if mode in ("raised", "sliced"):
                                    assert dot(CORRECTION, word) == k
                                assert word not in result.words
                                result.words.add(word)
    return result


def main():
    original = children(CHECK, ZERO)
    menus = {"centered": original, "raised": children(RAISED, ZERO),
             "sliced": children(CHECK, CORRECTION)}
    records = {}
    for mode, actual in menus.items():
        results = [scan(e, original, actual, mode) for e in range(1, CAP+1)]
        records[mode] = results
        print(mode, "(queries, unresolved, named keys, verified words)")
        print([(r.calls, r.unknown, r.candidates, len(r.words)) for r in results])

    assert [len(records[m][-1].words) for m in menus] == [16, 24, 32]
    assert [r.calls for r in records["raised"]] == [6, 11, 32, 65, 92]
    assert all(r.unknown == 0 for r in records["sliced"])
    assert [r.candidates for r in records["sliced"]] == [0, 0, 0, 0, 32]

    baseline = records["centered"][-1].balanced
    assert len(baseline) == 1 and baseline[0][3] is None
    assert baseline[0][4]["free_read"] == 5
    changed = records["raised"][-1].balanced
    assert len(changed) == 5
    for _, _, k, keys, info in changed:
        assert keys == ({17-P*LARGE} if k == -1 else set())
        assert info["branch"] == "rational" and info["free_read"] == 0
    sliced = records["sliced"][-1].balanced
    assert len(sliced) == 8 and all(keys is not None for _, _, _, keys, _ in sliced)
    assert {y for _, _, _, keys, _ in sliced for y in keys} == {17}
    print("balanced branch: centered", baseline[0][4], "raised",
          [(k, len(keys), info["free_read"]) for _, _, k, keys, info in changed])
    print("balanced separate correction grades: queries", len(sliced),
          "unresolved", sum(keys is None for _, _, _, keys, _ in sliced),
          "named keys", sum(len(keys or ()) for _, _, _, keys, _ in sliced))
    word = (-1, 0, -1, -1, 0, -1, 0, 1)
    print("balanced winner recovered", {m: word in r[-1].words for m, r in records.items()})
    assert word not in records["centered"][-1].words and word in records["raised"][-1].words
    attained = defaultdict(set)
    for word in brute_words(N, CAP):
        energy = dot(word, word)
        if energy and dot(word, CHECK) % P == 0:
            attained[energy].add(word)
    assert [len(attained[e]) for e in range(1, CAP+1)] == [0, 0, 0, 0, 32]
    for results in records.values():
        for e, r in enumerate(results, 1):
            assert r.words <= attained[e]
            assert r.unknown or r.words == attained[e]
    print("independent native count", [len(attained[e]) for e in range(1, CAP+1)])


if __name__ == "__main__":
    main()
