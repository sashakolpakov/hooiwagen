"""Count and unrank binary physical words with local affine exceptions.

Each Boolean factor has a truth table on linear readings. Its positive and
negative exceptional entries are affine flats in physical coordinates. Entries
of one sign in one factor are disjoint; a positive entry must lie over a false
background key, and a negative entry over a true key. The example checks these
conditions. Flats belonging to different factors may overlap.

Each word has one choice of positive entries and one tuple of remaining true
background keys. Within that route, signed inclusion-exclusion counts words
avoiding all negative entries. This replay enumerates the local key tuples and
charges them. Every consistent subset one past either overlap cap causes an
explicit cap failure. All arithmetic uses exact binary linear equations.
"""

from collections import Counter
from dataclasses import dataclass
from itertools import combinations
from random import Random


def restrict(space, equations):
    rows = space.copy()
    for row, value in equations:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in rows:
                rows[pivot] = row, value
                break
            known, rhs = rows[pivot]
            row ^= known
            value ^= rhs
        if not row and value:
            return None
    return rows


def satisfies(word, equations):
    return all((word & row).bit_count() % 2 == rhs for row, rhs in equations)


@dataclass
class Factor:
    readings: tuple
    truth: tuple
    positive: tuple = ()
    negative: tuple = ()

    def pins(self, key):
        return tuple((row, key >> j & 1) for j, row in enumerate(self.readings))

    def accepts(self, word):
        key = sum(((word & row).bit_count() % 2) << j for j, row in enumerate(self.readings))
        family = self.negative if self.truth[key] else self.positive
        return bool(self.truth[key]) != any(satisfies(word, flat) for flat in family)


class OverlapCap(Exception):
    pass


class Join:
    def __init__(self, dimension, factors, floor, positive_cap, negative_cap):
        self.dimension = dimension
        self.work = Counter()
        self.routes = []
        if min(dimension, positive_cap, negative_cap) < 0:
            raise ValueError("negative dimension or overlap cap")

        def cut(space, flat, kind):
            self.work[kind] += 1
            return restrict(space, flat)

        base = cut({}, floor, "base tests")
        if base is None:
            return
        for f in factors:
            if len(f.truth) != 1 << len(f.readings):
                raise ValueError("truth table has the wrong size")
            for sign, flats in ((True, f.positive), (False, f.negative)):
                entries = []
                for flat in flats:
                    cell = cut(base, flat, "entry checks")
                    if cell is None:
                        continue
                    for key, background in enumerate(f.truth):
                        if (
                            bool(background) == sign
                            and cut(cell, f.pins(key), "entry checks") is not None
                        ):
                            raise ValueError("exception has the wrong sign")
                    entries.append((cell, flat))
                for (cell, _), (_, flat) in combinations(entries, 2):
                    if cut(cell, flat, "entry checks") is not None:
                        raise ValueError("overlapping exception entries in one factor")

        def signed_terms(space, flats, start, depth, result):
            result.append(((-1) ** depth, space))
            self.work["signed terms"] += 1
            for i in range(start, len(flats)):
                hit = cut(space, flats[i], "negative tests")
                if hit is not None:
                    if depth == negative_cap:
                        raise OverlapCap("negative overlap cap")
                    signed_terms(hit, flats, i + 1, depth + 1, result)

        def keys(space, remaining, index):
            if index == len(remaining):
                negatives = [flat for f in remaining for flat in f.negative]
                terms = []
                signed_terms(space, negatives, 0, 0, terms)
                mass = sum(sign << (dimension - len(cell)) for sign, cell in terms)
                assert mass >= 0
                self.work["key tuples"] += 1
                if mass:
                    self.routes.append((mass, terms))
                return
            f = remaining[index]
            for key, accepted in enumerate(f.truth):
                if accepted:
                    hit = cut(space, f.pins(key), "key tests")
                    if hit is not None:
                        keys(hit, remaining, index + 1)

        def positives(space, chosen, start):
            self.work["positive guesses"] += 1
            keys(space, [f for i, f in enumerate(factors) if i not in chosen], 0)
            for i in range(start, len(factors)):
                for flat in factors[i].positive:
                    hit = cut(space, flat, "positive tests")
                    if hit is not None:
                        if len(chosen) == positive_cap:
                            raise OverlapCap("positive overlap cap")
                        positives(hit, chosen | {i}, i + 1)

        positives(base, set(), 0)

    @property
    def total(self):
        return sum(mass for mass, _ in self.routes)

    def unrank(self, index):
        if not 0 <= index < self.total:
            raise IndexError("word index out of range")
        for mass, terms in self.routes:
            if index < mass:
                break
            index -= mass
        # The positive entries and background keys are fixed at this point.
        word = 0
        for i in range(self.dimension):
            zero_terms = []
            zero = 0
            for sign, cell in terms:
                self.work["prefix tests"] += 1
                hit = restrict(cell, ((1 << i, 0),))
                if hit is not None:
                    zero_terms.append((sign, hit))
                    zero += sign << (self.dimension - len(hit))
            assert 0 <= zero <= mass
            if index < zero:
                mass, terms = zero, zero_terms
            else:
                index -= zero
                mass -= zero
                word |= 1 << i
                next_terms = []
                for sign, cell in terms:
                    self.work["prefix tests"] += 1
                    hit = restrict(cell, ((1 << i, 1),))
                    if hit is not None:
                        next_terms.append((sign, hit))
                terms = next_terms
        assert mass == 1 and index == 0
        return word


def mixed():
    a = Factor(
        (1, 2),
        (0, 0, 0, 1),
        positive=(((1, 0), (2, 1), (16, 1)), ((1, 1), (2, 0), (16, 0))),
        negative=(((1, 1), (2, 1), (32, 1)),),
    )
    b = Factor(
        (4, 8),
        (0, 1, 1, 1),
        positive=(((4, 0), (8, 0), (16, 1)),),
        negative=(((4, 1), (8, 1), (32, 1)),),
    )
    factors = (a, b)
    for floor in ((), ((8 | 32, 0),), ((1, 0), (1, 1))):
        join = Join(6, factors, floor, 2, 2)
        actual = {
            x for x in range(64) if satisfies(x, floor) and all(f.accepts(x) for f in factors)
        }
        assert {join.unrank(i) for i in range(join.total)} == actual
        assert join.total == len(actual)
        print("mixed", floor, "count", join.total, "work", dict(join.work))
    for caps in ((1, 2), (2, 1)):
        try:
            Join(6, factors, (), *caps)
        except OverlapCap:
            pass
        else:
            raise AssertionError("unreported overlap")


def dense_holes():
    rng = Random(1729)
    n, anchors = 96, 24
    rows = [1 << i for i in range(n)]
    for _ in range(12 * n * n):
        i, j = rng.sample(range(n), 2)
        rows[i] ^= rows[j]
    assert len(restrict({}, [(row, 0) for row in rows])) == n
    expected = rng.getrandbits(n)
    target = [(row, (row & expected).bit_count() % 2) for row in rows]
    floor = tuple(target[:anchors])
    holes = tuple(tuple(target[:j] + [(rows[j], 1 - target[j][1])]) for j in range(anchors, n))
    # Separate Boolean factors ensure the negative overlap check is actually
    # performed. Their first-deviation flats are pairwise disjoint.
    factors = [Factor((), (1,), negative=(hole,)) for hole in holes]
    join = Join(n, factors, floor, 0, 1)
    assert join.total == 1 and join.unrank(0) == expected
    assert join.work["signed terms"] == 1 + len(holes)
    print(
        "dense",
        n,
        "base size",
        1 << (n - anchors),
        "hole codimensions",
        (anchors + 1, n),
        "row weights",
        (min(row.bit_count() for row in rows), max(row.bit_count() for row in rows)),
        "count",
        join.total,
        "work",
        dict(join.work),
    )


if __name__ == "__main__":
    mixed()
    dense_holes()
