"""Find a wide-carry chain using exact aggregate donor deficits."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from copy import copy
from itertools import product
from math import prod
from random import Random

from packed_replica_donors import physical_halves, reverse_chain
from replica_range_sampler import TileSampler, guards
from scalar_replica_windows import (
    Replica,
    ScoreCell,
    assemble,
    check,
    q,
    ternary_halves,
)


def distinct_tiles(replica, work):
    """One named physical representative per actual right scalar in each tile."""
    result = defaultdict(lambda: ([], []))
    for label, group in replica.left.items():
        result[label // replica.width][0].extend((label, u) for u in group)
        work["left half placements"] += len(group)
    for label, group in replica.right.items():
        result[label // replica.width][1].append((label, group[0]))
        work["right half labels indexed"] += 1
        work["right physical records read"] += len(group)
    return {
        tile: (left, sorted(right, key=lambda x: x[0]))
        for tile, (left, right) in result.items()
        if left and right
    }


class DonorView:
    def __init__(self, left_score, left_word, right, labels):
        self.score, self.left, self.right = left_score, left_word, right
        self.labels = labels

    def count(self, lo, hi, work):
        work["middle aggregate interval counts"] += 1
        return bisect_right(self.labels, self.score - lo) - bisect_left(
            self.labels, self.score - hi
        )

    def read(self, value, work):
        work["named middle physical reads"] += 1
        key = self.score - value
        i = bisect_left(self.labels, key)
        if i == len(self.labels) or self.labels[i] != key:
            return None
        return self.left, self.right[i][1]


def pick_middle(tiles, error, absence, work):
    for tile in sorted(tiles):
        left, right = tiles[tile]
        labels = [t for t, _ in right]
        work["middle interval index entries"] += len(labels)
        for score, word in left:
            view = DonorView(score, word, right, labels)
            work["middle candidate views"] += 1
            if view.count(-error, error, work) == 2 * error + 1 - absence:
                return view
    return None


def terminal_guard(cell, ratio, error, cap):
    d1, e1 = cell
    lower_upper, mods = guards(
        ratio, error, cap, 3, (ScoreCell(0, 0, 0, 0), ScoreCell(*d1))
    )
    lo = max(lower_upper[0], ratio * d1[0] + e1[0])
    hi = min(lower_upper[1], ratio * d1[1] + e1[1])
    assert mods[0][0] == ratio
    return (lo, hi), ((ratio, *e1), *mods[1:])


def pick_terminal(tiles, guard, charge, work):
    for tile in sorted(tiles):
        left, right = tiles[tile]
        work["terminal tiles indexed"] += 1
        pool = TileSampler(left, right, guard, work)
        for score, word, query, count in pool.choices:
            work["terminal positive-row tests"] += 1
            if count > charge:
                out = copy(pool)
                out.left = [(score, word)]
                out.choices = [(score, word, query, count)]
                out.population = count
                return out
    return None


def descent(view, pool, ratio, error, cap, work):
    chamber = ((-error, error), (-error, error))
    per_missing = 2 * error + 1
    log = []
    memo = {}

    def price(box):
        j = box[0]
        if j not in memo:
            memo[j] = view.count(*j, work)
        missing = j[1] - j[0] + 1 - memo[j]
        current = pool.retarget(terminal_guard(box, ratio, error, cap), work)
        lower = current.population - per_missing * missing
        work["priced prefix cells"] += 1
        return lower, missing, current

    lower, missing, active = price(chamber)
    if lower <= 0:
        return None
    log.append((chamber, active.population, missing, lower))
    while any(a != b for a, b in chamber):
        j = next(i for i, (a, b) in enumerate(chamber) if a != b)
        a, b = chamber[j]
        mid = (a + b) // 2
        for child in ((a, mid), (mid + 1, b)):
            refined = chamber[:j] + (child,) + chamber[j + 1 :]
            lower, missing, active = price(refined)
            if lower > 0:
                chamber = refined
                break
            work["failed lower-mass children"] += 1
        else:
            raise AssertionError("positive lower mass must descend")
        log.append((chamber, active.population, missing, lower))
    assert (
        missing == 0 and active.population == 1
    )  # Fixed left and a singleton right label.
    work["final terminal rank draws"] += 1
    d, u, v = active.unrank(Random(377).randrange(active.population))
    return d, (u, v), log


def run():
    n, prime, omega = 16, 1153, 194
    ratio, error, cap = 9, 2, 50
    weights = [pow(omega, i, prime) for i in range(n)]
    prep = Counter()
    root = Replica(
        ternary_halves(weights, 2, prime, 1, prep),
        ternary_halves(weights, 2, prime, 0, prep),
        prime,
        1,
        cap + 1,
        prep,
    )
    right = physical_halves(weights, range(8, 16), 4, prime, 0, prep)
    middle = Replica(
        physical_halves(weights, range(1, 8), 4, prime, -1, prep),
        right,
        prime,
        ratio,
        cap + 1,
        prep,
    )
    terminal = Replica(
        physical_halves(weights, range(1, 8), 4, prime, 1, prep),
        right,
        prime,
        ratio**2,
        cap + 1,
        prep,
    )
    work = Counter()
    first = next(root.named(0, work))
    missing = 1
    donor = pick_middle(distinct_tiles(middle, work), error, missing, work)
    assert donor is not None
    initial = terminal_guard(((-error, error), (-error, error)), ratio, error, cap)
    pool = pick_terminal(
        distinct_tiles(terminal, work), initial, (2 * error + 1) * missing, work
    )
    assert pool is not None
    out = descent(donor, pool, ratio, error, cap, work)
    assert out is not None
    value, record, steps = out
    trajectory = reverse_chain(value, ratio, 3, error, cap)
    assert trajectory is not None and trajectory[0] == 0
    middle_record = donor.read(trajectory[1], work)
    assert middle_record is not None
    words = [assemble(w, n) for w in (first, middle_record, record)]
    assert [q(w) for w in words] == [4, 8, 8]
    assert all(
        (ratio**j * check(w, weights, prime) - d) % prime == 0
        for j, (d, w) in enumerate(zip(trajectory, words))
    )
    # The audit is separate. It never chooses the donor or the terminal view.
    actual_donor_keys = [
        d for d in range(-error, error + 1) if donor.read(d, Counter()) is not None
    ]
    assert len(actual_donor_keys) == 2 * error
    print(
        "No supplied donor cover",
        "hidden occupied middle keys",
        actual_donor_keys,
        "terminal root mass",
        steps[0][1],
        "root lower mass",
        steps[0][-1],
    )
    print("Lower-count descent", steps, "one trajectory", trajectory)
    print("Actual native root", words[0], "charged", dict(prep), dict(work))


def capacity_controls():
    rng = Random(1907)
    outcomes = Counter()

    def hull(box, ratios):
        ends = [(0, 0)]
        for (a, b), k in zip(box, ratios):
            lo, hi = ends[-1]
            ends.append((k * lo + a, k * hi + b))
        return ends[1:]

    for _ in range(180):
        depth = rng.randrange(2, 5)
        ratios = [rng.randrange(5, 11) for _ in range(depth)]
        sizes = [rng.randrange(1, (k - 1) // 4 + 1) for k in ratios]
        cap = [rng.randrange(1, 5) for _ in range(depth)]
        root = tuple((-e, e) for e in sizes)

        spans = hull(root, ratios)
        donor = []
        for (a, b), bound in zip(spans[:-1], cap[:-1]):
            hist = {x: bound for x in range(a, b + 1)}
            for _ in range(rng.randrange(3)):
                hist[rng.randrange(a, b + 1)] = 0
            donor.append(hist)
        terminal = {
            e: rng.randrange(cap[-1] + 1)
            for e in product(*(range(a, b + 1) for a, b in root))
        }
        exposure = [
            cap[-1] * prod(2 * e + 1 for e in sizes[j + 1 :]) for j in range(depth - 1)
        ]

        def lower(box, plan=(ratios, donor, cap, terminal, exposure)):
            ratios, donor, cap, terminal, exposure = plan
            count = sum(
                c
                for e, c in terminal.items()
                if all(a <= x <= b for (a, b), x in zip(box, e))
            )
            for (a, b), hist, bound, w in zip(hull(box, ratios), donor, cap, exposure):
                mass = sum(hist[x] for x in range(a, b + 1))
                count -= w * ((bound * (b - a + 1) - mass) // bound)
            return count

        box = root
        if lower(box) <= 0:
            outcomes["uncertified source"] += 1
            continue
        outcomes["positive source"] += 1
        while any(a < b for a, b in box):
            j = next(i for i, (a, b) in enumerate(box) if a < b)
            a, b = box[j]
            mid = (a + b) // 2
            first = box[:j] + ((a, mid),) + box[j + 1 :]
            second = box[:j] + ((mid + 1, b),) + box[j + 1 :]
            x, y = lower(first), lower(second)
            assert x + y >= lower(box)
            box = first if x > 0 else second
            assert lower(box) > 0
            outcomes["paid positive-depth splits"] += 1
        assert terminal[tuple(a for a, _ in box)] > 0
        assert all(hist[a] for (a, _), hist in zip(hull(box, ratios), donor))
    print("Variable-radix capacity controls", dict(outcomes))


if __name__ == "__main__":
    run()
    capacity_controls()
