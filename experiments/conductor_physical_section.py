"""Project two integral score modules onto physical coefficients and price short words.

The DP carries coefficient rows together with the score features. Its joint HNF
never enumerates a shared score. A branch exceeding the physical-rank budget is
unresolved. The exhaustive physical search at the end is an independent audit.
"""

from collections import Counter
from dataclasses import dataclass
from itertools import product
from math import isqrt

from flint import fmpz_mat

from integral_score_join import Features, hnf


@dataclass(frozen=True)
class Cell:
    rows: tuple
    low: int
    high: int


def physical_cells(weights, sites, cap, features):
    """Return exact augmented row modules by energy and raw-score parity."""
    n = len(weights)
    width = features.size
    if len(sites) == 1:
        site = sites[0]
        parts = {}
        for digit in range(-isqrt(cap), isqrt(cap) + 1):
            score = weights[site] * digit
            payload = tuple(digit if i == site else 0 for i in range(n))
            parts.setdefault((digit * digit, score % 2), []).append(
                (score, features.row(score) + payload)
            )
        return {
            key: Cell(hnf([row for _, row in entries]),
                      min(s for s, _ in entries), max(s for s, _ in entries))
            for key, entries in parts.items()
        }

    left = physical_cells(weights, sites[::2], cap, features)
    right = physical_cells(weights, sites[1::2], cap, features)
    rows = {}
    bounds = {}
    for (a, p), u in left.items():
        for (b, q), v in right.items():
            if a + b > cap:
                continue
            key = (a + b, (p + q) % 2)
            candidates = rows.setdefault(key, [])
            low, high = u.low + v.low, u.high + v.high
            if key in bounds:
                low = min(low, bounds[key][0])
                high = max(high, bounds[key][1])
            bounds[key] = (low, high)
            for x, y in product(u.rows, v.rows):
                # Homogenize the physical sum by the opposite constant.
                payload = tuple(y[0] * xi + x[0] * yi
                                for xi, yi in zip(x[width:], y[width:]))
                candidates.append(features.plus(x[:width], y[:width]) + payload)
    return {key: Cell(hnf(group), *bounds[key]) for key, group in rows.items()}


def physical_section(left, right, target, features):
    """Return HNF rows (common constant, physical word) over the integers."""
    width = features.size
    difference = [row[:width] for row in left.rows]
    difference += [tuple(-z for z in features.reflect(row[:width], target))
                   for row in right.rows]
    outputs = [(row[0],) + row[width:] for row in left.rows]
    outputs += [(0,) + row[width:] for row in right.rows]
    echelon, transform = fmpz_mat(difference).hnf(transform=True)
    kernel = [row for row, image in zip(transform.tolist(), echelon.tolist())
              if not any(image)]
    if not kernel:
        return ()
    return hnf((fmpz_mat(kernel) * fmpz_mat(outputs)).tolist())


def priced_words(section, bound, rank_cap):
    """Enumerate bounded physical vectors; None means the declared rank cap failed."""
    if not section or section[0][0] != 1:
        return ()
    rank = len(section) - 1
    if rank > rank_cap:
        return None
    origin = section[0][1:]
    radius = isqrt(bound)
    directions = [row[1:] for row in section[1:]]
    options = [origin]
    for direction in directions:
        pivot = next(i for i, x in enumerate(direction) if x)
        step = direction[pivot]
        assert step > 0
        next_options = []
        for x in options:
            # All later directions vanish at and to the left of this pivot.
            lo = -((x[pivot] + radius) // step)
            hi = (radius - x[pivot]) // step
            for c in range(lo, hi + 1):
                y = tuple(xj + c * dj for xj, dj in zip(x, direction))
                if sum(z * z for z in y[:pivot + 1]) <= bound:
                    next_options.append(y)
        options = next_options
    return tuple(x for x in options if sum(z * z for z in x) <= bound)


def source_tables(n, p, omega, cap, periods):
    if n < 2 or n & (n - 1) or pow(omega, n, p) != p - 1:
        raise ValueError("a native dyadic degree and root of order 2n are required")
    weights = tuple((pow(omega, j, p) + p // 2) % p - p // 2 for j in range(n))
    features = Features(1, periods)
    left = physical_cells(weights, tuple(range(0, n, 2)), cap, features)
    right = physical_cells(weights, tuple(range(1, n, 2)), cap, features)
    return weights, features, left, right


def full_search(n, p, omega, cap, periods, rank_cap):
    weights, features, left, right = source_tables(n, p, omega, cap, periods)
    hits = [set() for _ in range(cap + 1)]
    unresolved = [0] * (cap + 1)
    histogram = Counter()
    for (a, u), lcell in left.items():
        for (b, v), rcell in right.items():
            grade = a + b
            if not 1 <= grade <= cap:
                continue
            low, high = lcell.low + rcell.low, lcell.high + rcell.high
            for target in range(low + (-low) % p, high + 1, p):
                if (u + v) % 2 != target % 2:
                    continue
                section = physical_section(lcell, rcell, target, features)
                rank = len(section) - 1 if section and section[0][0] == 1 else -1
                histogram[grade, rank] += 1
                words = priced_words(section, grade, rank_cap)
                if words is None:
                    unresolved[grade] += 1
                    continue
                for x in words:
                    if sum(z * z for z in x[::2]) != a or sum(z * z for z in x[1::2]) != b:
                        continue
                    y = sum(w * z for w, z in zip(weights[::2], x[::2]))
                    total = sum(w * z for w, z in zip(weights, x))
                    if y % 2 == u and total == target:
                        hits[grade].add(x)
    return hits, unresolved, histogram


def audit():
    from native_coarse_interval import brute_words

    cases = [(8, 241, 111, 5, (5, 7, 11)), (8, 113, 35, 5, (5, 7))]
    for n, p, omega, cap, periods in cases:
        weights, features, left, right = source_tables(n, p, omega, cap, periods)
        # Independent small-cell audit. The selector above only uses HNF transfer.
        for offset, tables in ((0, left), (1, right)):
            sites = tuple(range(offset, n, 2))
            direct = {}
            for grade in range(cap + 1):
                for block in brute_words(len(sites), grade, True):
                    x = [0] * n
                    x[offset::2] = block
                    y = sum(w * z for w, z in zip(weights, x))
                    direct.setdefault((grade, y % 2), []).append(features.row(y) + tuple(x))
            assert tables.keys() == direct.keys()
            assert all(tables[key].rows == hnf(rows) for key, rows in direct.items())
        parity, target = (0, -241) if p == 241 else (1, -113)
        key = (2, parity)
        other = (3, (target - parity) % 2)
        section = physical_section(left[key], right[other], target, features)
        _, plain, plain_left, plain_right = source_tables(n, p, omega, cap, ())
        base = physical_section(plain_left[key], plain_right[other], target, plain)
        print("p", p, "branch", (2, 3, target, parity), "raw/full ranks",
              len(base) - 1, len(section) - 1, "physical candidates",
              priced_words(section, 5, 1))

        # Build direct audit data independently of all feature computations.
        expected = [set() for _ in range(cap + 1)]
        for grade in range(1, cap + 1):
            for x in brute_words(n, grade, True):
                if not sum(w * z for w, z in zip(weights, x)) % p:
                    expected[grade].add(tuple(x))
        hits, unresolved, hist = full_search(n, p, omega, cap, periods, n)
        assert hits == expected and not any(unresolved)
        for r in (0, 1, 2, 3, n):
            unknown = [sum(num for (g, rank), num in hist.items()
                           if g == grade and rank > r) for grade in range(1, cap + 1)]
            print("p", p, "rank budget", r, "unresolved by positive grade", unknown)
        print("p", p, "all grades", [len(g) for g in hits[1:]],
              "branch ranks", sorted(hist.items()))

    # No minimum, grade split, combined score or raw-score parity is supplied.
    # Double the cap until a returned word has no unresolved lower-grade branch.
    for budget in (1, 2, 4, 8):
        hits, unresolved, _ = full_search(8, 241, 111, budget, (5, 7, 11), 0)
        first = next((e for e in range(1, budget + 1) if hits[e]), None)
        if first is not None and not any(unresolved[1:first]):
            assert first == 5 and len(hits[first]) == 6 and unresolved[first] == 3
            print("p 241 blind rank-zero doubling certified grade", first,
                  "at cap", budget, "witnesses", len(hits[first]),
                  "unresolved at that grade", unresolved[first])
            break
    else:
        raise AssertionError("the increasing-cap replay did not certify a minimum")
    # Check that a rank cap produces an explicit unresolved result.
    assert priced_words(((1, 0, 0), (0, 1, 0)), 1, 0) is None
    assert priced_words(((2, 1, 0),), 1, 0) == ()


if __name__ == "__main__":
    audit()
