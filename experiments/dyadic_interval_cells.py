"""Partition a wide integer or cyclic interval into short two-score tests.

For signed integer digits with sum |x_i| <= B, use the adjacent linear scores
a=y_k and b=y_(k+1), where y_k has coefficient floor(h_i/2^k+1/2). Test the
largest safe scale. Each ordinary interval and scale uses O((B+1)^2) pairs.
The cell builder never scans the interval or the native prime. The replay
separately enumerates small physical balls to verify the exact predicates.
"""

from math import isqrt
from random import Random


def ceildiv(a, b):
    return -((-a) // b)


def rounded(h, k):
    return h if k == 0 else (h + (1 << (k - 1))) >> k


def safe_bounds(lower, upper, budget, k):
    # At scale zero y_0 equals the original score exactly.
    margin = budget if k else 0
    return ceildiv(lower, 1 << k) + margin, (upper >> k) - margin


def adjacent_pairs(lower, upper, budget, k):
    lo, hi = safe_bounds(lower, upper, budget, k)
    coarse_lo, coarse_hi = safe_bounds(lower, upper, budget, k + 1)
    if lo > hi:
        return set()
    # Stronger bounds than the full range of b come from failure of one of
    # the two coarse inequalities. The two ranges can overlap for a short arc.
    b_min = ceildiv(lo - budget, 2)
    b_max = (hi + budget) // 2
    small = range(b_min, min(b_max, coarse_lo - 1) + 1)
    large = range(max(b_min, coarse_hi + 1), b_max + 1)
    pairs = set()
    for b in (*small, *large):
        for a in range(max(lo, 2 * b - budget), min(hi, 2 * b + budget) + 1):
            pairs.add((a, b))
    return pairs


class Cells:
    def __init__(self, coefficients, budget, raw_intervals):
        if budget < 0 or not coefficients:
            raise ValueError("supply nonempty coefficients and a nonnegative budget")
        self.budget = budget
        self.intervals = sorted(raw_intervals)
        if any(a > b for a, b in self.intervals) or any(
            left[1] >= right[0] for left, right in zip(self.intervals, self.intervals[1:])
        ):
            raise ValueError("raw intervals must be disjoint and nonempty")
        # 2^top exceeds all endpoint magnitudes. If B>0 the coarsest safe
        # interval is empty. With B=0 only the zero physical word can occur.
        height = max(
            [2 * max(map(abs, coefficients)), 1]
            + [abs(endpoint) for arc in self.intervals for endpoint in arc]
        )
        self.top = height.bit_length() + 1
        self.rows = [tuple(rounded(h, k) for h in coefficients) for k in range(self.top + 1)]
        self.pairs = {}
        for idx, (a, b) in enumerate(self.intervals):
            if budget == 0:
                if a <= 0 <= b:
                    self.pairs[idx, 0] = {(0, 0)}
                continue
            for k in range(self.top):
                options = adjacent_pairs(a, b, budget, k)
                if options:
                    self.pairs[idx, k] = options
                assert len(options) <= (4 * budget + 4) * (2 * budget + 1)

    def readings(self, word):
        if sum(map(abs, word)) > self.budget:
            raise ValueError("word exceeds the certified one-norm")
        return [sum(x * h for x, h in zip(word, row)) for row in self.rows]

    def matches(self, scores):
        return [
            (i, k)
            for (i, k), options in self.pairs.items()
            if (scores[k], scores[k + 1]) in options
        ]


def raw_lifts(p, start, stop, height):
    """Inclusive cyclic arc [start,stop], lifted and clipped to [-height,height]."""
    if not 0 <= start < p or not 0 <= stop < p:
        raise ValueError("noncanonical interval endpoint")
    end = stop if stop >= start else stop + p
    return [
        (max(-height, start + j * p), min(height, end + j * p))
        for j in range(ceildiv(-height - end, p), (height - start) // p + 1)
    ]


def ball(n, budget):
    def visit(prefix, remaining):
        if len(prefix) == n:
            yield prefix
            return
        size = isqrt(remaining)
        for x in range(-size, size + 1):
            yield from visit(prefix + (x,), remaining - x * x)

    yield from visit((), budget)


def small():
    rng = Random(719)
    checks = 0
    for _ in range(60):
        n = rng.randrange(1, 5)
        budget = rng.randrange(6)
        row = [rng.randrange(-128, 129) for _ in range(n)]
        a, b = sorted((rng.randrange(-160, 161), rng.randrange(-160, 161)))
        cells = Cells(row, budget, [(a, b)])
        for word in ball(n, budget):
            scores = cells.readings(word)
            hits = cells.matches(scores)
            assert len(hits) == int(a <= scores[0] <= b)
            if budget:
                flags = [
                    lo <= scores[k] <= hi
                    for k, (lo, hi) in enumerate(
                        safe_bounds(a, b, budget, j) for j in range(cells.top + 1)
                    )
                ]
                assert flags == sorted(flags, reverse=True) and not flags[-1]
                if hits:
                    assert hits[0][1] == sum(flags) - 1
            checks += 1
    print("small independent signed-word checks", checks)


def wide():
    n, budget = 8, 5
    p = 2**64 - 2**32 + 1
    divisors = (2, 3, 5, 17, 257, 65537)
    assert p - 1 == 2**32 * 3 * 5 * 17 * 257 * 65537
    assert pow(7, p - 1, p) == 1 and all(pow(7, (p - 1) // d, p) != 1 for d in divisors)
    omega = pow(7, (p - 1) // (2 * n), p)
    assert pow(omega, n, p) == p - 1
    multiplier = p // 7 + 17
    row = [(multiplier * pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
    start, stop = p - p // 6, p // 10
    height = budget * max(map(abs, row))
    cells = Cells(row, budget, raw_lifts(p, start, stop, height))
    hits = words = 0
    used = set()
    for word in ball(n, budget):
        scores = cells.readings(word)
        keys = cells.matches(scores)
        # Independent original evaluation by Horner, including negative digits.
        t = 0
        for x in reversed(word):
            t = (t * omega + x) % p
        t = t * multiplier % p
        expected = t >= start or t <= stop
        assert len(keys) == int(expected)
        used.update(keys)
        words += 1
        hits += expected
    assert len({i for i, _ in used}) > 1
    print(
        "native prime",
        p,
        "root",
        omega,
        "multiplier",
        multiplier,
        "arc length",
        p - start + stop + 1,
        "raw arcs",
        len(cells.intervals),
        "scale comparisons",
        cells.top,
    )
    print(
        "nonempty arc/scale tables",
        len(cells.pairs),
        "written score pairs",
        sum(map(len, cells.pairs.values())),
        "max table",
        max(map(len, cells.pairs.values())),
        "occupied arc/scales",
        len(used),
        "independent signed ball",
        words,
        "matches",
        hits,
    )


if __name__ == "__main__":
    small()
    wide()
