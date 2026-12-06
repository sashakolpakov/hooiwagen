"""Complete a fixed native pivot with quarter tapes and exact target bins."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import combinations, pairwise
from math import gcd, isqrt

from congruence_dither_anchors import dot, energy, native_rows
from raw_deficit_escape import intersection


class Budget(Exception):
    pass


class Tape:
    def __init__(self, records):
        self.records = records
        self.keys = sorted(records)
        self.index = {k: i for i, k in enumerate(self.keys)}
        if len(self.keys) < 2:
            self.gaps = []
            return
        gaps = [b - a for a, b in pairwise(self.keys)]
        self.gaps = [gaps]
        width = 1
        while width * 2 <= len(gaps):
            row = self.gaps[-1]
            self.gaps.append(
                [gcd(row[i], row[i + width]) for i in range(len(row) - width)]
            )
            width *= 2

    def hull(self, view):
        i, j = view
        left, right = self.keys[i], self.keys[j - 1]
        if j - i == 1:
            return left, right, 0
        width = (j - i - 1).bit_length() - 1
        row = self.gaps[width]
        step = gcd(row[i], row[j - 1 - (1 << width)])
        return left, right, step

    def clip(self, view, low, high):
        a = bisect_left(self.keys, low, *view)
        b = bisect_right(self.keys, high, a, view[1])
        return a, b

    def owns(self, x, view):
        k = self.index.get(x, -1)
        return view[0] <= k < view[1]


def quarter(indices, p, weights, grade, work):
    output = {}

    def visit(j, remaining, score, used):
        work["quarter prefix visits"] += 1
        if not remaining:
            work["quarter physical records"] += 1
            output.setdefault(score % p, used)
            return
        size = isqrt(remaining)
        for k in range(j, len(indices)):
            i = indices[k]
            for d in range(1, size + 1):
                for sign in (-1, 1):
                    digit = sign * d
                    visit(
                        k + 1,
                        remaining - d * d,
                        score + digit * weights[i],
                        used + ((i, digit),),
                    )

    visit(0, grade, 0, ())
    return Tape(output)


class QuarterBank:
    def __init__(self, n, p, powers, imag, work):
        self.m = n // 2
        mid = 1 + (self.m - 1) // 2
        self.indices = tuple(range(1, mid)), tuple(range(mid, self.m))
        self.p, self.powers, self.imag, self.work = p, powers, imag, work
        self.tapes = {}

    def get(self, side, chunk, grade):
        key = side, chunk, grade
        if key in self.tapes:
            return self.tapes[key]
        if not side:
            self.tapes[key] = quarter(
                self.indices[chunk], self.p, self.powers, grade, self.work
            )
            return self.tapes[key]
        source = self.get(0, chunk, grade)
        self.work["rotated quarter keys"] += len(source.keys)
        self.tapes[key] = Tape(
            {
                self.imag * r % self.p: tuple((j + self.m, a) for j, a in word)
                for r, word in source.records.items()
            }
        )
        return self.tapes[key]


def need(work, key, budget):
    work[key] += 1
    work["paid search work"] += 1
    if work["paid search work"] > budget:
        raise Budget


def targets(a, c, x, y, pivots, p, work, budget, window=None):
    """Make only the short-anchor requests that pass the two payload hulls."""
    full = 0, len(x.keys)
    hy = y.hull((0, len(y.keys)))
    views = {}
    for first in a.keys:
        if window is None:
            views[first] = (full,)
            continue
        lo, hi = ((edge - first) % p for edge in window)
        choices = ((lo, hi),) if lo <= hi else ((0, hi), (lo, p - 1))
        acquired = []
        for l, h in choices:
            need(work, "projected interval clips", budget)
            if count(view := x.clip(full, l, h)):
                acquired.append(view)
        views[first] = tuple(acquired)
    reports = defaultdict(dict)
    for phase, pivot in pivots:
        target = -phase % p
        for first in a.keys:
            # All payload sums are in [0,2p-2]; the short sum is there too.
            base = target - first
            for view in views[first]:
                hx = x.hull(view)
                low, high = hx[0] + hy[0], hx[1] + hy[1]
                step = gcd(hx[2], hy[2])
                for carry in range(4):
                    lifted = base + carry * p
                    left = bisect_left(c.keys, lifted - high)
                    right = bisect_right(c.keys, lifted - low, left)
                    need(work, "request interval tests", budget)
                    for k in range(left, right):
                        last = c.keys[k]
                        raw = lifted - last
                        need(work, "short pairs tested", budget)
                        if (step and (raw - low) % step) or (not step and raw != low):
                            continue
                        reports[view].setdefault(
                            raw, (a.records[first], c.records[last], pivot)
                        )
    work["distinct raw requests"] += sum(map(len, reports.values()))
    work["projection groups"] += len(reports)
    return [(view, Tape(records)) for view, records in reports.items()]


def count(where):
    return where[1] - where[0]


def pair_quote(triple):
    return min(count(a) * count(b) for a, b in combinations(triple, 2))


def narrow(tapes, views, work, budget):
    """Two simultaneous bidirectional shifts, then the exact AP necessity."""
    need(work, "bin pretests", budget)
    if any(not count(v) for v in views):
        return None
    x, y, z = tapes
    for _ in range(2):
        a, b, t = [tape.hull(view) for tape, view in zip(tapes, views)]
        new = (
            x.clip(views[0], t[0] - b[1], t[1] - b[0]),
            y.clip(views[1], t[0] - a[1], t[1] - a[0]),
            z.clip(views[2], a[0] + b[0], a[1] + b[1]),
        )
        if any(not count(v) for v in new):
            return None
        if new == views:
            break
        views = new
    a, b, t = [tape.hull(view) for tape, view in zip(tapes, views)]
    summed = a[0] + b[0], a[1] + b[1], gcd(a[2], b[2])
    return views if intersection(summed, t) else None


def three_way(tapes, budget, work, threshold, plain=False, view=None):
    if any(not row.keys for row in tapes):
        return None
    initial = tuple((0, len(row.keys)) for row in tapes)
    if view is not None:
        initial = (view, *initial[1:])
    coeff = (1, 1, -1)

    def check(views):
        i, j, k = min(
            ((0, 1, 2), (0, 2, 1), (1, 2, 0)),
            key=lambda ind: count(views[ind[0]]) * count(views[ind[1]]),
        )
        for a in range(*views[i]):
            u = tapes[i].keys[a]
            for b in range(*views[j]):
                v = tapes[j].keys[b]
                need(work, "terminal pair tests", budget)
                w = -(coeff[i] * u + coeff[j] * v) * coeff[k]
                if tapes[k].owns(w, views[k]):
                    output = [None, None, None]
                    output[i], output[j], output[k] = u, v, w
                    return output
        return None

    def visit(views):
        work["accepted score bins"] += 1
        if plain or pair_quote(views) <= threshold:
            return check(views)
        _, _, branches = min(split_offers(views), key=lambda row: row[:2])
        for child in sorted(branches, key=pair_quote):
            if answer := visit(child):
                return answer
        return None

    def split_offers(views):
        for j, (a, b) in enumerate(views):
            if b - a < 2:
                continue
            middle = (a + b) // 2
            chosen = []
            for idx in ((a, middle), (middle, b)):
                if child := narrow(
                    tapes, views[:j] + (idx,) + views[j + 1 :], work, budget
                ):
                    chosen.append(child)
            yield sum(map(pair_quote, chosen)), j, chosen

    root = narrow(tapes, initial, work, budget)
    return None if root is None else visit(root)


def physical(n, *records):
    word = [0] * n
    for row in records:
        for i, value in row:
            assert not word[i]
            word[i] = value
    return tuple(word)


def solve_grade(bank, p, n, imag, grade, budget, work, threshold, plain, window=None):
    cap_left, cap_right = (grade - 1) // 2, grade // 2
    bound = isqrt(grade)
    modes = defaultdict(list)
    low = -bound if window else 0
    for a in range(low, bound + 1):
        for b in range(-bound, bound + 1):
            if (not a and not b) or (window is None and not a and b < 0):
                continue
            end = a * a + b * b
            for e in range(cap_left + 1):
                f = grade - end - e
                if 0 <= f <= cap_right:
                    phase = (a + imag * b) % p
                    modes[e, f].append(
                        (phase, tuple((j, d) for j, d in ((0, a), (n // 2, b)) if d))
                    )
    options = []
    for (e, f), pivots in modes.items():
        for j in range(e + 1):
            a, b = sorted(
                (bank.get(0, 0, j), bank.get(0, 1, e - j)),
                key=lambda t: len(t.keys),
            )
            for k in range(f + 1):
                c, d = sorted(
                    (bank.get(1, 0, k), bank.get(1, 1, f - k)),
                    key=lambda t: len(t.keys),
                )
                if all(row.keys for row in (a, b, c, d)):
                    requests = len(a.keys) * len(c.keys) * len(pivots)
                    price = requests * min(len(b.keys), len(d.keys))
                    options.append((price, a, c, b, d, pivots))
    for _, a, c, b, d, pivots in sorted(options, key=lambda z: z[0]):
        work["grade split arms"] += 1
        groups = targets(a, c, b, d, pivots, p, work, budget, window)
        for view, requested in sorted(
            groups, key=lambda row: min(count(row[0]), len(d.keys)) * len(row[1].keys)
        ):
            if answer := three_way(
                (b, d, requested), budget, work, threshold, plain, view
            ):
                first, second, z = answer
                left, right, pivot = requested.records[z]
                return physical(
                    n, left, b.records[first], right, d.records[second], pivot
                )
    return None


def complete_projection(bank, grade, budget, work, threshold, plain, window):
    p, imag = bank.p, bank.imag
    m, n = bank.m, 2 * bank.m
    powers = bank.powers
    remaining = [window or (0, p - 1)]
    result = {}
    while remaining:
        l, r = remaining.pop()
        work["projection interval queries"] += 1
        word = solve_grade(
            bank, p, n, imag, grade, budget, work, threshold, plain, (l, r)
        )
        if not word:
            continue
        label = dot(word[1:m], powers[1:m]) % p
        assert l <= label <= r and label not in result
        assert energy(word) == grade and dot(word, powers) % p == 0
        result[label] = word
        if l < label:
            remaining.append((l, label - 1))
        if label < r:
            remaining.append((label + 1, r))
    return result


def replay(n, p, root, cap, through, budget, threshold, plain, window, project):
    powers = tuple(pow(root, i, p) for i in range(n))
    bound = min(map(energy, native_rows(p, powers)))
    if cap is None:
        cap = bound
    m = n // 2
    i = powers[m]
    assert i * i % p == p - 1
    if window and not 0 <= window[0] <= window[1] < p:
        raise ValueError("projection interval must be contained in the field range")
    prep = Counter()
    bank = QuarterBank(n, p, powers, i, prep)
    log = Counter()
    print(f"n={n}, p={p}, LLL={bound}, cap={cap}", flush=True)
    if project:
        try:
            occupied = complete_projection(
                bank, cap, budget, log, threshold, plain, window or (0, p // 2)
            )
        except Budget:
            print("projection refused", dict(log), "prep", dict(prep), flush=True)
            return
        if window is None:
            log["sign-reflected labels"] = sum(bool(label) for label in occupied)
            occupied.update(
                {
                    -label % p: tuple(-x for x in word)
                    for label, word in occupied.items()
                    if label
                }
            )
        print("complete fixed-pivot projection", sorted(occupied), flush=True)
        print("paid local tape preparation", dict(prep), flush=True)
        print("total projection work", dict(log), flush=True)
        return
    for g in range(1, cap + 1) if through else (cap,):
        work = Counter()
        try:
            hit = solve_grade(bank, p, n, i, g, budget, work, threshold, plain, window)
        except Budget:
            print(f"grade={g} refused, partial work={dict(work)}", flush=True)
            print("paid local tape preparation", dict(prep), flush=True)
            return
        log.update(work)
        print(f"grade={g}, found={bool(hit)}, work={dict(work)}", flush=True)
        if hit:
            assert energy(hit) == g and dot(powers, hit) % p == 0
            if window is not None:
                actual = dot(hit[1:m], powers[1:m]) % p
                assert window[0] <= actual <= window[1]
                print("verified left projection", actual, "in", window, flush=True)
            print("paid local tape preparation", dict(prep), flush=True)
            print(
                "verified",
                tuple((j, x) for j, x in enumerate(hit) if x),
                "TOTAL",
                dict(log),
                flush=True,
            )
            return
    if window is not None:
        print("paid local tape preparation", dict(prep), flush=True)
        print("exactly empty fixed-pivot projection interval", window, flush=True)
        return
    raise AssertionError("missed all covered grades")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fixture",
        choices=("67073", "47809", "6394600193", "5233184513"),
        default="6394600193",
    )
    parser.add_argument("--cap", type=int)
    parser.add_argument("--through", action="store_true")
    parser.add_argument("--budget", type=int, default=3_000_000)
    parser.add_argument("--threshold", type=int, default=96)
    parser.add_argument("--plain", action="store_true")
    parser.add_argument("--left-interval", type=int, nargs=2)
    parser.add_argument("--project", action="store_true")
    args = parser.parse_args()
    if (args.left_interval is not None or args.project) and (
        args.through or args.cap is None
    ):
        parser.error(
            "an exact projection interval needs one --cap grade without --through"
        )
    bank = {
        "67073": (64, 67073, 1266),
        "47809": (16, 47809, 21588),
        "6394600193": (128, 6394600193, 2277866849),
        "5233184513": (128, 5233184513, 3567123032),
    }
    replay(
        *bank[args.fixture],
        args.cap,
        args.through,
        args.budget,
        args.threshold,
        args.plain,
        args.left_interval,
        args.project,
    )
