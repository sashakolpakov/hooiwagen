"""Certify entire edit balls of native-anchor planes, including a subfield twist."""

from collections import Counter
from dataclasses import dataclass
from itertools import combinations, product
from math import comb, gcd, isqrt
from random import Random

from flint import fmpz
from foreign_record_ratios import native_rows


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def rotate(word, shift):
    return [-x for x in word[-shift:]] + word[:-shift]


def orthogonalize(rows):
    # Store positive integer multiples of the Gram--Schmidt directions.
    data = []
    for row in rows:
        v = row[:]
        for s, ss, _ in data:
            coeff = dot(s, v)
            if coeff:
                g = gcd(coeff, ss)
                scale, weight = ss // g, coeff // g
                v = [scale * x - weight * y for x, y in zip(v, s)]
                content = gcd(*v)
                if content > 1:
                    v = [x // content for x in v]
        denominator = dot(v, row)
        assert denominator > 0
        data.append((v, dot(v, v), denominator))
    return data


def nearest_plane(target, rows, data):
    residual = target[:]
    for row, (direction, _, den) in zip(reversed(rows), reversed(data)):
        numerator = dot(residual, direction)
        multiple = (2 * numerator + den) // (2 * den)
        if multiple:
            residual = [x - multiple * y for x, y in zip(residual, row)]
    return [x - y for x, y in zip(target, residual)]


def targets(n, d, seed):
    rng = Random(seed)
    m = n // d
    a, b = [0] * n, [0] * n
    for j in range(m):
        alphabet = 2 if seed % 4 == 1 else (4 if d == 1 else 6)
        mode = rng.randrange(alphabet)
        first = 0 if d == 1 else rng.randrange(2)
        second = 0 if d == 1 else (first + mode // 4) % 2
        if mode != 1:
            a[j + first * m] = rng.choice((-1, 1))
        if mode != 0:
            b[j + second * m] = rng.choice((-1, 1))
    return a, b


def after_deletions(classes, deleted):
    # Keep as many pairs as possible inside individual projective classes.
    remaining = sum(classes) - deleted
    if remaining < 2:
        return 0
    edges = comb(remaining, 2)
    for size in classes:
        kept = min(remaining, size)
        edges -= comb(kept, 2)
        remaining -= kept
    return edges


def analyze_lanes(a, b, d):
    m = len(a) // d
    lanes = []
    classes = Counter()
    for j in range(m):
        ar, br = a[j], b[j]
        ai, bi = (a[j + m], b[j + m]) if d == 2 else (0, 0)
        lanes.append((ar, ai, br, bi))
        if (br, bi) == (0, 0):
            if (ar, ai) != (0, 0):
                classes[None] += 1
        else:
            triple = ar * br + ai * bi, ai * br - ar * bi, br * br + bi * bi
            g = gcd(*triple)
            classes[tuple(c // g for c in triple)] += 1
    sizes = sorted(classes.values(), reverse=True)
    pivot = None
    minors = 0
    for i, j in combinations(range(m), 2):
        ar, ai, br, bi = lanes[i]
        cr, ci, dr, di = lanes[j]
        re, im = (
            ar * dr - ai * di - cr * br + ci * bi,
            ar * di + ai * dr - cr * bi - ci * br,
        )
        norm = re * re + im * im
        minors += bool(norm)
        if norm == 1 and pivot is None:
            pivot = i, j
    assert minors == after_deletions(sizes, 0)
    return sizes, minors, pivot


def max_budget(m, d, total_cost, classes, minors, exact_deletions=False):
    for e in range(1, m + 1):
        if exact_deletions:
            lower = after_deletions(classes, e)
        else:
            lower = minors - comb(m, 2) + comb(m - e, 2)
        # Compare K_lower>d^2 E(sqrt(total_cost)+sqrt(E))^2 without floats.
        remaining = lower - d * d * e * (total_cost + e)
        if remaining <= 0 or remaining**2 <= 4 * d**4 * e**3 * total_cost:
            return e - 1
    return m


def ball_count(dimension, e):
    coefficients = [1] + [0] * e
    for _ in range(dimension):
        coefficients = [
            coefficients[j]
            + 2 * sum(coefficients[j - k * k] for k in range(1, isqrt(j) + 1))
            for j in range(e + 1)
        ]
    return sum(coefficients)


@dataclass
class Chart:
    seed: int
    a: list
    b: list
    classes: list
    minors: int
    pivot: tuple
    e: int
    sharper: int
    gram: list
    lower: int


def certify_pair(a, b, d, seed, incumbent):
    n = len(a)
    classes, minors, pivot = analyze_lanes(a, b, d)
    basis = [a, b]
    if d == 2:
        basis.extend((rotate(a, n // 2), rotate(b, n // 2)))
    gram = [[dot(v, w) for w in basis] for v in basis]
    lower = min(
        row[i] - sum(abs(x) for j, x in enumerate(row) if i != j)
        for i, row in enumerate(gram)
    )
    if lower <= incumbent or pivot is None:
        return None
    total = dot(a, a) + dot(b, b)
    e = max_budget(n // d, d, total, classes, minors)
    sharper = max_budget(n // d, d, total, classes, minors, True)
    return Chart(seed, a, b, classes, minors, pivot, e, sharper, gram, lower)


def price_anchor_plane(chart):
    # A unit two-lane minor gives the full integral plane. Its Gram lower
    # bound limits an integer multiplier search in dimension two or four.
    gram = chart.gram
    cap = min(row[i] for i, row in enumerate(gram))
    radius = isqrt(cap // chart.lower)
    best = cap
    probes = 0
    for c in product(range(-radius, radius + 1), repeat=len(gram)):
        if any(c):
            probes += 1
            best = min(best, sum(x * dot(row, c) for x, row in zip(c, gram)))
    return best, probes


def report(chart, d, incumbent, label):
    a, b = chart.a, chart.b
    n = len(a)
    e = chart.e
    assert chart.pivot is not None
    plane_min, prices = price_anchor_plane(chart)
    assert plane_min >= chart.lower > incumbent
    distinct = ball_count(2 * (n - 2 * d), e)
    both_nonzero = distinct - 2 * ball_count(n - 2 * d, e) + 1
    assert both_nonzero % 4 == 0
    print(
        f"  {label}, d={d}, seed {chart.seed}: q=({dot(a, a)},{dot(b, b)}), "
        f"{sum(chart.classes)} nonzero lanes, K={chart.minors}, "
        f"unit pivot {chart.pivot}, plane minimum {plane_min} ({prices} probes, "
        f"Gram lower bound {chart.lower}).",
        flush=True,
    )
    print(
        f"    E={e}, sharp-deletion E={chart.sharper}, "
        f"{ball_count(2 * n, e)} ordered presentations, {distinct} distinct pinned planes, "
        f"at least {both_nonzero // 4} distinct with two foreign records.",
        flush=True,
    )
    # Compute the Cramer pivots using unchanged rows only. On those rows the
    # originals supply both columns, with no energy contribution from edits.
    clean = clean_budget(chart, d)
    print(f"    unchanged pivots on all lanes give E={clean}.", flush=True)


def clean_budget(chart, d):
    total = dot(chart.a, chart.a) + dot(chart.b, chart.b)
    return max(
        e
        for e in range(sum(chart.classes) + 1)
        if after_deletions(chart.classes, e) > d * d * e * total
    )


def foreign_bucket(a, p, powers, rows, incumbent):
    # Split an attained dense native word between two physical foreign views.
    # The bucket is e(x)/e(y)=-1 and can have a changing native sum.
    n = len(a)
    x = [c if j % 2 == 0 else 0 for j, c in enumerate(a)]
    y = [v - u for v, u in zip(a, x)]
    assert dot(x, powers) % p and (dot(x, powers) + dot(y, powers)) % p == 0
    chart = certify_pair(x, y, 1, 0, incumbent)
    assert chart is not None
    e = clean_budget(chart, 1)
    # A unit pivot makes the rational plane its integer span. The Gershgorin
    # bound certifies even the full integral plane is above the native cap.
    assert chart.lower > incumbent
    h = min(rows, key=lambda z: dot(z, z))
    assert dot(h, h) == incumbent and e >= incumbent
    xp = [v + c for v, c in zip(x, h)]
    assert dot(xp, powers) % p == dot(x, powers) % p
    # h lies outside the representative plane by its certified norm gap.
    i, j = next(
        (i, j) for i, j in combinations(range(n), 2) if xp[i] * y[j] != xp[j] * y[i]
    )
    free = n - len({i, j} | {j for j, c in enumerate(h) if c})
    remaining = (e - incumbent) // 2
    # All (xp+z, y-z) have the fixed new sum x+y+h outside the original
    # plane, and the unmodified pivot proves pairwise distinctness.
    distinct = ball_count(free, remaining)
    print(
        f"  foreign ratio -1: representative K={chart.minors}, "
        f"q=({dot(x, x)},{dot(y, y)}), plane Gram lower={chart.lower}, "
        f"unchanged-pivot E={e}; actual native innovation q(h)={incumbent}. "
        f"The fixed-innovation family has {distinct} distinct new planes, "
        f"at least {(distinct + 1) // 2} attained by two foreign records.",
        flush=True,
    )


def small_audit(chart, p, powers, cap):
    # Search each genuinely changed rational plane independently at its two
    # pivot digits. No edit-bound test is used inside this comparison.
    a, b = chart.a, chart.b
    n = len(a)
    count = both_foreign = through_cap = 0
    budget = 2
    for cost in range(budget + 1):
        for sites in combinations(range(2 * n), cost):
            for signs in product((-1, 1), repeat=cost):
                x, y = a[:], b[:]
                for site, sign in zip(sites, signs):
                    (x if site < n else y)[site % n] += sign
                count += 1
                both_foreign += bool(dot(x, powers) % p and dot(y, powers) % p)
                i, j, det = next(
                    (i, j, x[i] * y[j] - x[j] * y[i])
                    for i, j in combinations(range(n), 2)
                    if x[i] * y[j] != x[j] * y[i]
                )
                xx, xy, yy = dot(x, x), dot(x, y), dot(y, y)
                for ci, cj in product(range(-isqrt(cap), isqrt(cap) + 1), repeat=2):
                    aa, bb = ci * y[j] - cj * y[i], x[i] * cj - x[j] * ci
                    numerator = aa * aa * xx + 2 * aa * bb * xy + bb * bb * yy
                    if not 0 < numerator <= cap * det * det:
                        continue
                    scaled = [aa * u + bb * v for u, v in zip(x, y)]
                    if (
                        all(v % det == 0 for v in scaled)
                        and dot([v // det for v in scaled], powers) % p == 0
                    ):
                        through_cap += 1
    assert count == ball_count(2 * n, budget) and through_cap == 0
    print(
        f"  independent audit at E={budget}: {count} planes with multiplicity, "
        f"{both_foreign} two-foreign records, {through_cap} positive native vectors "
        f"through the LLL cap {cap}.",
        flush=True,
    )


def run(n, p, w, degrees, audit=False):
    assert fmpz(p).is_prime() and pow(w, n, p) == p - 1
    powers = [pow(w, j, p) for j in range(n)]
    rows = []
    for sparse in native_rows(n, p, powers):
        row = [0] * n
        for j, c in sparse:
            row[j] = c
        rows.append(row)
    incumbent = min(dot(row, row) for row in rows)
    ortho = orthogonalize(rows)
    print(f"n={n}, p={p}, root={w}; LLL incumbent {incumbent}.", flush=True)
    for d in degrees:
        charts = []
        twists = []
        for seed in range(32):
            a, b = [nearest_plane(t, rows, ortho) for t in targets(n, d, seed)]
            assert dot(a, powers) % p == dot(b, powers) % p == 0
            chart = certify_pair(a, b, d, seed, incumbent)
            if chart:
                charts.append(chart)
            c = rotate(a, n // (2 * d))
            assert dot(c, powers) % p == 0
            twist = certify_pair(a, c, d, seed, incumbent)
            if twist:
                assert 4 * twist.minors >= sum(twist.classes) ** 2
                twists.append(twist)
        key = lambda c: (c.e, c.sharper, -c.seed)
        winner = max(charts, key=key)
        assert winner.e > 0 and winner.e < p // 2
        report(winner, d, incumbent, "two independent targets")
        if n == 128 and d == 1:
            foreign_bucket(winner.a, p, powers, rows, incumbent)
        if twists:
            # Test the chosen first anchor even if a different seed gives a larger edit ball.
            displayed = [t for t in twists if t.seed == winner.seed]
            best_twist = max(twists, key=key)
            if not displayed or best_twist.seed != displayed[0].seed:
                displayed.append(best_twist)
            for t in displayed:
                report(t, d, incumbent, "single-anchor twist")
                nocc = sum(t.classes)
                bound = nocc * nocc // 4
                budget = max_budget(n // d, d, 2 * dot(t.a, t.a), t.classes, bound)
                print(
                    f"    paired-class lower bound N^2/4={bound} alone certifies E={budget}.",
                    flush=True,
                )
        if audit:
            assert d == 1 and winner.e >= 2
            small_audit(winner, p, powers, incumbent)


if __name__ == "__main__":
    run(64, 67073, 1266, (1, 2))
    run(128, 6394600193, 2277866849, (1, 2))
    run(32, 5953, 2840, (1,), audit=True)
