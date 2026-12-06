"""Integer moment hulls of true paths on a guarded coarse energy DAG.

The forward and reflected backward moment hulls use integer affine lattices.
A disjoint pair certifies an edge deletion. A cap can return unknown.
"""

from itertools import combinations
from math import comb, gcd
from random import Random

from native_coarse_interval import StateCap, brute_words
from native_coarse_path_hulls import PrefixValueCap, coarse_graph, descriptors, peel, solve_total


def bezout(a, b):
    """Return g, s, t with s*a + t*b = g >= 0."""
    x, y = abs(a), abs(b)
    s0, s1, t0, t1 = 1, 0, 0, 1
    while y:
        q = x // y
        x, y = y, x - q * y
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    return x, (-s0 if a < 0 else s0), (-t0 if b < 0 else t0)


def hnf(rows, k):
    """Canonical row Hermite form using unimodular row operations."""
    pivots = {}
    for raw in rows:
        v = list(raw)
        for i in range(k):
            x = v[i]
            if not x:
                continue
            if i not in pivots:
                pivots[i] = tuple(q if x > 0 else -q for q in v)
                break
            row = pivots[i]
            q = row[i]
            if x % q == 0:
                v = [z - (x // q) * a for a, z in zip(row, v)]
            else:
                g, s, t = bezout(q, x)
                pivots[i] = tuple(s * a + t * z for a, z in zip(row, v))
                v = [(q // g) * z - (x // g) * a for a, z in zip(row, v)]
    for i in sorted(pivots, reverse=True):
        for j in sorted(pivots):
            if j > i:
                q = pivots[i][j] // pivots[j][j]
                if q:
                    pivots[i] = tuple(x - q * y for x, y in zip(pivots[i], pivots[j]))
    return tuple(pivots[i] for i in sorted(pivots))


def contains(lattice, v):
    remainder = list(v)
    for row in lattice:
        i = next(i for i, x in enumerate(row) if x)
        q, residue = divmod(remainder[i], row[i])
        if residue:
            return False
        remainder = [x - q * a for x, a in zip(remainder, row)]
    return not any(remainder)


def shift(hull, step):
    origin, lattice = hull
    k = len(origin)

    def linear(v):
        return tuple(sum(comb(j, i) * step ** (j - i) * v[i - 1] for i in range(1, j + 1))
                     for j in range(1, k + 1))

    center = tuple(c + step ** j for j, c in enumerate(linear(origin), 1))
    return center, hnf((linear(v) for v in lattice), k)


def add(table, key, value):
    if key not in table:
        table[key] = value
        return
    origin, left = table[key]
    v, right = value
    delta = tuple(x - y for x, y in zip(v, origin))
    table[key] = origin, hnf((*left, *right, delta), len(origin))


def meet(first, second, integral=True):
    """Test whether the two affine hulls intersect over Z (or Q for the control)."""
    origin, left = first
    v, right = second
    rows = hnf((*left, *right), len(origin))
    delta = [x - y for x, y in zip(v, origin)]
    if integral:
        return contains(rows, delta)
    for row in rows:
        i = next(i for i, x in enumerate(row) if x)
        delta = [row[i] * x - delta[i] * a for x, a in zip(delta, row)]
    return not any(delta)


def higher_pass(edges, total, degree, integral):
    prefix = [{(0, 0): ((0,) * degree, ())}]
    for layer in edges:
        nxt = {}
        for source, dest, _, weight in layer:
            if source in prefix[-1]:
                add(nxt, dest, shift(prefix[-1][source], weight))
        prefix.append(nxt)
    suffix = [{} for _ in prefix]
    suffix[-1] = {None: (tuple(total ** j for j in range(1, degree + 1)), ())}
    for i in reversed(range(len(edges))):
        for source, dest, _, weight in edges[i]:
            if dest in suffix[i + 1]:
                add(suffix[i], source, shift(suffix[i + 1][dest], -weight))
    return [[(a, b, d, w) for a, b, d, w in layer if a in prefix[i] and b in suffix[i + 1]
             and meet(shift(prefix[i][a], w), suffix[i + 1][b], integral)]
            for i, layer in enumerate(edges)]


def run(weights, p, target, B, Q, degree, integral=True, *,
        generated_cap=None, live_cap=None, candidate_cap=None):
    """Caps limit coarse layers and final exact-score enumeration per target."""
    if degree < 1:
        raise ValueError("positive moment degree required")
    try:
        graph = coarse_graph(weights, p, target, B, Q,
                             generated_cap=generated_cap, live_cap=live_cap)
    except StateCap as cap:
        return None, {"status": "unknown", "cap": str(cap)}
    report = dict(status="empty", totals=[], capped_totals=[])
    if not graph:
        return None, report
    root = descriptors(graph)[0][-1][None]
    step = p * Q
    for total in range(root.lo + (-root.lo) % step, root.hi + 1, step):
        edges, _, _ = peel(graph, total)
        counts = [sum(map(len, edges))]
        while edges:
            new = higher_pass(edges, total, degree, integral)
            if edges == new:
                break
            edges, _, _ = peel(new, total)
            counts.append(sum(map(len, edges)))
        report["totals"].append((total, counts))
        if edges:
            try:
                word, _, _ = solve_total(edges, total, candidate_cap=candidate_cap)
            except PrefixValueCap as cap:
                report["status"] = "unknown"
                report["capped_totals"].append((total, cap.count))
                continue
            if word is not None:
                assert sum(t * t for t in word) == B
                assert (sum(a * t for a, t in zip(weights, word)) - target) % p == 0
                report["status"] = "found"
                return word, report
    return None, report


def determinant(matrix):
    if not matrix:
        return 1
    total = 0
    for j, x in enumerate(matrix[0]):
        if x:
            minor = [row[:j] + row[j + 1:] for row in matrix[1:]]
            total += (-1) ** j * x * determinant(minor)
    return total


def rank_and_index(rows, k):
    """Independent small-matrix check by determinantal divisors."""
    for size in reversed(range(1, min(k, len(rows)) + 1)):
        divisor = 0
        for group in combinations(rows, size):
            for columns in combinations(range(k), size):
                minor = [[row[j] for j in columns] for row in group]
                divisor = gcd(divisor, determinant(minor))
                if divisor == 1:
                    return size, divisor
        if divisor:
            return size, divisor
    return 0, 1


def audit():
    rng = Random(72321)
    for k in range(1, 5):
        for _ in range(28):
            rows = [tuple(rng.randrange(-8, 9) for _ in range(k)) for _ in range(rng.randrange(1, 9))]
            basis = hnf(rows, k)
            assert all(contains(basis, row) for row in rows)
            assert rank_and_index(basis, k) == rank_and_index(rows, k)
    for _ in range(32):
        n, B, p = rng.randrange(1, 6), rng.randrange(6), rng.choice((8, 17, 41))
        weights = [rng.randrange(-p, p) for _ in range(n)]
        target = rng.randrange(p)
        word, info = run(weights, p, target, B, 2 ** rng.randrange(4), rng.choice((2, 3)))
        hits = {x for x in brute_words(n, B, True)
                if (sum(a * b for a, b in zip(x, weights)) - target) % p == 0}
        assert info["status"] == ("found" if hits else "empty")
        assert (word in hits) if hits else (word is None)

    for n, p, omega, B, Q in [(8, 337, 191, 5, 4), (8, 337, 191, 6, 16),
                               (8, 113, 35, 4, 4), (16, 97, 19, 3, 4), (16, 65537, 2, 5, 4)]:
        weights = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
        for k in (2, 3):
            word, info = run(weights, p, 0, B, Q, k)
            assert info["status"] == ("found" if word is not None else "empty")
            print(n, p, B, Q, k, info, "hit", word)
    for p, omega, B, k, counts, rational_count in [
            (113, 35, 4, 4, [100, 51, 39, 0], 96), (337, 191, 5, 7, [130, 66, 42, 0], 104)]:
        weights = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(8)]
        word, info = run(weights, p, 0, B, 4, k, candidate_cap=0)
        assert word is None and info["status"] == "empty" and info["totals"] == [(0, counts)]
        word, control = run(weights, p, 0, B, 4, k, integral=False, candidate_cap=0)
        assert word is None and control["status"] == "unknown"
        assert control["totals"][0][1][-1] == rational_count
        print("strict integral-moment NO", p, B, k, counts, "rational fixed point", control)
    weights = [pow(191, i, 337) for i in range(8)]
    for cap in ({"generated_cap": 0}, {"live_cap": 0}, {"candidate_cap": 0}):
        assert run(weights, 337, 0, 6, 16, 2, **cap)[1]["status"] == "unknown"
    print("112 exact HNF checks, 32 exhaustive targets, and capped outcomes passed")


if __name__ == "__main__":
    audit()
