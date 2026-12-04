"""Compare the seven XOR Gaussian lane matchings, then audit the original native ball.

Requires python-flint. The independent ball audit never supplies a
candidate, an endpoint, a lane order or a slope to the selector.
"""

from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import comb, isqrt
from time import perf_counter

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


def multiply(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def subtract(a, b):
    return (a[0] - b[0], a[1] - b[1])


def read(z, theta, p):
    return (z[0] + theta * z[1]) % p


def physical_ball(dim, cap):
    def walk(prefix, remaining):
        if len(prefix) == dim:
            yield prefix
            return
        bound = isqrt(remaining)
        for digit in range(-bound, bound + 1):
            yield from walk(prefix + (digit,), remaining - digit * digit)

    return list(walk((), cap))


def matching(n, p, omega, cap, refs, mask):
    theta = pow(omega, n // 2, p)
    assert theta * theta % p == p - 1 and (9 * cap) ** 2 < p
    sites = [(i, i ^ mask) for i in range(n) if i < (i ^ mask)]
    blocks = len(sites)
    arms = [[(f[i], f[j]) for i, j in sites] for f in refs]
    ball = physical_ball(2, cap)
    by_reading = {read(z, theta, p): z for z in ball}
    assert len(by_reading) == len(ball)
    costs = {z: energy(z) for z in ball}
    edges = {}
    work = Counter()
    for i, j in permutations(range(blocks), 2):
        menu = {}
        for first, second in combinations(range(len(arms)), 2):
            work['sources'] += 1
            a, b = arms[first], arms[second]
            dx = read(subtract(a[i], b[i]), theta, p)
            dy = read(subtract(a[j], b[j]), theta, p)
            if dx and dy:
                slope = dy * pow(dx, -1, p) % p
                offset = (read(a[j], theta, p) - slope * read(a[i], theta, p)) % p
                menu.setdefault((slope, offset), (first, second))
        edges[i, j] = []
        for (slope, offset), source in menu.items():
            work['laws'] += 1
            pairs = {}
            for x in ball:
                work['pair lookups'] += 1
                y = by_reading.get((slope * read(x, theta, p) + offset) % p)
                if y is not None and costs[x] + costs[y] <= cap:
                    pairs[x] = y
            if len(pairs) < 2:
                continue
            (a, b), (c, d) = list(pairs.items())[:2]
            dx, dy = subtract(c, a), subtract(d, b)
            assert dx != (0, 0) and dy != (0, 0)
            assert all(multiply(dx, subtract(y, b)) == multiply(dy, subtract(x, a))
                       for x, y in pairs.items())
            edges[i, j].append((pairs, (source, slope, offset, len(pairs))))
    hits = {}

    def visit(path, candidates, chosen):
        depth = len(chosen) + 1
        if depth == blocks:
            work['terminal paths'] += 1
            priced = []
            for digits, cost in candidates:
                word = [0] * n
                for k, pair in zip(path, digits):
                    i, j = sites[k]
                    word[i], word[j] = pair
                word = tuple(word)
                assert cost == energy(word)
                priced.append((word, cost, evaluate(word, omega, p)))
            work['original checks'] += len(priced)
            for word, cost, residue in priced:
                if cost and residue == 0:
                    evidence = (path, chosen, tuple(priced))
                    if word not in hits or len(priced) < len(hits[word][2]):
                        hits[word] = evidence
            return
        for pairs, law in edges[path[depth - 1], path[depth]]:
            work['joins'] += 1
            kept = []
            for digits, cost in candidates:
                work['lane lookups'] += 1
                value = pairs.get(digits[-1])
                if value is not None and cost + costs[value] <= cap:
                    kept.append((digits + (value,), cost + costs[value]))
            if len(kept) >= 2:
                visit(path, kept, chosen + (law,))

    for rest in permutations(range(1, blocks)):
        visit((0,) + rest, [((z,), costs[z]) for z in ball], ())
    return hits, work


def reference_audit(n, p, omega, cap):
    half = physical_ball(n // 2, cap)
    left = defaultdict(list)
    for u in half:
        left[evaluate(u, omega, p)].append((u, energy(u)))
    factor = pow(omega, n // 2, p)
    words = set()
    for v in half:
        for u, norm_u in left.get(-factor * evaluate(v, omega, p) % p, ()):
            if 0 < norm_u + energy(v) <= cap:
                words.add(u + v)
    return words, len(half)


def main():
    n, p, omega = 8, 26449, 5935
    rows = reduce_rows(native_basis(n, p, omega), .75)
    assert all(evaluate(row, omega, p) == 0 for row in rows)
    cap = min(map(energy, rows))
    longer = [v for v in rows if energy(v) > cap][:5]
    refs = [tuple(sign * a for a in row) for row in longer for sign in (1, -1)]
    print('incumbent', cap, 'source energies', list(map(energy, longer)))
    all_hits = {}
    total = Counter()
    start = perf_counter()
    for mask in (4, 1, 2, 3, 5, 6, 7):
        hits, work = matching(n, p, omega, cap, refs, mask)
        assert work['sources'] == 12 * comb(len(refs), 2)
        assert len(hits) == (2 if mask == 7 else 0)
        all_hits.update(hits)
        total.update(work)
        print('mask', mask, 'hits', len(hits), 'work', dict(work))
    print('total', dict(total), 'selector seconds', round(perf_counter() - start, 3))
    word = (0, -1, -1, 0, -2, 1, 3, 1)
    path, laws, priced = all_hits[word]
    assert sorted((value, syndrome == 0) for _, value, syndrome in priced) == [(13, False), (17, True)]
    print('example path', path, 'laws (row pair, slope, offset, pair count)', laws)
    print('original terminal prices', priced)
    words, per_half = reference_audit(n, p, omega, cap)
    assert len(words) == 16 and {energy(v) for v in words} == {17}
    assert set(all_hits) <= words and len(all_hits) == 2
    rotated = tuple(next(row for row in rows if energy(row) == cap))
    orbit = set()
    for _ in range(2 * n):
        orbit.add(rotated)
        rotated = (-rotated[-1],) + rotated[:-1]
    assert words == orbit
    print('independent audit', per_half, 'words per physical half', len(words), 'global minima')


if __name__ == '__main__':
    main()
