"""Read exact raw targets by extremal deviations or an AP-width preflight."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, pairwise
from math import gcd, isqrt

from congruence_dither_anchors import SplitBall, energy, native_rows
from overflow_regression_cuts import first_overflow, terminal_targets


def add_hull(a, b):
    if a is None:
        return b
    if b is None:
        return a
    low, high = min(a[0], b[0]), max(a[1], b[1])
    return low, high, gcd(a[2], b[2], a[0] - b[0])


def shifted(a, offset):
    return None if a is None else (a[0] + offset, a[1] + offset, a[2])


def reflected(a, target):
    return None if a is None else (target - a[1], target - a[0], a[2])


def contains(a, x):
    return a[0] <= x <= a[1] and (not a[2] or (x - a[0]) % a[2] == 0)


def intersection(a, b):
    if a is None or b is None:
        return None
    if not a[2]:
        return a if contains(b, a[0]) else None
    if not b[2]:
        return b if contains(a, b[0]) else None
    low, high = max(a[0], b[0]), min(a[1], b[1])
    c = gcd(a[2], b[2])
    diff = b[0] - a[0]
    if diff % c:
        return None
    q = b[2] // c
    k = (diff // c * pow(a[2] // c, -1, q)) % q
    step = a[2] * q
    start = a[0] + a[2] * k
    first = low + (start - low) % step
    last = high - (high - start) % step
    if first > last:
        return None
    return first, last, step if first < last else 0


def size(a):
    return ((a[1] - a[0]) // a[2] + 1 if a[2] else 1) if a else 0


def ap_passes(rows, start, end, target, cap=20, early_width=None):
    length = len(rows)
    count = Counter()
    forward = [{start: (0, 0, 0)}]
    for row in rows:
        nxt = {}
        for u, v, _, a in row:
            if u in forward[-1]:
                nxt[v] = add_hull(nxt.get(v), shifted(forward[-1][u], a))
                count["initial hull arcs"] += 1
        forward.append(nxt)
    suffix = [None] * (length + 1)
    suffix[-1] = {end: (0, 0, 0)}
    for i in reversed(range(length)):
        aft = {}
        for u, v, _, a in rows[i]:
            if v in suffix[i + 1]:
                aft[u] = add_hull(aft.get(u), shifted(suffix[i + 1][v], a))
                count["initial hull arcs"] += 1
        suffix[i] = aft
    domains = []
    for p, s in zip(forward, suffix):
        domains.append(
            {
                v: intersection(p[v], reflected(s[v], target))
                for v in p.keys() & s.keys()
            }
        )
    for _ in range(cap):
        if early_width is not None and all(
            sum(map(size, layer.values())) <= early_width for layer in domains
        ):
            break
        changed = False
        for i, row in enumerate(rows):
            nxt = {}
            for u, v, _, a in row:
                moved = intersection(
                    shifted(domains[i].get(u), a), domains[i + 1].get(v)
                )
                count["propagation arcs"] += 1
                if moved:
                    nxt[v] = add_hull(nxt.get(v), moved)
            if nxt != domains[i + 1]:
                changed = True
            domains[i + 1] = nxt
        for i in reversed(range(length)):
            aft = {}
            for u, v, _, a in rows[i]:
                moved = intersection(
                    domains[i].get(u), shifted(domains[i + 1].get(v), -a)
                )
                count["propagation arcs"] += 1
                if moved:
                    aft[u] = add_hull(aft.get(u), moved)
            if aft != domains[i]:
                changed = True
            domains[i] = aft
        count["sweeps"] += 1
        if not changed:
            break
    count["width"] = max(sum(map(size, d.values())) for d in domains)
    return domains, count


def raw_target_count(rows, start, end, target, width, sweeps=20):
    domains, count = ap_passes(rows, start, end, target, sweeps, width)
    if count["width"] > width:
        return None, None, count
    states = {start: {0: 1}} if domains[0].get(start) else {}
    retained = []
    for i, row in enumerate(rows):
        nxt = defaultdict(Counter)
        predecessor = {}
        for u, v, digit, a in row:
            box = domains[i + 1].get(v)
            if box:
                for key, weight in states.get(u, {}).items():
                    count["exact transitions"] += 1
                    arrival = key + a
                    if contains(box, arrival):
                        nxt[v][arrival] += weight
                        predecessor[v, arrival] = u, key, digit
        states = nxt
        retained.append(predecessor)
    total = states.get(end, {}).get(target, 0)
    if not total:
        return 0, None, count
    word = []
    vertex, raw = end, target
    for layer in reversed(retained):
        vertex, raw, digit = layer[vertex, raw]
        word.append(digit)
    assert (vertex, raw) == (start, 0)
    return total, tuple(reversed(word)), count


def suffix_min(rows, end, mode):
    result = [None] * (len(rows) + 1)
    result[-1] = {end: 0}
    for i in reversed(range(len(rows))):
        layer = {}
        for u, v, _, a in rows[i]:
            if v in result[i + 1]:
                value = mode * a + result[i + 1][v]
                layer[u] = min(layer.get(u, value), value)
        result[i] = layer
    return result


def deviation_rows(rows, start, end, target, mode):
    suffix = suffix_min(rows, end, mode)
    if start not in suffix[0]:
        return None, -1, -1, 0
    deficit = target * mode - suffix[0][start]
    if deficit < 0:
        return None, deficit, -1, 0
    actual = [
        [
            (u, v, digit, mode * a + suffix[i + 1][v] - suffix[i][u])
            for u, v, digit, a in row
            if v in suffix[i + 1]
        ]
        for i, row in enumerate(rows)
    ]
    states = {start: {0: 0}}
    updates = 0
    for row in actual:
        nxt = defaultdict(dict)
        for u, v, _, loss in row:
            for count, score in states.get(u, {}).items():
                count += loss > 0
                score += loss
                updates += 1
                if score <= deficit:
                    nxt[v][count] = min(nxt[v].get(count, score), score)
        states = nxt
    return actual, deficit, max(states.get(end, {}), default=-1), updates


def deviation_count(rows, start, end, target, budget):
    variants = [deviation_rows(rows, start, end, target, mode) for mode in (1, -1)]
    work = Counter({"deviation updates": sum(x[-1] for x in variants)})
    actual, deficit, limit, _ = min(variants, key=lambda x: x[2])
    work["deficit"] = deficit
    work["max deviations"] = limit
    if limit < 0:
        return 0, None, work
    if limit > budget:
        return None, None, work

    @cache
    def ground(at, node, stop, finish):
        if at == stop:
            return (1, ()) if node == finish else (0, ())
        n = 0
        representative = ()
        for u, v, digit, loss in actual[at]:
            if u == node and loss == 0:
                count, tail = ground(at + 1, v, stop, finish)
                work["zero-gap offers"] += 1
                if count:
                    n += count
                    representative = (digit, *tail)
        return n, representative

    charges = [
        (i, u, v, digit, a)
        for i, row in enumerate(actual)
        for u, v, digit, a in row
        if 0 < a <= deficit
    ]
    answer, word = 0, None
    for k in range(limit + 1):
        for part in combinations(charges, k):
            work["charged tuples"] += 1
            if any(a[0] >= b[0] for a, b in pairwise(part)):
                continue
            if sum(arc[-1] for arc in part) != deficit:
                continue
            at, node, count, prefix = 0, start, 1, ()
            for i, u, v, digit, _ in part:
                n, carry = ground(at, node, i, u)
                count *= n
                if not count:
                    break
                prefix += (*carry, digit)
                at, node = i + 1, v
            if count:
                n, carry = ground(at, node, len(rows), end)
                if n:
                    answer += count * n
                    word = prefix + carry
    return answer, word, work


def grade_graph(weights, grade):
    return [
        [
            (j, j + d * d, d, d * weight)
            for j in range(grade + 1)
            for d in range(-isqrt(grade - j), isqrt(grade - j) + 1)
        ]
        for weight in weights
    ]


def p113_cube():
    n, p, root = 8, 113, 35
    weights = [(pow(root, i, p) + p // 2) % p - p // 2 for i in range(n)]
    grade = min(map(energy, native_rows(p, weights)))
    assert grade == 5
    support = set(sorted(range(n), key=lambda i: (-abs(weights[i]), i))[:grade])
    height = sum(abs(weights[i]) for i in support)
    carries = sorted(
        range(-(height // p), height // p + 1),
        key=lambda c: (-abs(c), -c),
    )
    rows = [
        [(0, 0, digit, w * digit) for digit in ((-1, 1) if i in support else (0,))]
        for i, w in enumerate(weights)
    ]
    for c in carries:
        answer, word, work = deviation_count(rows, 0, 0, p * c, 2)
        if answer:
            break
    assert c == 1 and answer == 1
    lower = Counter()
    for trial in range(1, grade):
        graph = grade_graph(weights, trial)
        radius = max(map(abs, weights)) * trial // p
        for carry in range(-radius, radius + 1):
            count, _, price = raw_target_count(graph, 0, trial, p * carry, 400)
            assert count == 0
            lower["charts"] += 1
            lower["work"] += sum(
                price[name]
                for name in (
                    "initial hull arcs",
                    "propagation arcs",
                    "exact transitions",
                )
            )
    references = {v for v in SplitBall(p, weights, grade).fiber(0, grade) if any(v)}
    assert (
        answer == 1
        and word in references
        and all(energy(f) == grade for f in references)
    )
    print(
        "occupied cube p=113",
        "input-acquired support",
        sorted(support),
        "word",
        word,
        "paths",
        answer,
        dict(work),
        "lower proof",
        dict(lower),
        flush=True,
    )


def native_charts(n, p, root, grade, cap, numerical_width, sweeps):
    weights = tuple((pow(root, i, p) + p // 2) % p - p // 2 for i in range(n))
    scale, _, arcs, _, _ = first_overflow(weights, p, grade, cap)
    rows = []
    for w, layer in zip(weights, arcs):
        row = []
        for u, v, digit, error in layer:
            z = (scale * w * digit - error) // p
            assert (u[1] + z - v[1]) % scale == 0
            score = w * digit - p * ((u[1] + z - v[1]) // scale)
            row.append((u, v, digit, score))
        rows.append(row)
    checked = Counter()
    total = 0
    words = set()
    for end, raw in terminal_targets(arcs, p, scale):
        target = p * ((end[1] + raw // p) // scale)
        value, word, work = raw_target_count(
            rows, (0, 0), end, target, numerical_width, sweeps
        )
        checked["charts"] += 1
        if value is None:
            checked["refused"] += 1
        else:
            total += value
        if word is not None:
            assert energy(word) == grade
            assert sum(x * w for x, w in zip(word, weights)) % p == 0
            words.add(word)
        for k, v in work.items():
            if k == "width":
                checked[k] = max(checked[k], v)
            else:
                checked[k] += v
    reference = {f for f in SplitBall(p, weights, grade).fiber(0, grade) if any(f)}
    assert all(energy(f) == grade for f in reference)
    assert words <= reference
    if not checked["refused"]:
        assert total == len(reference)
    print(
        "native p",
        p,
        "priceable paths",
        total,
        "verified examples",
        sorted(words),
        dict(checked),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fixture", choices=("113", "337", "641", "1153", "47809"), default="113"
    )
    parser.add_argument("--width", type=int, default=100)
    parser.add_argument("--sweeps", type=int, default=20)
    args = parser.parse_args()
    bank = {
        "337": (8, 337, 191, 6, 45),
        "641": (16, 641, 160, 4, 100),
        "1153": (16, 1153, 194, 4, 24),
        "47809": (16, 47809, 21588, 8, 500),
    }
    if args.fixture == "113":
        p113_cube()
    else:
        native_charts(*bank[args.fixture], args.width, args.sweeps)
