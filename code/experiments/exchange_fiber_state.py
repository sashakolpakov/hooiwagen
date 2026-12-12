"""Exact exchange price at a split Gaussian prime. Python standard library only."""

from collections import Counter
from itertools import product
from math import isqrt


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def add_scaled(left, scalar, right):
    return tuple(a + scalar * b for a, b in zip(left, right))


def norm(vector):
    return dot(vector, vector)


def gauss_reduce(first, second):
    steps = 0
    while True:
        if norm(first) > norm(second):
            first, second = second, first
        numerator = dot(first, second)
        denominator = norm(first)
        if 2 * abs(numerator) <= denominator:
            return first, second, steps
        quotient = (2 * numerator + denominator) // (2 * denominator)
        second = add_scaled(second, -quotient, first)
        steps += 1


def ceil_div(a, b):
    return -((-a) // b)


def parity_minima(first, second, parity, stats):
    # In a fixed second coordinate, the two integers bracketing the real
    # optimum include all closest choices for the first coordinate.
    pa, pb = parity
    initial = add_scaled(tuple(pa * x for x in first), pb, second)
    best = norm(initial)
    det = abs(first[0] * second[1] - first[1] * second[0])
    second_cap = isqrt(best * norm(first)) // det
    found = set()
    for line in range(ceil_div(-second_cap - pb, 2), (second_cap - pb) // 2 + 1):
        b = pb + 2 * line
        stats["parity CVP lines"] += 1
        lower = (-b * dot(first, second) - pa * norm(first)) // (2 * norm(first))
        for coefficient in (lower, lower + 1):
            a = pa + 2 * coefficient
            point = add_scaled(tuple(a * x for x in first), b, second)
            value = norm(point)
            stats["parity CVP candidates"] += 1
            if value < best:
                found.clear()
                best = value
            if value == best:
                found.add(point)
    if not found:
        raise AssertionError("initial point was feasible")
    return found


def det(left, right):
    return left[0] * right[1] - left[1] * right[0]


def translated_cvp(offset, first, second):
    area = det(first, second)
    if area < 0:
        second = tuple(-digit for digit in second)
        area = -area
    cross = det(first, offset)
    first_norm = norm(first)
    nearest_line = (-2 * cross + area) // (2 * area)
    anchor = add_scaled(offset, nearest_line, second)
    k = (-2 * dot(anchor, first) + first_norm) // (2 * first_norm)
    best = norm(add_scaled(anchor, k, first))
    radius = isqrt(first_norm * best)
    closest = set()
    for line in range(ceil_div(-radius - cross, area), (radius - cross) // area + 1):
        anchor = add_scaled(offset, line, second)
        lower = (-dot(anchor, first)) // first_norm
        for k in (lower, lower + 1):
            point = add_scaled(anchor, k, first)
            value = norm(point)
            if value < best:
                closest.clear()
                best = value
            if value == best:
                closest.add(point)
    return closest


def exchange_state(p, root, weight, label=None):
    assert p % 2 == 1 and (root * root + 1) % p == 0
    # The physical difference kernel is spanned by (p,0) and (-root,1).
    first, second, steps = gauss_reduce((p, 0), (-root, 1))
    stats = Counter({"Gauss updates": steps})
    dictionary = set()
    shortest = set()
    for parity in product(range(2), repeat=2):
        points = parity_minima(first, second, parity, stats)
        dictionary.update(points)
        if parity != (0, 0):
            shortest.update(points)
    shortest_norm = min(map(norm, shortest))
    shortest = {point for point in shortest if norm(point) == shortest_norm}
    assert all((u + root * v) % p == 0 for u, v in dictionary)

    candidates = set()
    for difference in sorted(dictionary):
        if difference < (0, 0):
            continue
        stats["normal affine prices"] += 1
        if label is not None:
            if label == 0 and difference == (0, 0):
                sums = [tuple(2 * c for c in u) for u in shortest]
            else:
                offset = add_scaled(difference, 2, (label, 0))
                sums = translated_cvp(offset, tuple(2 * c for c in first),
                                      tuple(2 * c for c in second))
        elif difference == (0, 0):
            # Exclude the all-zero physical word. Then x=y is a Gaussian unit.
            sums = [(2, 0), (-2, 0), (0, 2), (0, -2)]
        else:
            sums = product(*[(-1, 1) if digit % 2 else (0,) for digit in difference])
        for total in sums:
            x = tuple((s - d) // 2 for s, d in zip(total, difference))
            y = tuple((s + d) // 2 for s, d in zip(total, difference))
            candidates.add((x, y))
            candidates.add((y, x))
    if label in (None, 0):
        for point in shortest:
            candidates.add((point, tuple(-c for c in point)))
    stats["dictionary size"] = len(dictionary)
    stats["exception vectors"] = len(shortest)
    stats["physical candidates"] = len(candidates)

    def price(word):
        x, y = word
        d = add_scaled(x, -1, y)
        assert any(x + y) and (d[0] + root * d[1]) % p == 0
        assert label is None or (x[0] + root * x[1]) % p == label
        return weight * norm(add_scaled(x, 1, y)) + norm(d)

    prices = {word: price(word) for word in candidates}
    best = min(prices.values())
    state = sorted(word for word, value in prices.items() if value == best)
    ranks = {word: r for r, word in enumerate(state)}
    assert all(state[ranks[word]] == word and ranks[state[r]] == r
               for r, word in enumerate(state))
    return best, state, stats


def brute_audit(p, root, weight):
    # The diagonal test x=y=1 gives a cap of 4*weight.
    # Price by independent enumeration of the physical sum and difference.
    best = 4 * weight
    winners = set()
    radius = isqrt(best)
    for d in product(range(-radius, radius + 1), repeat=2):
        if (d[0] + root * d[1]) % p or norm(d) > best:
            continue
        for s in product(range(-2, 3), repeat=2):
            if any((u - v) % 2 for u, v in zip(s, d)) or not any(s + d):
                continue
            value = weight * norm(s) + norm(d)
            if value <= best:
                x = tuple((u - v) // 2 for u, v in zip(s, d))
                y = tuple((u + v) // 2 for u, v in zip(s, d))
                if value < best:
                    best = value
                    winners.clear()
                winners.add((x, y))
    return best, sorted(winners)


def audit_every_label(p, root, weight):
    seeds = {}
    for x in product(range(-p, p + 1), repeat=2):
        if any(x):
            residue = (x[0] + root * x[1]) % p
            seeds[residue] = min(norm(x), seeds.get(residue, norm(x)))
    assert len(seeds) == p
    cap = 4 * weight * max(seeds.values())
    half_cap = cap * (weight + 1) // (4 * weight)
    radius = isqrt(half_cap)
    by_label = [[] for _ in range(p)]
    for x in product(range(-radius, radius + 1), repeat=2):
        if norm(x) <= half_cap:
            by_label[(x[0] + root * x[1]) % p].append(x)
    for label, points in enumerate(by_label):
        best = cap
        winners = []
        for x, y in product(points, repeat=2):
            if not any(x + y):
                continue
            value = weight * norm(add_scaled(x, 1, y)) + norm(add_scaled(x, -1, y))
            if value < best:
                winners.clear()
                best = value
            if value == best:
                winners.append((x, y))
        priced, state, _ = exchange_state(p, root, weight, label)
        assert (priced, state) == (best, sorted(winners))
    return p


def main():
    small_checks = 0
    for p, root in [(5, 2), (13, 5), (17, 4), (29, 12), (37, 6), (41, 9)]:
        for weight in [1, p // 4, p // 2, p, 5 * p]:
            best, state, _ = exchange_state(p, root, weight)
            assert (best, state) == brute_audit(p, root, weight)
            small_checks += 1
    print("Independent small full-shell checks:", small_checks)
    label_checks = sum(audit_every_label(p, root, weight)
                       for p, root in [(5, 2), (13, 5), (17, 4)]
                       for weight in [1, p // 2])
    print("Independent conditional-label checks:", label_checks)
    p = 2**255 - 19
    root = pow(2, (p - 1) // 4, p)
    best, state, stats = exchange_state(p, root, p)
    # Independent analytic bound. Every nonzero kernel difference has
    # Gaussian norm >= p; for a zero sum the difference lies in 2A.
    assert best == 2 * p and len(state) == 8
    for x, y in state:
        assert norm(add_scaled(x, 1, y)) == 1
        assert norm(add_scaled(x, -1, y)) == p
    print("Large-prime bits:", p.bit_length())
    print("Input incumbent:", 4 * p)
    print("Certified minimum:", best)
    print("Preparable distinct physical words:", len(state))
    print("First word in rank order:", state[0])
    print("Exact operation counts:", dict(stats))


if __name__ == "__main__":
    main()
