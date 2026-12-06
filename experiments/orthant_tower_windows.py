"""Exhaustive checks of the crossing-site orthant cover and its unary transfers."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import isqrt


def energy(word):
    return sum(d * d for d in word)


def signs_at(dimension, pivot, sign):
    left = tuple(-1 if i < pivot else 1 for i in range(dimension))
    right = tuple(-s for s in left)
    return (left[:pivot] + (sign,) + left[pivot + 1 :],
            right[:pivot] + (sign,) + right[pivot + 1 :])


def find_split(word):
    """Use the proof word only in the cover audit. The native solver scans charts."""
    budget = energy(word)
    assert budget > 0
    cap = (budget + 1) // 2
    before = sum(x * x for x in word if x > 0)
    for i, digit in enumerate(word):
        square = digit * digit
        left_cost = before - (square if digit > 0 else 0)
        right_cost = budget - square - left_cost
        if digit and max(left_cost, right_cost) <= cap:
            sign = 1 if digit > 0 else -1
            ls, rs = signs_at(len(word), i, sign)
            d = abs(digit)
            k = max(0, d - isqrt(cap - right_cost))
            assert k <= isqrt(cap - left_cost)
            left = tuple(sign * k if j == i else
                         (x if x * ls[j] > 0 else 0) for j, x in enumerate(word))
            right = tuple(x - y for x, y in zip(word, left))
            assert all(x * s >= 0 for x, s in zip(right, rs))
            assert max(energy(left), energy(right)) <= cap
            assert all(j == i or x * y == 0 for j, (x, y) in enumerate(zip(left, right)))
            return i, left, right
        before = left_cost + (square if digit < 0 else 0)
    raise AssertionError("no balanced crossing")


def exact_words(alphabets, total):
    def visit(i, remaining, prefix):
        if i == len(alphabets):
            if remaining == 0:
                yield prefix
            return
        for digit in alphabets[i]:
            if digit * digit <= remaining:
                yield from visit(i + 1, remaining - digit * digit, prefix + (digit,))
    yield from visit(0, total, ())


def features(key, reading, prime):
    return tuple(scale * power % prime
                 for scale in (1, reading) for power in (1, key, key * key))


class RowBasis:
    def __init__(self, prime):
        self.prime = prime
        self.rows = {}

    def add(self, vector):
        p = self.prime
        v = list(vector)
        for pivot, row in sorted(self.rows.items()):
            if v[pivot]:
                scale = v[pivot]
                v = [(x - scale * y) % p for x, y in zip(v, row)]
        for j, value in enumerate(v):
            if value:
                inv = pow(value, -1, p)
                self.rows[j] = tuple(x * inv % p for x in v)
                return True
        return False


def check_transfer(alphabets, weights, budget, prime, words):
    """Check span of (1,x,x²,U,xU,x²U) using a nonlinear additive digit mark."""
    records = {0: [(0, 0)]}
    for i, (digits, coefficient) in enumerate(zip(alphabets, weights)):
        bases = defaultdict(lambda: RowBasis(prime))
        next_records = defaultdict(list)
        for used, points in records.items():
            for digit in digits:
                grade = used + digit * digit
                if grade > budget:
                    continue
                for key, reading in points:
                    x = (key + coefficient * digit) % prime
                    u = (reading + (i + 1) * digit * digit) % prime
                    if bases[grade].add(features(x, u, prime)):
                        next_records[grade].append((x, u))
        records = next_records
    basis = RowBasis(prime)
    for x, u in records.get(budget, []):
        assert basis.add(features(x, u, prime))
    for word in words:
        x = sum(a * v for a, v in zip(weights, word)) % prime
        u = sum((i + 1) * v * v for i, v in enumerate(word)) % prime
        assert not basis.add(features(x, u, prime))
    return len(basis.rows)


def native_replay(n, p, omega):
    assert pow(omega, n, p) == p - 1
    weights = tuple(pow(omega, i, p) for i in range(n))
    stats = Counter()

    def syndrome(word):
        return sum(a * d for a, d in zip(weights, word)) % p

    @cache
    def child(signs, pivot, pinned, grade):
        limit = isqrt(grade)
        alphabets = tuple((pinned,) if i == pivot else tuple(s * a for a in range(limit + 1))
                          for i, s in enumerate(signs))
        words = list(exact_words(alphabets, grade))
        if n <= 8:
            rank = check_transfer(alphabets, weights, grade, p, words)
            stats["transfer_checks"] += 1
            stats["max_feature_rank"] = max(stats["max_feature_rank"], rank)
        fibers = defaultdict(list)
        for word in words:
            fibers[syndrome(word)].append(word)
        if fibers:
            stats["max_fiber"] = max(stats["max_fiber"], max(map(len, fibers.values())))
        stats["child_words"] += len(words)
        return fibers

    for budget in range(1, 2 * n + 1):
        cap = (budget + 1) // 2
        found = set()
        for pivot in range(n):
            for sigma in (-1, 1):
                ls, rs = signs_at(n, pivot, sigma)
                for d in range(1, isqrt(budget) + 1):
                    for a in range(d + 1):
                        b = d - a
                        for el in range(a * a, cap + 1):
                            er = budget - 2 * a * b - el
                            if not b * b <= er <= cap:
                                continue
                            stats["chart_grades"] += 1
                            left = child(ls, pivot, sigma * a, el)
                            right = child(rs, pivot, sigma * b, er)
                            in_chart = set()
                            for r, us in left.items():
                                for v in right.get(-r % p, []):
                                    for u in us:
                                        word = tuple(x + y for x, y in zip(u, v))
                                        assert syndrome(word) == 0 and energy(word) == budget
                                        assert all(i == pivot or x * y == 0
                                                   for i, (x, y) in enumerate(zip(u, v)))
                                        assert word not in in_chart
                                        in_chart.add(word)
                            stats["matched_pairs"] += len(in_chart)
                            found.update(in_chart)
        ordinary = tuple(range(-isqrt(budget), isqrt(budget) + 1))
        brute = {w for w in exact_words((ordinary,) * n, budget) if syndrome(w) == 0}
        assert brute == found
        if found:
            assert stats["max_fiber"] <= 2 * n + 1
            print(f"n={n} p={p} omega={omega} minimum={budget} "
                  f"words={len(found)} stats={dict(stats)}")
            return budget, len(found)
    raise AssertionError("fixture cap missed its minimum")


def cover_audit():
    count = split_pivots = 0
    for n, limit in ((1, 50), (2, 10), (3, 5), (4, 3), (5, 2)):
        for word in product(range(-limit, limit + 1), repeat=n):
            if any(word):
                i, left, right = find_split(word)
                count += 1
                split_pivots += bool(left[i] and right[i])
    print(f"cover_words={count} genuinely_split_pivots={split_pivots}")


if __name__ == "__main__":
    cover_audit()
    assert native_replay(4, 17, 2) == (5, 8)
    assert native_replay(8, 337, 191) == (6, 16)
