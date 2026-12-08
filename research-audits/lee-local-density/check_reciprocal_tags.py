"""Exact finite checks of tag exclusion and the independent-set lag layout."""

from collections import Counter
from itertools import combinations, product
from math import isqrt


class QuadraticField:
    """Elements a+bi are stored as a+p*b, with i^2=-1 and p=3 mod 4."""

    def __init__(self, prime):
        assert prime % 4 == 3
        assert all(prime % t for t in range(2, isqrt(prime) + 1))
        self.p = prime

    def times(self, x, y):
        p = self.p
        a, b, c, d = x % p, x // p, y % p, y // p
        return (a * c - b * d) % p + p * ((a * d + b * c) % p)

    def plus(self, x, y):
        p = self.p
        return (x % p + y % p) % p + p * ((x // p + y // p) % p)

    def power(self, x, exponent):
        y = 1
        while exponent:
            if exponent & 1:
                y = self.times(y, x)
            x = self.times(x, x)
            exponent //= 2
        return y

    def root(self, n):
        assert (self.p + 1) % (2 * n) == 0
        for u in range(self.p):
            w = self.power(u + self.p, (self.p**2 - 1) // (2 * n))
            if self.power(w, n) == self.p - 1:
                return w
        raise AssertionError("missing root")


def tag_check():
    n, d, p, k = 16, 8, 31, 3
    field = QuadraticField(p)
    root = field.root(n)
    zero = (0,) * k
    columns = {
        (j, sign): tuple(field.times(sign % p, field.power(root, j * (2 * h + 1)))
                         for h in range(k))
        for j in range(n) for sign in (-1, 1)
    }

    def add(x, y):
        return tuple(field.plus(u, v) for u, v in zip(x, y))

    local = [[columns[j, sign] for j in (i, i+d) for sign in (-1, 1)]
             for i in range(d)]
    floors = Counter([zero])
    for choices in local:
        updated = Counter()
        for s, count in floors.items():
            for choice in choices:
                updated[add(s, choice)] += count
        floors = updated
    assert sum(floors.values()) == 4**8

    # All even-block words of squared coefficient cost at most d-a=5.
    short = [zero]
    short.extend(add(col, col) for col in columns.values())
    pairs = [[add(columns[i, u], columns[i+d, v])
              for u, v in product((-1, 1), repeat=2)] for i in range(d)]
    short.extend(x for bucket in pairs for x in bucket)
    for first, second in combinations(pairs, 2):
        short.extend(add(u, v) for u in first for v in second)
    assert len(set(short)) == len(short) == 513

    inverses = [0] + [field.power(u, p*p-2) for u in range(1, p*p)]
    bad = set()
    tag_count = 0
    for i, j in combinations(range(n), 2):
        for u, v in product((-1, 1), repeat=2):
            y = add(columns[i, u], columns[j, v])
            assert all(y)
            inv = tuple(inverses[z] for z in y)
            for x in short:
                bad.add(tuple(field.times(a, b) for a, b in zip(x, inv)))
            tag_count += 1
    rejected = set(floors) & bad
    largest_good = max(v for key, v in floors.items() if key not in bad)
    print(f"tag n={n} d={d} p={p} root={root}: short x={len(short)}, "
          f"even tags={tag_count}, bad labels={len(bad)}/{p**(2*k)}")
    print(f"floor words={sum(floors.values())}, labels={len(floors)}, "
          f"rejected floor labels={len(rejected)}, rejected floor words="
          f"{sum(floors[z] for z in rejected)}, max accepted multiplicity={largest_good}")


def lag_check():
    n, d, count = 2**18, 16, 3
    p = 2 * n - 1
    field = QuadraticField(p)
    root = field.root(n)
    edges = {(1, 2), (2, 3)}
    places = [(j + 1) // 2 + d * (j + 4 * count * j*j)
              for j in range(1, 2 * count + 1)]
    all_lags = [v - u for u, v in combinations(places, 2)]
    assert len(set(all_lags)) == len(all_lags)
    max_lag = max(all_lags)
    lags = {places[2*j-1] - places[2*i-1] for i, j in edges}
    filler = {}
    next_start = places[-1] + max_lag + 1
    width = n // (8*d)
    for j in (0, *range(count+1, d)):
        start = next_start + (j - next_start) % d
        filler[j] = range(start, next_start + width, d)
        next_start += width + max_lag + 1
    assert max(f[-1] for f in filler.values()) < n // 2
    assert all(len(f) >= n // (8*d*d) - 1 for f in filler.values())

    def shift(word, lag):
        out = {}
        for pos, coeff in word.items():
            quo, rem = divmod(pos + lag, n)
            out[rem] = coeff if quo % 2 == 0 else -coeff
        return out

    trials = 0
    scores = []
    for assignment in product((0, 1), repeat=count):
        truth = {i+1 for i, bit in enumerate(assignment) if bit}
        expected = -len(truth) + 2 * sum({i, j} <= truth for i, j in edges)
        scores.append(expected)
        for which in (0, -1):
            word = {places[2*i + bit]: 1 for i, bit in enumerate(assignment)}
            word.update({choices[which]: 1 for choices in filler.values()})
            assert {site % d for site in word} == set(range(d))
            value = -sum(word.get(places[2*i+1], 0) for i in range(count))
            for lag in lags:
                value += 2 * sum(word.get(site, 0) * c
                                 for site, c in shift(word, lag).items())
            assert value == expected
            # A common shift may wrap different entries with different signs.
            turned = shift(word, n - places[2])
            assert shift(turned, -(n - places[2])) == word
            for lag in lags:
                before = sum(word.get(z, 0)*c for z, c in shift(word, lag).items())
                after = sum(turned.get(z, 0)*c for z, c in shift(turned, lag).items())
                assert before == after
            trials += 1
    assert min(scores) == -2
    print(f"layout n={n} d={d} p={p} root={root}: payload={places}, "
          f"unique lags={len(all_lags)}, edge lags={sorted(lags)}, "
          f"filler choices={sorted({len(fs) for fs in filler.values()})}, "
          f"last site={max(fs[-1] for fs in filler.values())}, "
          f"score checks={trials}, minimum score={min(scores)}")


if __name__ == "__main__":
    tag_check()
    lag_check()
