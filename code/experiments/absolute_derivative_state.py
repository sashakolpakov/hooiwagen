"""Check the input derivative-key distribution on two dense rank-one examples."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb

from absolute_affine_tower import Place, multiply, norm


def monomial(n, exponent):
    power = exponent % (2 * n)
    coeff = [0] * n
    coeff[power % n] = 1 if power < n else -1
    return tuple(coeff)


def subtract(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def determinant(matrix):
    a = [row[:] for row in matrix]
    previous = 1
    for k in range(len(a) - 1):
        pivot = a[k][k]
        assert pivot > 0  # Gram matrix
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                num = pivot * a[i][j] - a[i][k] * a[k][j]
                assert num % previous == 0
                a[i][j] = num // previous
        previous = pivot
    return a[-1][-1]


def run(n, true_lag, b):
    d = n // 2
    one = monomial(n, 0)
    diff = subtract(one, monomial(n, true_lag))
    cols = [multiply(diff, monomial(n, i)) for i in range(n)]
    gram = [
        [
            int(i == j) + b * sum(x * y for x, y in zip(cols[i], cols[j], strict=True))
            for j in range(n)
        ]
        for i in range(n)
    ]
    covol_squared = 2 ** (2 * (d - 1)) * determinant(gram)
    cap = 2 + 4 * b
    t = 1
    while 3 ** (n * t) * covol_squared <= (9 * cap) ** n:
        t += 1
    place = Place(n, t)

    # Tabulate the readout of the sampled y once. The lag is independently uniform.
    readings = Counter()
    for i in range(n):
        for sign in (-2, 2):
            readings[place.step(place.zero, sign, i)] += 1
    for count in range(1, 5):
        for support in combinations(range(n), count):
            for signs in product((-1, 1), repeat=count):
                reading = place.zero
                for i, sign in zip(support, signs, strict=True):
                    reading = place.step(reading, sign, i)
                readings[reading] += 1
    size = 2 * n + sum(2**k * comb(n, k) for k in range(1, 5))
    assert readings.total() == size

    # The true set enters only in this audit of the already specified distribution.
    w = tuple(
        map(sum, zip(*(monomial(n, true_lag * r) for r in range(d)), strict=True))
    )
    ground = [multiply(w, monomial(n, shift)) for shift in range(2 * n)]
    assert len(set(ground)) == len({place.label(x) for x in ground}) == 2 * n
    assert all(norm(x) == d and norm(multiply(diff, x)) == 2 for x in ground)
    lag_hits = {}
    for lag in range(1, 2 * n, 2):
        deriv = subtract(one, monomial(n, lag))
        inv_twice = tuple(
            map(sum, zip(*(monomial(n, lag * r) for r in range(n)), strict=True))
        )
        assert multiply(deriv, inv_twice) == tuple(2 * a for a in one)
        targets = {place.label(multiply(deriv, x)) for x in ground}
        assert len(targets) == 2 * n
        lag_hits[lag] = sum(readings[y] for y in targets)
    total_hits = sum(lag_hits.values())
    assert lag_hits[true_lag] >= 2 * n
    print(
        f"n={n} lag={true_lag} b={b} cap={cap} t={t} min={d + 2 * b}; "
        f"{2 * n} ground keys; {size} derivative trials, {len(readings)} distinct readings"
    )
    print(
        f"correct-lag hits {lag_hits[true_lag]}/{size}={Fraction(lag_hits[true_lag], size)}; "
        f"all-lag hits {total_hits}/{n * size}={Fraction(total_hits, n * size)}; {lag_hits}"
    )


if __name__ == "__main__":
    run(8, 3, 11)
    run(16, 5, 11)
