"""Exact degree-one replay on the unary 128-dimensional cubic Gram.

Requires python-flint. Run with no arguments. The proposed ceiling is checked
by two exact definiteness tests. Linear-witness elimination and every binary
interval decision use the generic implementation's ordering and sign rule.
"""

from math import gcd, isqrt, lcm

from flint import fmpz_mat

from verify import HERE, read_basis


def first_nonpositive(matrix):
    upper = [row[:] for row in matrix]
    previous = 1
    for i, pivot_row in enumerate(upper):
        pivot = pivot_row[i]
        if pivot <= 0:
            return i, pivot
        for j in range(i + 1, len(upper)):
            row = upper[j]
            for k in range(j, len(upper)):
                value, rem = divmod(pivot * row[k] - pivot_row[j] * pivot_row[k], previous)
                assert rem == 0
                row[k] = value
        previous = pivot
    return len(upper), 0


def pencil(gram, radius, threshold):
    n = gram.nrows()
    diagonal = [int(gram[i, i]) for i in range(n)]
    trace = sum(diagonal)
    s3 = radius * (radius + 1)
    rows = [[10 * s3 * int(gram[i, j]) for j in range(n)] for i in range(n)]
    for i, row in enumerate(rows):
        row[i] += 5 * s3 * trace - (6 * s3 + 3) * diagonal[i] - 15 * threshold
    return rows


def threshold_witness(gram, radius, ceiling):
    n = gram.nrows()
    assert first_nonpositive(pencil(gram, radius, ceiling - 1))[0] == n
    rows = pencil(gram, radius, ceiling)
    k, pivot = first_nonpositive(rows)
    assert 0 < k < n and pivot < 0
    # The leading k pivots were positive. This solve is the back substitution
    # with free coordinate k set to one in the generic routine.
    leading = fmpz_mat([row[:k] for row in rows[:k]])
    previous = leading.solve(fmpz_mat([[-row[k]] for row in rows[:k]]))
    denominator = lcm(*(int(previous[i, 0].q) for i in range(k)))
    c = [int(previous[i, 0] * denominator) for i in range(k)] + [denominator]
    c += [0] * (n - len(c))
    common = gcd(*c)
    c = [x // common for x in c]
    assert sum(c[i] * rows[i][j] * c[j] for i in range(n) for j in range(n)) < 0
    return c, k


def signed_mean(gram, diagonal, c, threshold, lows, highs):
    # Independent slot laws are symmetric about possibly half-integral means.
    # M=2*mean, V=12*variance, fourth cumulant=-V*(V+2)/120.
    means = [a + b for a, b in zip(lows, highs)]
    variances = [(b - a + 1) ** 2 - 1 for a, b in zip(lows, highs)]
    n = len(c)
    a = sum(x * y for x, y in zip(c, means))
    energy_variance_term = sum(diagonal[i] * variances[i] for i in range(n))
    amplitude_variance = sum(c[i] ** 2 * variances[i] for i in range(n))
    mass = 3 * a * a + amplitude_variance
    mean = fmpz_mat(n, 1, means)
    weighted = fmpz_mat(n, 1, [variances[i] * c[i] for i in range(n)])
    gram_mean, gram_weighted = gram * mean, gram * weighted
    q = int((mean.transpose() * gram_mean)[0, 0])
    cross = int((mean.transpose() * gram_weighted)[0, 0])
    correction = int((weighted.transpose() * gram_weighted)[0, 0])
    cumulant = sum(diagonal[i] * c[i] ** 2 * variances[i] * (variances[i] + 2)
                   for i in range(n))
    loss = (5 * (3 * q + energy_variance_term - 12 * threshold) * mass
            + 60 * a * cross + 10 * correction - 6 * cumulant)
    # The returned numbers are 12 E[p²] and 720 E[(q-threshold)p²].
    return mass, loss


def run(gram, ceiling):
    n = gram.nrows()
    diagonal = [int(gram[i, i]) for i in range(n)]
    incumbent = min(diagonal)
    inverse = gram.inv()
    bound = max(incumbent * inverse[i, i] for i in range(n))
    radius = isqrt(int(bound.p) // int(bound.q))
    c, k = threshold_witness(gram, radius, ceiling)
    lows, highs = [-radius] * n, [radius] * n
    assert signed_mean(gram, diagonal, c, ceiling, lows, highs)[1] < 0
    splits = 0
    for i in range(n):
        while lows[i] < highs[i]:
            mid = (lows[i] + highs[i]) // 2
            old_high = highs[i]
            highs[i] = mid
            mass, loss = signed_mean(gram, diagonal, c, ceiling, lows, highs)
            if mass == 0 or loss >= 0:
                lows[i], highs[i] = mid + 1, old_high
            splits += 1
    assert signed_mean(gram, diagonal, c, ceiling, lows, highs)[1] < 0
    return lows, radius, k, splits


def main():
    basis = fmpz_mat(read_basis(HERE / "cube128.txt.gz"))
    gram = basis * basis.transpose()
    ceiling = 142380554130059
    word, radius, pivot, splits = run(gram, ceiling)
    column = fmpz_mat(len(word), 1, word)
    physical = basis.transpose() * column
    energy = int((physical.transpose() * physical)[0, 0])
    assert energy == int((column.transpose() * gram * column)[0, 0])
    assert (radius, pivot, splits) == (102889, 127, 2304)
    assert (energy, gcd(*word)) == (140837598026727, 1)
    best = min(energy, min(int(gram[i, i]) for i in range(len(word))))
    assert best == 163
    print(f"n=128; radius={radius}; Ritz floor={ceiling - 1}; ceiling={ceiling}")
    print(f"first negative pivot (zero-based)={pivot}; binary splits={splits}")
    print(f"raw and primitive energy={energy}; retained={best}; native minimum=1")


if __name__ == "__main__":
    main()
