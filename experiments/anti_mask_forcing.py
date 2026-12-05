"""Exact tests for anti-square sign obstructions and dual energy forcing."""

from itertools import combinations, product
from math import isqrt

from flint import fmpq_mat, fmpz_mat
from sympy import Matrix, eye


def words_through(n, cap):
    if n == 0:
        yield ()
        return
    for value in range(-isqrt(cap), isqrt(cap) + 1):
        for tail in words_through(n - 1, cap - value * value):
            yield (value,) + tail


def energy(word):
    return sum(value * value for value in word)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def rotate(word):
    return (-word[-1],) + tuple(word[:-1])


def orbit(word):
    for _ in range(len(word)):
        yield word
        word = rotate(word)


def gauss_anti(word):
    """Exact Gaussian coefficient encoding of the rational anti-square."""
    m = len(word) // 2
    return [
        v
        for i in range(m)
        for j in range(i, m)
        for v in (word[i] * word[j] - word[i + m] * word[j + m],
                  word[i] * word[j + m] + word[i + m] * word[j])
    ]


def sign_control(word):
    support = tuple(i for i, x in enumerate(word) if x)
    magnitudes = tuple(abs(x) for x in word)
    n = len(word)
    distances = {min(j - i, n - j + i) for i, j in combinations(support, 2)}
    expected = n // 2 * (1 + len(distances))
    observed = []
    parity = sum(word[i] < 0 for i in support) % 2
    for use_mask in (False, True):
        rows = []
        for sign in product((-1, 1), repeat=len(support)):
            if use_mask and sum(s == -1 for s in sign) % 2 != parity:
                continue
            trial = list(magnitudes)
            for i, value in zip(support, sign):
                trial[i] *= value
            rows.extend(gauss_anti(rotated) for rotated in orbit(tuple(trial)))
        got = fmpq_mat(rows).rank()
        assert got == expected
        observed.append(got)
    print(f"physical magnitude chart support={len(support)} distances={sorted(distances)} "
          f"unmasked_anti_rank={observed[0]} parity_masked_rank={observed[1]}")


def test_input(n, prime, root, test_sign_chart=False):
    h = tuple(pow(root, j, prime) for j in range(n))
    primal = [[prime] + [0] * (n - 1)] + [
        [-h[i]] + [int(j == i) for j in range(1, n)] for i in range(1, n)
    ]
    cap = min(energy(tuple(map(int, row))) for row in fmpz_mat(primal).lll().tolist())
    dual_basis = [list(h)] + [
        [prime * int(j == i) for j in range(n)] for i in range(1, n)
    ]
    row = tuple(map(int, fmpz_mat(dual_basis).lll().tolist()[0]))
    assert all((row[j] - row[0] * h[j]) % prime == 0 for j in range(n))
    a = energy(row)
    row_orbit = tuple(orbit(row))
    bounds = [cap * (a + abs(dot(row, row_orbit[d]))) for d in range(1, n // 2 + 1)]
    missing = [d for d, left in enumerate(bounds, start=1) if left < 2 * prime**2]

    transform_num = Matrix(n, n, lambda i, j: row_orbit[i][j])
    squared = transform_num.T * transform_num
    integrality_cap = 1
    while True:
        candidate = integrality_cap * prime**2 * eye(n) - cap * squared
        if all(candidate[:i, :i].det() > 0 for i in range(1, n + 1)):
            break
        integrality_cap += 1
    inverse = prime * transform_num.inv()
    exact_words = set()
    attainable_lags = set()
    scans = 0
    for reading in words_through(n, integrality_cap - 1):
        scans += 1
        if not any(reading):
            continue
        word = tuple(inverse * Matrix(reading))
        if any(x.q != 1 for x in word) or energy(word) > cap:
            continue
        word = tuple(map(int, word))
        if dot(word, h) % prime:
            continue
        exact_words.add(word)
        active = [j for j, x in enumerate(reading) if x]
        for i, j in combinations(active, 2):
            attainable_lags.add(min(j - i, n - j + i))
    assert exact_words
    all_missing = sorted(set(range(1, n // 2 + 1)) - attainable_lags)
    assert set(missing) <= set(all_missing)
    if n == 8:
        audited = {word for word in words_through(n, cap) if any(word) and dot(word, h) % prime == 0}
        assert exact_words == audited
    best = min(map(energy, exact_words))
    print(f"p={prime} cap={cap} exact_minimum={best} proved_pair_lags={missing} "
          f"reading_energy_cap={integrality_cap - 1} reading_trials={scans} "
          f"verified_missing_lags={all_missing} native_chart_words={len(exact_words)}")
    print(f"input dual row numerator={row}, last_pair_bounds_numerators={bounds}, denominator={prime**2}")
    if test_sign_chart:
        sign_control(min(word for word in exact_words if energy(word) == best))


if __name__ == "__main__":
    test_input(8, 881, 767, test_sign_chart=True)
    test_input(8, 337, 191)
    test_input(8, 113, 35)
