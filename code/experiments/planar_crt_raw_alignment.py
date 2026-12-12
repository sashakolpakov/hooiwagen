"""Acquire centered native weights that fit an auxiliary reading on written sites."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, lcm

from congruence_dither_anchors import SplitBall, ball, dot, energy, native_rows
from flint import fmpz_mat


def centered(value, modulus):
    return (value + modulus // 2) % modulus - modulus // 2


def gauss(slope, modulus):
    first, second = (1, centered(slope, modulus)), (0, modulus)
    while True:
        if energy(first) > energy(second):
            first, second = second, first
        size = energy(first)
        quotient = (2 * dot(first, second) + size) // (2 * size)
        if quotient == 0 or 2 * abs(dot(first, second)) <= size:
            return first, second
        second = tuple(x - quotient * y for x, y in zip(second, first))


@cache
def pair_box(p, q, first_slope, second_slope):
    determinant = p * q
    slope = first_slope + p * ((second_slope - first_slope) * pow(p, -1, q) % q)
    first, second = gauss(slope, determinant)
    square = energy(first)
    cap = (p - 1) // 2
    if square > p * p:
        return "finite", ()
    if determinant**2 > p * p * square:
        stride = abs(first[0])
        limit = stride * (cap // max(map(abs, first)))
        return "line", (stride, limit)

    pairs = []
    projection_radius = isqrt(p * p * square)
    cross = dot(first, second)
    for j in range(-(projection_radius // determinant), projection_radius // determinant + 1):
        low = -((projection_radius + j * cross) // square)
        high = (projection_radius - j * cross) // square
        for i in range(low, high + 1):
            x, y = (i * u + j * v for u, v in zip(first, second))
            if 0 < x <= cap and abs(y) <= cap and gcd(x, q) == 1:
                pairs.append(x)
    assert len(pairs) <= 9 * (1 + p // q) and len(set(pairs)) == len(pairs)
    return "finite", tuple(sorted(pairs))


def profile_at_sites(p, omega, q, beta, sites, work):
    pivot = sites[0]
    models = [pair_box(p, q, pow(omega, j - pivot, p), pow(beta, j - pivot, q)) for j in sites[1:]]
    finite = [values for kind, values in models if kind == "finite"]
    if finite:
        candidates = min(finite, key=len)
    else:
        step = lcm(*(stride for _, (stride, _) in models))
        limit = min((limit for _, (_, limit) in models), default=(p - 1) // 2)
        candidates = (step,) if 0 < step <= limit and gcd(step, q) == 1 else ()
        work["line_charts"] += 1

    for x in candidates:
        work["pivot_tests"] += 1
        if all((centered(x * pow(omega, j - pivot, p), p) - x * pow(beta, j - pivot, q)) % q == 0
               for j in sites[1:]):
            multiplier = x * pow(omega, -pivot, p) % p
            scale = x * pow(beta, -pivot, q) % q
            return multiplier, scale
    return None


def canonical_shape(sites, n):
    return min(tuple(sorted((j + t) % n for j in sites)) for t in range(n))


def acquire_bank(n, p, omega, q, alpha, exceptions, work):
    for sites in combinations(range(n), n - exceptions):
        if sites != canonical_shape(sites, n):
            continue
        for power in range(1, 2 * n, 2):
            beta = pow(alpha, power, q)
            work["charts"] += 1
            models = []
            for e in (1, 5, -3):
                result = profile_at_sites(p, omega, q, pow(beta, e, q), sites, work)
                if result is None:
                    break
                models.append(result)
            if len(models) == 3:
                return sites, beta, tuple(models)
    return None


def lag_anchor(p, omega, q, beta, multiplier, sites, lag):
    starts = [j for j in sites if j + lag in sites][:3]
    assert len(starts) == 3
    a, b = pow(omega, lag, p), pow(beta, lag, q)
    slope = a + p * ((b - a) * pow(p, -1, q) % q)
    first, second = gauss(slope, p * q)
    determinant = first[0] * second[1] - first[1] * second[0]
    assert determinant**2 <= p * p * energy(first)
    coordinates = []
    for j in starts:
        x, y = (centered(multiplier * pow(omega, k, p), p) for k in (j, j + lag))
        u = (x * second[1] - y * second[0]) // determinant
        v = (y * first[0] - x * first[1]) // determinant
        assert tuple(u * a + v * b for a, b in zip(first, second)) == (x, y)
        coordinates.append((u, v))
    relation = []
    for offset in range(3):
        u, v = coordinates[(offset + 1) % 3]
        a, b = coordinates[(offset + 2) % 3]
        relation.append(u * b - v * a)
    if not any(relation):
        row = next(row for row in zip(*coordinates) if any(row))
        first = next(j for j, entry in enumerate(row) if entry)
        second = (first + 1) % 3
        relation[first], relation[second] = row[second], -row[first]
    content = gcd(*relation)
    result = tuple((j, value // content) for j, value in zip(starts, relation) if value)
    assert sum(value * pow(omega, j, p) for j, value in result) % p == 0
    return result


def physical_fibers(rows, cap, p, work):
    n = len(rows[0])
    r = len(rows)
    for sites in combinations(range(n), r):
        matrix = fmpz_mat([[row[j] for j in sites] for row in rows])
        determinant = abs(int(matrix.det()))
        if determinant:
            break
    else:
        raise AssertionError("dependent raw rows on the fixture")
    inverse = [[int(value * determinant) for value in row] for row in matrix.inv().tolist()]
    remainder = tuple(j for j in range(n) if j not in sites)
    projected = [[sum(a * row[j] for a, row in zip(weight, rows)) for j in remainder] for weight in inverse]

    raw = defaultdict(list)
    widths = [isqrt(cap * energy(row)) // p for row in rows]
    for carries in product(*(range(-width, width + 1) for width in widths)):
        values = tuple(p * dot(weight, carries) for weight in inverse)
        raw[tuple(value % determinant for value in values)].append((carries, values))
        work["carry_tuples"] += 1
    for grade, tail in ball(len(remainder), cap):
        work["free_tails"] += 1
        contribution = tuple(dot(weight, tail) for weight in projected)
        key = tuple(v % determinant for v in contribution)
        for carries, values in raw.get(key, ()):
            word = [0] * n
            for j, u, v in zip(sites, values, contribution):
                word[j] = (u - v) // determinant
            if 0 < grade + energy(word) <= cap:
                for j, value in zip(remainder, tail):
                    word[j] = value
                assert tuple(dot(row, word) for row in rows) == tuple(p * c for c in carries)
                yield tuple(word), carries


def test_boxes():
    for p in (17, 41, 113):
        for q in (3, 7, 19, 43):
            for a in (0, 1, 2, p - 1):
                for b in (0, 1, 2, q - 1):
                    kind, data = pair_box(p, q, a, b)
                    if kind == "line":
                        step, limit = data
                        got = {x for x in range(step, limit + 1, step) if gcd(x, q) == 1} if step else set()
                    else:
                        got = set(data)
                    want = {x for x in range(1, (p + 1) // 2)
                            if gcd(x, q) == 1 and (centered(a * x, p) - b * x) % q == 0}
                    assert got == want, (p, q, a, b, got, want)


def main():
    test_boxes()
    # A genuine one-line chart, with every CRT lattice too thin in its second direction.
    work = Counter()
    assert profile_at_sites(193, 3, 17, 3, (0, 1, 2), work) == (1, 1)
    assert work == {"line_charts": 1, "pivot_tests": 1}

    n, p, omega, ell, alpha = 8, 16369, 172, 17, 3
    assert pow(omega, n, p) == p - 1 and pow(alpha, n, ell) == ell - 1
    work = Counter()
    chosen = acquire_bank(n, p, omega, ell, alpha, 3, work)
    assert chosen is not None
    sites, beta, models = chosen
    exceptions = tuple(j for j in range(n) if j not in sites)
    rows = [tuple(centered(t * pow(omega, j, p), p) for j in range(n)) for t, _ in models]
    weights = [pow(omega, j, p) for j in range(n)]
    cap = min(map(energy, native_rows(p, weights)))
    result = {}
    for word, carries in physical_fibers(rows, cap, p, work):
        assert dot(weights, word) % p == 0
        triple = []
        for row, carry, (_, scale), e in zip(rows, carries, models, (1, 5, -3)):
            profile = [pow(beta, e * j, ell) for j in range(n)]
            residual = [w - scale * v for w, v in zip(row, profile)]
            assert all(residual[j] % ell == 0 for j in sites)
            local = ((p * carry - sum(residual[j] * word[j] for j in exceptions)) * pow(scale, -1, ell)) % ell
            assert local == dot(profile, word) % ell
            triple.append(local)
        a, b, c = triple
        result[word] = (a * a % ell, b * c % ell)
    truth = {word for word in SplitBall(p, weights, cap).fiber(0, cap) if any(word)}
    assert set(result) == truth and cap == min(map(energy, result)) == 16 and len(truth) == 16
    anchor = lag_anchor(p, omega, ell, pow(beta, -3, ell), models[-1][0], sites, 1)
    assert anchor == ((0, -6), (1, 7), (2, -10)) and sum(value**2 for _, value in anchor) == 185
    print(f"n={n} p={p} omega={omega} auxiliary={ell} beta={beta}, good sites={sites}, raw lifts={models}")
    print(f"work={dict(work)}; exactly {len(result)} native first-shell words and verified local pairs")
    print(f"separate three-site native anchor from a finite lag: {anchor}, energy 185")


if __name__ == "__main__":
    main()
