#!/usr/bin/env python3
"""Fit a native endpoint state from exact factored dual-torus quadrature."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import isqrt, prod

from native_full_lane_join import energy, lll_basis, matmul, transpose

COS = (1, 0, -1, 0)
SIN = (0, 1, 0, -1)
TAIL_DENOMINATOR = 64


@cache
def samples(kind, order):
    # The common tail denominators are divided out after the quadrature.
    cs = [COS, tuple(-v for v in SIN), tuple(-v for v in COS)]
    sn = [SIN, COS, tuple(-v for v in SIN)]
    if kind == "s":
        return sn[order]
    if kind == "c" or order:
        return cs[order]
    return tuple(TAIL_DENOMINATOR - 1 + v for v in COS)


@cache
def local_gram(left, a, right, b):
    return sum(x * y for x, y in zip(samples(left, a), samples(right, b)))


def derivative_terms(gram):
    n = len(gram)
    identity = (1, (0,) * n)
    terms = []
    for i in range(n):
        for j in range(i, n):
            factor = -gram[i][j] * (1 if j == i else 2)
            if factor:
                orders = [0] * n
                orders[i] += 1
                orders[j] += 1
                terms.append((factor, tuple(orders)))
    return [identity], terms


def inner(kinds_a, terms_a, kinds_b, terms_b):
    value = 0
    checked = 0
    for wa, a in terms_a:
        for wb, b in terms_b:
            checked += 1
            value += wa * wb * prod(
                local_gram(ki, ai, kj, bj)
                for ki, ai, kj, bj in zip(kinds_a, a, kinds_b, b)
            )
    return value, checked


def roots_of_unity_audit(rows, i, j, c, omega, prime):
    # Independent physical expansion, after fitting and certifying the source.
    n = len(rows)
    other = [a for a in range(n) if a not in (i, j)]
    d = TAIL_DENOMINATOR
    # Fourier amplitude equals this real integer numerator divided by i*denominator.
    denominator = 8 * (2 * d) ** len(other)
    mass = Counter()
    physical = set()
    for a, b in product((-1, 1), repeat=2):
        for rest in product((-1, 0, 1), repeat=len(other)):
            coeff = [0] * n
            coeff[i], coeff[j] = a, b
            for idx, step in zip(other, rest):
                coeff[idx] = step
            value = (c[0] * a + c[1] * b) * prod(
                1 if step else 2 * (d - 1) for step in rest
            )
            if not value:
                continue
            word = tuple(sum(s * row[l] for s, row in zip(coeff, rows)) for l in range(n))
            assert sum(v * pow(omega, l, prime) for l, v in enumerate(word)) % prime == 0
            assert word not in physical
            physical.add(word)
            mass[energy(word)] += Fraction(value * value, denominator * denominator)
    return mass, len(physical)


def cheapest_word_check(n, weights, p, cap):
    visits = count = 0
    tally = Counter()

    def visit(pos, used, residue):
        nonlocal visits, count
        visits += 1
        if pos == n:
            count += 1
            if used and residue % p == 0:
                tally[used] += 1
            return
        rad = isqrt(cap - used)
        for digit in range(-rad, rad + 1):
            visit(pos + 1, used + digit * digit, residue + digit * weights[pos])

    visit(0, 0, 0)
    return visits, count, tally


def run():
    n, p, omega = 8, 3217, 279
    weights = [pow(omega, j, p) for j in range(n)]
    inv = pow(weights[-1], -1, p)
    hnf = [[int(i == j) for j in range(n - 1)] + [(-weight * inv) % p]
           for i, weight in enumerate(weights[:-1])]
    hnf.append([0] * (n - 1) + [p])
    rows = matmul(transpose(lll_basis(matmul(hnf, transpose(hnf)))), hnf)
    gram = matmul(rows, transpose(rows))
    assert all(sum(v * w for v, w in zip(row, weights)) % p == 0 for row in rows)
    incumbent = min(energy(row) for row in rows)
    scale = 4 ** n * TAIL_DENOMINATOR ** (2 * (n - 2))
    identity, derivative = derivative_terms(gram)
    candidates, quadrature_terms = [], 0
    for i, j in combinations(range(n), 2):
        left, right = ["t"] * n, ["t"] * n
        left[i], left[j] = "s", "c"
        right[i], right[j] = "c", "s"
        mats = []
        for ta, tb in [(identity, identity), (identity, derivative), (derivative, derivative)]:
            entries = []
            for ka, kb in [(left, left), (left, right), (right, right)]:
                val, cost = inner(ka, ta, kb, tb)
                entries.append(val)
                quadrature_terms += cost
            mats.append(entries)
        # c stores twice the signed feature coefficients, including raw-feature controls.
        for c in ((2, 0), (0, 2), (1, 1), (1, -1)):
            quadratic = [c[0] ** 2 * a + 2 * c[0] * c[1] * b + c[1] ** 2 * d
                         for a, b, d in mats]
            candidates.append((i, j, c, quadratic))
    for target in range(1, incumbent + 1):
        ranked = []
        for i, j, c, (s, t, r) in candidates:
            reward = s - (r - 2 * target * t + target ** 2 * s)
            ranked.append((reward, i, j, c, s))
        best_raw = max(row[0] for row in ranked if 0 in row[3])
        reward, i, j, c, s = max(ranked, key=lambda row: row[0])
        if reward > 0:
            break
    else:
        raise AssertionError("no positive margin")
    margin, prep_norm = Fraction(reward, 4 * scale), Fraction(s, 4 * scale)
    residual = prep_norm - margin
    assert best_raw < 0
    physical_mass, modes = roots_of_unity_audit(rows, i, j, c, omega, p)
    assert sum(physical_mass.values()) == prep_norm
    assert sum(v * (e - target) ** 2 for e, v in physical_mass.items()) == residual
    assert physical_mass[target] >= margin
    safe_m = 1 << (2 * max(sum(abs(row[l]) for row in rows) for l in range(n))).bit_length()
    visits, ball_words, tally = cheapest_word_check(n, weights, p, target)
    assert min(tally) == target
    print("basis energies", [energy(row) for row in rows], "incumbent", incumbent)
    print("independent two-feature charts", len(candidates) // 4, "directions", len(candidates),
          "premeasurement grades", target, "direction scores", target * len(candidates))
    print("exact quadrature tensor terms", quadrature_terms, "local inner products",
          local_gram.cache_info().currsize, "joint grid represented", 4 ** n)
    print("chosen grade, rows, twice coefficients", target, i, j, c)
    print("best raw margin", Fraction(best_raw, 4 * scale))
    print("herald norm, signed shell margin, residual", prep_norm, margin, residual)
    print("preherald certified, actual, conditional target probabilities",
          float(margin), float(physical_mass[target]), float(physical_mass[target] / prep_norm))
    print("physical grid per axis", safe_m, "nonzero true native modes in selected state", modes)
    print("reference nodes, ball words, true shell counts", visits, ball_words, sorted(tally.items()))
    print("exact-integer peak denominator bits (common score)", (4 * scale).bit_length())
    return target, margin


if __name__ == "__main__":
    run()
