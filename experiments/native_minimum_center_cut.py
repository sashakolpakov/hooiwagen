"""Exact minimum-sensitive center cut at n=64. Run with Python 3.9 or newer."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt, lcm

N, P, OMEGA = 64, 67073, 1266
M, CAP = N // 2, 3


def centered(value):
    return (value + P // 2) % P - P // 2


ROW = tuple(centered(pow(OMEGA, 2 * j, P)) for j in range(M))
TARGET = -pow(OMEGA, -1, P) % P  # Left arm a=1.


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def norm(word):
    return dot(word, word)


def dense(entries):
    word = [0] * M
    for j, value in entries:
        word[j] = value
    return tuple(word)


def signed_terms(degree, weight):
    for sites in combinations(range(degree), weight):
        for signs in product((-1, 1), repeat=weight):
            yield tuple(zip(sites, signs))


def reading(entries, row):
    return sum(a * row[j] for j, a in entries)


def opposite_centers():
    anti_rows = defaultdict(list)
    real_rows = []
    least_anchor_energy = None
    for sites in combinations(range(1, M // 2), 4):
        for signs in product((-1, 1), repeat=4):
            raw = dot(signs, (ROW[j] for j in sites))
            conjugate = -dot(signs, (ROW[M-j] for j in sites))
            constant = centered(TARGET - raw)
            imaginary = centered((TARGET - raw) * pow(ROW[M // 2], -1, P))
            assert (raw + constant) % P == (raw + imaginary * ROW[M // 2]) % P == TARGET
            least = 4 + min(constant**2, imaginary**2)
            if least_anchor_energy is None or least < least_anchor_energy:
                least_anchor_energy = least
            anti_rows[sites, (raw - conjugate) % P].append((signs, constant))
            real_rows.append((sites, signs, (raw + conjugate) % P, imaginary))

    centers = {}
    matched = 0
    for sites, signs, residue, imaginary in real_rows:
        for anti_signs, constant in anti_rows.get((sites, (2 * TARGET - residue) % P), ()):
            word = [0] * M
            for j, anti_sign, real_sign in zip(sites, anti_signs, signs):
                word[j] = (anti_sign + real_sign) // 2
                word[M-j] = (anti_sign - real_sign) // 2
            word = tuple(word)
            assert norm(word) == 4 and dot(ROW, word) % P == TARGET
            centers[word] = (sites, anti_signs, constant, signs, imaginary)
            matched += 1
    assert len(real_rows) == 21840 and len(centers) == matched == 4
    assert least_anchor_energy == 5
    print(f'{len(real_rows)} rows per arm, {len(real_rows)**2} potential pairs, '
          f'{len(real_rows) * 16} support-compatible pairs, '
          f'{len(real_rows)} hash lookups, {matched} native intersections')
    return centers


def choose_chord(centers):
    # Choose a fractional test point from the ambient grade, without pricing any
    # grade-three native completions. Limit each side of the raw slice to 100 endpoints.
    for y in sorted(centers):
        if dot(ROW, y) != TARGET:
            continue
        below, above = [], []
        for entries in signed_terms(M, CAP):
            val = reading(entries, ROW)
            if val == TARGET or reading(entries, y) not in (1, 2):
                continue
            candidates = below if val < TARGET else above
            if len(candidates) < 100:
                candidates.append((val, dense(entries)))
            if len(below) == len(above) == 100:
                break
        for (lo, u), (hi, v) in product(below, above):
            alpha = Fraction(hi - TARGET, hi - lo)
            x = tuple(alpha * a + (1 - alpha) * b for a, b in zip(u, v))
            if dot(y, x) > 1 and all(dot(other, x) <= 2 for other in centers):
                return y, u, v, alpha, x
    raise AssertionError('no chord found')


def check_every_old_center(x):
    # Any violated old row has ||c-x||^2 <= ||x||^2+1. Scale to integer radii.
    denom = lcm(*(v.denominator for v in x))
    scaled = tuple(int(denom * v) for v in x)
    min_tail = [0] * (M + 1)
    for j in range(M - 1, -1, -1):
        delta = min(scaled[j] % denom, -scaled[j] % denom)
        min_tail[j] = min_tail[j + 1] + delta**2
    internal = leaves = relevant = 0

    def visit(j, budget, raw, energy, projection):
        nonlocal internal, leaves, relevant
        if j == M:
            leaves += 1
            if raw % P == TARGET and energy > CAP:
                relevant += 1
                assert projection <= denom * (energy // 2)
            return
        internal += 1
        radius = isqrt(budget - min_tail[j + 1])
        lo = (scaled[j] - radius + denom - 1) // denom
        hi = (scaled[j] + radius) // denom
        for a in range(lo, hi + 1):
            visit(j + 1, budget - (a * denom - scaled[j])**2,
                  raw + a * ROW[j], energy + a*a, projection + a * scaled[j])

    visit(0, norm(scaled) + denom**2, 0, 0, 0)
    assert (internal, leaves) == (389648, 51034)
    print(f'shifted ball: {internal} internal prefixes, {leaves} integral centers, '
          f'{relevant} overbudget native centers, 0 violated old rows')


def check_original_minimum():
    row = tuple(pow(OMEGA, j, P) for j in range(N))
    scanned = 0
    for e in range(1, CAP + 1):
        for entries in signed_terms(N, e):
            assert reading(entries, row) % P != 0
            scanned += 1
    assert scanned == 341504
    attained = [dense(v) for v in signed_terms(M, CAP) if reading(v, ROW) % P == TARGET]
    assert attained == [dense([(1, -1), (11, -1), (20, -1)])]
    b, = attained
    assert dot(ROW, b) == TARGET and (1 + OMEGA * dot(ROW, b)) % P == 0
    print(f'original nonzero words through energy 3: {scanned}; '
          f'minimum 4, one grade-3 right completion for left 1')
    return b


def main():
    assert all(P % j for j in range(2, isqrt(P) + 1))
    assert pow(OMEGA, N, P) == P - 1 and TARGET == 29510
    assert 2**(M // 2) < P < 3**(M // 2)
    centers = opposite_centers()
    y, u, v, alpha, x = choose_chord(centers)
    assert y == dense([(5, -1), (9, 1), (11, 1), (20, -1)])
    assert centers[y] == ((5, 9, 11, 12), (-1, 1, 1, -1), 6661, (-1, 1, 1, 1), 17526)
    assert u == dense([(0, -1), (1, -1), (5, -1)])
    assert v == dense([(0, -1), (9, 1), (11, 1)])
    assert alpha == Fraction(1686, 26171)
    assert norm(u) == norm(v) == CAP and dot(ROW, x) == TARGET
    assert dot(y, x) == Fraction(50656, 26171)
    print(f'chord weight {alpha}, center reading {dot(y, x)}, new integral bound 1')
    check_every_old_center(x)
    b = check_original_minimum()
    assert dot(y, b) <= 1


if __name__ == '__main__':
    main()
