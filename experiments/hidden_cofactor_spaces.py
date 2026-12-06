"""Price intersections of translated Gaussian spans of native LLL rows.

The fixture and random stream followed exploratory runs. The independent
physical shell audit is last. Requires python-flint.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from random import Random

from flint import fmpz_mat, nmod_mat

from absolute_affine_tower import Place
from folded_anchor_windows import (
    energy, evaluate, first_in_ball, native_basis, native_span, reduce_rows, times_i,
)


N, P, OMEGA = 64, 67073, 1266
TRIALS, AUX, IOTA = 128, 97, 22


def rotate(word, j):
    return [-a for a in word[-j:]] + list(word[:-j]) if j else list(word)


def reduce_gaussian(word):
    m = len(word) // 2
    return [(a + IOTA * b) % AUX for a, b in zip(word[:m], word[m:])]


def small_intersection(u, v, capacity, work):
    # u and v are independently ranked rational bases of Gaussian spaces.
    work['exact integer nullspaces'] += 1
    kernel, dimension = fmpz_mat(u + v).transpose().nullspace()
    if not dimension:
        work['exact zero intersections'] += 1
        return []
    if dimension > capacity:
        work['over-width intersections skipped'] += 1
        return []
    multipliers = [row[:len(u)] for row in kernel.transpose().tolist()[:dimension]]
    directions = (fmpz_mat(multipliers) * fmpz_mat(u)).tolist()
    pairs = []
    for row in directions:
        v = list(map(int, row))
        if fmpz_mat(pairs + [v]).rank() > len(pairs):
            pairs.extend((v, times_i(v)))
    assert len(pairs) == dimension
    return pairs[::2]


def prepare(rows, work):
    assert IOTA * IOTA % AUX == AUX - 1
    m = N // 2
    reduced = [reduce_gaussian(g) for g in rows]
    rotations = [[reduce_gaussian(rotate(g, j)) for g in rows] for j in range(1, 1 + m//2)]
    rng = Random(20261204)
    # Preserve the stream in which the fixture was found. A prior 32D test
    # consumed these random permutations; no coefficients or witnesses enter.
    for _ in range(150):
        rng.sample(range(32), 32)
    catalogue = []
    for trial in range(TRIALS):
        chosen = []
        for i in rng.sample(range(N), N):
            work['row independence tests'] += 1
            if nmod_mat([reduced[j] for j in chosen] + [reduced[i]], AUX).rank() > len(chosen):
                chosen.append(i)
            if len(chosen) == m//2:
                break
        assert len(chosen) == m//2
        base = [reduced[i] for i in chosen]
        u = [v for i in chosen for v in (rows[i], times_i(rows[i]))]
        for j, translated in enumerate(rotations, 1):
            work['shift rank tests'] += 1
            if nmod_mat(base + [translated[i] for i in chosen], AUX).rank() == m:
                work['certified zero mod-97 intersections'] += 1
                continue
            anchors = small_intersection(u, [rotate(y, j) for y in u], 4, work)
            if anchors:
                catalogue.append((trial, j, tuple(chosen), anchors))
    return catalogue


def audit_lower(bound):
    # The bound on this fixture is three, for which every digit is a signed unit.
    assert 0 <= bound <= 3
    powers = [pow(OMEGA, j, P) for j in range(N)]
    count = 0
    for size in range(1, bound + 1):
        for sites in combinations(range(N), size):
            for eps in product((-1, 1), repeat=size):
                count += 1
                assert sum(e * powers[j] for e, j in zip(eps, sites)) % P != 0
    return count


def pair_control(rows):
    best = None
    count = 0
    energies = [energy(g) for g in rows]
    for j, b in enumerate(rows):
        for shift in range(N):
            v = rotate(b, shift)
            for i, a in enumerate(rows[:j + 1]):
                dot = sum(x * y for x, y in zip(a, v))
                value = energies[i] + energies[j] - 2 * abs(dot)
                count += 1
                if value and (best is None or value < best):
                    best = value
    return best, count


def main():
    rows = reduce_rows(native_basis(N, P, OMEGA), .75)
    cap = min(map(energy, rows)) - 1
    t = 1
    while 3**t <= 4 * N*N * cap * max(map(energy, rows)):
        t += 1
    single_guide_t = t
    # For four additive generators on chi(x)=x the tuple threshold is
    # 3**t > [9*(4+1)*cap]**(4+1), from f=N/2 in the place bound.
    while 3**t <= (9 * 5 * cap)**5:
        t += 1
    place = Place(N, t)
    work = Counter()
    catalogue = prepare(rows, work)
    hits = []
    for trial, j, indices, anchors in catalogue:
        basis = native_span(anchors, P, OMEGA)
        local_generators = [place.label(v) for v in basis]
        work['written local generators'] += len(local_generators)
        word, nodes = first_in_ball(basis, cap)
        work['priced flats'] += 1
        work['flat search nodes'] += nodes
        if word is not None:
            assert evaluate(word, OMEGA, P) == 0 and 0 < energy(word) <= cap
            matrix = fmpz_mat(basis)
            coordinates = fmpz_mat([word]) * matrix.transpose() * (matrix * matrix.transpose()).inv()
            coeffs = [int(c) for c in coordinates.tolist()[0]]
            assert fmpz_mat([coeffs]) * matrix == fmpz_mat([word])
            assert place.label(word) == tuple(sum(c * v[i] for c, v in zip(coeffs, local_generators))
                                              % place.mod for i in range(place.f))
            hits.append((trial, j, indices, len(basis), word))
    assert hits
    best = min(energy(h[-1]) for h in hits)
    controls = Counter()
    for g in rows:
        quartic_plane = native_span([g, rotate(g, N//4)], P, OMEGA)
        word, nodes = first_in_ball(quartic_plane, cap)
        controls['quartic nodes'] += nodes
        controls['quartic hits'] += word is not None
    assert controls['quartic hits'] == 0
    audit_count = audit_lower(best-1)
    good = [h for h in hits if energy(h[-1]) == best]
    trial, shift, indices, rank, x = good[0]
    print('native', (N, P, OMEGA), 'root LLL best', cap+1, 'max row energy', max(map(energy, rows)),
          'single-guide exclusion precision', single_guide_t,
          'full calibrated family precision', t, 'controls', dict(controls))
    print('table before completion', dict(work), 'successes', len(good), 'basis-state mass',
          Fraction(len(good), len(catalogue)), 'mass with all trial-shift slots',
          Fraction(len(good), TRIALS*(N//4)))
    print('first successful trial (0-based)', trial, 'shift', shift, 'source row indices', indices,
          'physical rank', rank, 'signed support', [(i,c) for i,c in enumerate(x) if c])
    print('certified minimum', best, 'independent lower-shell words', audit_count)
    print('independent rotated signed pair control: best and inner products', pair_control(rows))


if __name__ == '__main__':
    main()
