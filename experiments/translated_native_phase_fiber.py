"""Recover a missing native coordinate using two nonminimum lifts of its actual residue."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product

from flint import fmpq_poly
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_three_phase_lines import coefficients, conjugate, divide, menu
from paired_foreign_views import rotate
from synthetic_gaussian_pairing import reference_audit


def source_lifts(p, omega, work):
    n = 8
    rows = reduce_rows(native_basis(n, p, omega), .75)
    cap = min(map(energy, rows))
    seeds = [tuple(v) for v in rows if energy(v) > cap]
    base = set(seeds)
    for g, u in product(seeds, repeat=2):
        for k in range(8):
            h = rotate(u, k)
            for a, b in product((1, 2, 3), (1, -1, 2, -2, 3, -3)):
                base.add(tuple(a*x + b*y for x, y in zip(g, h)))
                work['source combinations'] += 1
    pool = defaultdict(set)
    for v in base:
        if energy(v) <= cap:
            continue
        assert not evaluate(v, omega, p)
        for k in range(16):
            word = rotate(v, k)
            left, right = word[::2], word[1::2]
            if 0 < energy(left) < cap:
                pool[left].add(right)
    work['strict input rows'] = len(seeds)
    work['distinct named left words'] = len(pool)
    work['distinct affine lifts'] = sum(map(len, pool.values()))
    return cap, pool


def native_directions(p, theta, modulus):
    y = fmpq_poly([0, 1])
    roots = [y**k % modulus for k in range(8)]
    rows = reduce_rows(native_basis(4, p, theta), .75)
    generators = [tuple(row) for row in rows if abs(fmpq_poly(row).resultant(modulus)) == p]
    phases = {}
    for row in generators:
        lam = fmpq_poly(list(row))
        assert not evaluate(row, theta, p)
        base = divide(lam, conjugate(lam, 4), modulus)
        for z in roots:
            h = z * base % modulus
            phases[coefficients(h, 4)] = h
    return generators, phases


def phase(z, modulus):
    f = fmpq_poly(list(z))
    return coefficients(divide(f, conjugate(f, 4), modulus), 4)


def run():
    p, omega = 241, 111
    theta = omega**2 % p
    modulus = fmpq_poly([1, 0, 0, 0, 1])
    work = Counter()
    cap, pool = source_lifts(p, omega, work)
    generators, phases = native_directions(p, theta, modulus)
    # For z=b-c1 and v=c2-c1 the two equations give z=h1(v-h2*bar(v))/(h1-h2).
    formulas = []
    for h1, h2 in product(phases.values(), repeat=2):
        if h1 != h2:
            scalar = divide(h1, h1-h2, modulus)
            formulas.append((scalar, (-scalar * h2) % modulus))
    true_words = set()
    constructions = defaultdict(set)
    strict_words = set()
    literal_edits = {rotate(row, k) for row in generators for k in range(8)}
    for left, lifts in pool.items():
        for c1, c2 in combinations(sorted(lifts), 2):
            work['pairs of affine lifts'] += 1
            delta = tuple(y-x for x, y in zip(c1, c2))
            v = fmpq_poly(list(delta))
            vbar = conjugate(v, 4)
            for linear, anti in formulas:
                work['exact phase pairs'] += 1
                z, den = coefficients((linear*v + anti*vbar) % modulus, 4)
                if den != 1 or not any(z) or z == delta:
                    continue
                b = tuple(x+y for x, y in zip(c1, z))
                if energy(left) + energy(b) > cap:
                    continue
                work['original residue checks'] += 1
                f = tuple(t for ab in zip(left, b) for t in ab)
                if evaluate(f, omega, p):
                    continue
                err2 = tuple(x-y for x, y in zip(b, c2))
                assert phase(z, modulus) in phases and phase(err2, modulus) in phases
                assert phase(z, modulus) != phase(err2, modulus)
                assert (energy(left) + energy(c1) > cap and energy(left) + energy(c2) > cap)
                true_words.add(f)
                constructions[f].add((c1, c2))
                if z not in literal_edits and err2 not in literal_edits:
                    strict_words.add(f)
    print('cap', cap, 'lower norm-p generators', len(generators), 'phases', len(phases),
          'work', dict(work), 'native words by energy', dict(Counter(map(energy, true_words))),
          'words admitting two non-generator corrections', len(strict_words))
    original, half_count = reference_audit(8, p, omega, cap)
    mu = min(map(energy, original))
    mins = {w for w in original if energy(w) == mu}
    assert true_words <= mins and mu == cap
    target = (-1, -1, 0, -1, 0, 0, -1, -1)
    left, b = target[::2], target[1::2]
    c1, c2 = (2, -3, 3, 0), (4, -6, 2, 3)
    assert (c1, c2) in constructions[target] and target in strict_words
    # Give the unshifted control every word in the actual fiber and both written phase menus.
    _, previous, _ = menu(4, p, theta, True, modulus)
    unshifted = set(phases) | {coefficients(h, 4) for h in previous.values()}
    named = {f for f in original if f[::2] == left}
    through_menu = {f for f in named if phase(f[1::2], modulus) in unshifted}
    assert named == {target} and not through_menu
    unshifted_ground = {f for f in mins if f[::2] in pool and any(f[1::2])
                        and phase(f[1::2], modulus) in unshifted}
    print('all sourced true minima in the unshifted control', len(unshifted_ground))
    print('named residue', evaluate(b, theta, p), 'left', left, 'lifts', c1, c2,
          'full source energies', energy(left)+energy(c1), energy(left)+energy(c2))
    print('recovered', b, 'unshifted phase', phase(b, modulus), 'unshifted hits', len(through_menu),
          'original shell audit', half_count, 'per physical half', len(mins), 'minima')


def check_gaussian_cut():
    anchors = [(5, 0), (9, 0), (9, 4)]
    thresholds = [256, 256, 64]
    center = Fraction(299, 100)
    assert center**2 < 9
    survivors = {(x, y) for x in range(-3, 4) for y in range(-3, 4)
                 if x*x + y*y <= 9 and (x-1) % 4 == y % 4 == 0}
    assert survivors == {(1, 0), (-3, 0)}
    upper_cost_ratios = []
    for (x, y), threshold in zip(anchors, thresholds, strict=True):
        upper_cost = 9 + x*x + y*y - 2*x*center
        upper_cost_ratios.append(upper_cost / threshold)
    third_mass_required = 1 - upper_cost_ratios[2]
    mass_available_off_real_line = upper_cost_ratios[0] + upper_cost_ratios[1]
    gap = third_mass_required - mass_available_off_real_line
    assert gap == Fraction(7, 256)
    print('Gaussian affine control', 'survivors', sorted(survivors), 'separating gap', gap)


def check_native_cut():
    cap = 10
    anchors = [(5, 1), (9, 2), (8, 6)]
    thresholds = [272, 272, 68]
    x, y = Fraction(3), Fraction(1, 2)
    assert x*x + y*y < cap and x-4*y == 1
    # The fixed left half 1-2i has residue 9 at i=-4; 9+8 b=0 gives b=1 mod P.
    left_residue = (1 - 2*(-4)) % 17
    assert (left_residue + 8) % 17 == 0
    assert all((a-4*b-1) % 17 == 0 for a, b in anchors)
    survivors = {(a, b) for a in range(-3, 4) for b in range(-3, 4)
                 if a*a + b*b <= cap and (a-4*b-1) % 17 == 0}
    assert survivors == {(1, 0), (-3, -1)}
    assert all(a-4*b == 1 and 92*a + 54*b <= 299 for a, b in survivors)
    costs = [cap + a*a + b*b - 2*(a*x+b*y) for a, b in anchors]
    assert costs == [5, 39, 56]
    demand = sum(1-cost/threshold for cost, threshold in zip(costs, thresholds, strict=True))
    assert demand-2 == Fraction(1, 68) and 92*x + 54*y == 303
    assert 3*3+1 == cap and 92*3+54 > 299 and (3-4-1) % 17 != 0
    print('Native affine cut', 'survivors', sorted(survivors), 'separating gap', demand-2)


if __name__ == '__main__':
    run()
    check_gaussian_cut()
    check_native_cut()
