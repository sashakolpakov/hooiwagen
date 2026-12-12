"""A failed complete two-phase search cuts a real point in a nonempty native fiber."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

from flint import fmpq_poly
from folded_anchor_windows import energy, evaluate
from native_three_phase_lines import coefficients, conjugate, divide
from synthetic_gaussian_pairing import physical_ball


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def run():
    n, p, omega = 8, 17, 3
    m, e, window = 4, 2, 8
    theta = omega**2 % p
    left = (0, -1, 0, 0)
    residue = -evaluate(left, theta, p) * pow(omega, -1, p) % p
    h = tuple((pow(theta, i, p)+p//2) % p-p//2 for i in range(m))
    assert residue == 3 and h == (1, -8, -4, -2)
    pool = [c for c in physical_ball(m, 13) if energy(c) >= 5 and dot(h, c) % p == residue]
    anchors = sorted(pool, key=lambda c: (c[1]-c[3], c))[:5]
    y = fmpq_poly([0, 1])
    modulus = y**m + 1
    lam = 2 + y**3
    assert abs(lam.resultant(modulus)) == p and evaluate((2, 0, 0, 1), theta, p) == 0
    base = divide(lam, conjugate(lam, m), modulus)
    phases = [y**k * base % modulus for k in range(2*m)]
    # These are all eligible phases for cofactor norm <= 8: only the dyadic prime
    # has norm <= 8, and it is conjugation-invariant. Odd residue degrees at
    # rational primes 3, 5, 7 are each two, since their orders modulo 8 are two.
    assert all(q % 8 != 1 and q*q % 8 == 1 and q*q > window for q in (3, 5, 7))

    work = Counter()
    equations = []
    for h1, h2 in product(phases, repeat=2):
        if h1 != h2:
            s = divide(h1, h1-h2, modulus)
            equations.append((s, -s*h2 % modulus))
    for a, b in combinations(anchors, 2):
        d = fmpq_poly(list(sub(b, a)))
        for s, t in equations:
            work['field solves'] += 1
            z, den = coefficients((s*d + t*conjugate(d, m)) % modulus, m)
            if den != 1:
                continue
            word = tuple(x+y for x, y in zip(a, z))
            if energy(word) <= e and dot(word, h) % p == residue:
                work['affordable native completions'] += 1
    assert work['field solves'] == 560 and not work['affordable native completions']

    # Two nonzero directions span the same F^+-line iff their phases agree.
    k = 1
    for a in anchors:
        rays = Counter()
        for b in anchors:
            if a != b:
                diff = fmpq_poly(list(sub(a, b)))
                rays[coefficients(divide(diff, conjugate(diff, m), modulus), m)] += 1
        k = max(k, 1+max(rays.values()))
    assert k == 2
    trial = tuple(Fraction(x, 10) for x in (-2, -7, 0, 12))
    assert energy(trial) == Fraction(197, 100) and dot(h, trial) == residue
    distances = [e+energy(c)-2*dot(c, trial) for c in anchors]
    threshold_squared = window*p
    assert all(0 < t and t*t < threshold_squared for t in distances)
    assert sum(distances) == Fraction(166, 5)
    assert sum(distances)**2 < (len(anchors)-k)**2 * threshold_squared

    normal = (-1, -5, -1, 5)
    assert tuple(map(sum, zip(*anchors))) == tuple(2*x for x in normal)
    assert e*len(anchors)+sum(map(energy, anchors)) == 72
    # 72-4*dot(normal,b) >= 3*sqrt(136) implies dot(normal,b) <= 9 for integral b.
    assert (72-4*10)**2 < 9*threshold_squared <= (72-4*9)**2
    assert dot(normal, trial) == Fraction(97, 10)
    affordable = {z for z in physical_ball(m, e) if dot(h, z) % p == residue}
    assert affordable == {(-1, 0, -1, 0), (1, 0, 0, -1)}
    for b in affordable:
        word = tuple(x for ab in zip(left, b) for x in ab)
        assert dot(b, h) == residue and evaluate(word, omega, p) == 0 and energy(word) == 3
        assert dot(normal, b) <= 9
    assert not any(any(f) and evaluate(f, omega, p) == 0 for f in physical_ball(n, 2))
    print('source', len(pool), 'eligible lifts, first five by score', anchors)
    print('all unequal phase pairs', work['field solves'], 'affordable secant hits', 0, 'K', k)
    print('trial energy', energy(trial), 'raw row', dot(h, trial), 'sum of distances', sum(distances),
          'integer cut left side', dot(normal, trial))
    print('surviving affordable words', sorted(affordable))

    # Independently chosen chord of the ambient integral grade-two hull.
    lo, hi = (1, 0, -1, 0), (1, 0, 0, 1)
    chord = tuple(Fraction(2*x+y, 3) for x, y in zip(lo, hi))
    assert energy(lo) == energy(hi) == e and dot(h, lo) == 5 and dot(h, hi) == -1
    assert energy(chord) == Fraction(14, 9) and dot(h, chord) == residue
    def cost(c):
        return e+energy(c)-2*dot(c, chord)
    local = [c for c in physical_ball(m, 15) if energy(c) > e and dot(h, c) % p == residue
             and cost(c)**2 < threshold_squared]
    local.sort(key=lambda c: (cost(c), c))
    # These one-based ranks were chosen in an exploratory scan of the chord and its anchor sets.
    ranks = (1, 13, 19, 20, 23)
    second = [local[i-1] for i in ranks]
    assert len(local) == 35
    assert set(second) == {(1, 0, -1, 1), (3, 1, -2, 0), (2, 2, -1, 2),
                           (2, -1, -3, 1), (1, -1, 0, 3)}
    checked = 0
    for a, b in combinations(second, 2):
        delta = fmpq_poly(list(sub(b, a)))
        for s, t in equations:
            checked += 1
            z, den = coefficients((s*delta+t*conjugate(delta, m)) % modulus, m)
            if den == 1:
                word = tuple(x+y for x, y in zip(a, z))
                assert energy(word) > e or dot(h, word) % p != residue
    assert checked == 560
    for a in second:
        rays = set()
        for b in second:
            if b == a:
                continue
            delta = fmpq_poly(list(sub(b, a)))
            rays.add(coefficients(divide(delta, conjugate(delta, m), modulus), m))
        assert len(rays) == len(second)-1
    # No three collinear anchors, so K=2 once more.
    assert all(0 < cost(c) and cost(c)**2 < threshold_squared for c in second)
    assert sum(map(cost, second)) == 34 and 34**2 < 9*threshold_squared
    normal2 = tuple(map(sum, zip(*second)))
    assert normal2 == (9, 1, -7, 7) and sum(e+energy(c) for c in second) == 66
    assert (66-2*16)**2 < 9*threshold_squared <= (66-2*15)**2
    assert dot(normal2, chord) == 16 and all(dot(normal2, b) <= 15 for b in affordable)
    print('integer hull chord', chord, 'eligible anchors', len(local), 'one-based cost ranks', ranks)
    print('second complete phase checks', checked, 'hits', 0, 'K', 2, 'sum of distances',
          sum(map(cost, second)), 'rounded cut', normal2, '<= 15')



if __name__ == '__main__':
    run()
