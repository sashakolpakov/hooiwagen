"""Compare native discrete phase defects with arbitrary embedding-weighted norm deficits."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import isqrt

from flint import fmpq_poly, fmpz_mat
from native_failed_phase_cut import dot, energy, physical_ball, sub
from native_failed_phase_cut import run as verify_exhaustion
from native_three_phase_lines import coefficients, conjugate, divide
from paired_foreign_views import rotate


def minimum_in_plane(u, v):
    while True:
        if energy(u) > energy(v):
            u, v = v, u
        n = round(Fraction(dot(u, v), energy(u)))
        if n == 0:
            return energy(u)
        v = tuple(b-n*a for a, b in zip(u, v))


def root_two(c):
    return tuple(x+y for x, y in zip(rotate(c, 1), rotate(c, -1)))


def poly(z):
    return fmpq_poly(list(z))


def run():
    verify_exhaustion()
    hrow, e, target, t2 = (1, -8, -4, -2), 2, 3, 136
    pool = [c for c in physical_ball(4, 13) if energy(c)>=5 and dot(c, hrow)%17 == target]
    anchors = sorted(pool, key=lambda c: (c[1]-c[3], c))[:5]
    y = fmpq_poly([0, 1])
    modulus = y**4+1
    lam = 2+y**3
    assert lam.resultant(modulus) == 17
    phases = [y**i*divide(lam, conjugate(lam, 4), modulus) % modulus for i in range(8)]

    def defect(z, k):
        v, den = coefficients((z-phases[k]*conjugate(z, 4)) % modulus, 4)
        return tuple(Fraction(x, den) for x in v)

    gaps = []
    for k in range(8):
        images = [defect(lam*y**j % modulus, k) for j in range(4)]
        assert all(x.denominator == 1 for v in images for x in v)
        basis = fmpz_mat([[int(x) for x in v] for v in images]).hnf().tolist()
        u, v = [tuple(map(int, w)) for w in basis if any(w)]
        if k % 2:
            assert energy(u)*energy(v)-dot(u, v)**2 == 68
        gaps.append(minimum_in_plane(u, v))
    assert gaps == [10, 6]*4
    print('discrete squared image minima', gaps)

    joint_basis = []
    for j in range(4):
        z = lam*y**j % modulus
        row = []
        for k, generator in [(1, lam*(1-y)), (5, lam*(1+y))]:
            reading = (z-phases[k]*conjugate(z, 4)) % modulus
            entries, denom = coefficients(divide(reading, generator, modulus), 4)
            assert denom == 1 and entries[2] == 0 and entries[3] == -entries[1]
            row.extend(entries[:2])
        joint_basis.append(row)
    assert abs(fmpz_mat(joint_basis).det()) == 4

    forms = []
    for k in range(4):
        for i, j in permutations(range(len(anchors)), 2):
            z = defect(poly(anchors[i]), k)
            w = defect(poly(anchors[j]), k+4)
            const = 4*e+energy(z)+energy(w)
            normal = tuple(2*(a+b) for a, b in zip(z, w))
            forms.append((const, normal, min(gaps[k], gaps[k+4]), k, i, j))

    ball = physical_ball(4, e)
    work = Counter()
    successes = set()
    fixed_x = (Fraction(-1, 5), Fraction(-4, 5), Fraction(4, 5), 0)
    for left, right in product(ball, repeat=2):
        lo, hi = dot(left, hrow), dot(right, hrow)
        if not lo < target < hi:
            continue
        frac = Fraction(hi-target, hi-lo)
        x = tuple(frac*a+(1-frac)*b for a, b in zip(left, right))
        work['chords'] += 1
        # Upper bounds for all optimized norm deficits, rounded outward to hundredths.
        uppers = []
        for c in anchors:
            delta = sub(c, x)
            cost = energy(delta)+e-energy(x)
            angular = dot(delta, root_two(delta))
            rho2 = (cost**2-angular**2/2) / t2
            assert rho2 >= 0
            low100 = isqrt(10000*rho2.numerator//rho2.denominator)
            uppers.append(max(0, 100-low100))
        if sum(uppers)>100:
            continue
        work['weighted-norm nonseparation certified'] += 1
        for const, normal, gap, k, i, j in forms:
            work['opposite-phase tests'] += 1
            if const-2*dot(normal, x) >= gap:
                continue
            successes.add(x)
            if (x, k, i, j) == (fixed_x, 1, 4, 1):
                assert const == 20 and normal == (-4, -4, 4, 0)
                assert const-2*dot(normal, x) == Fraction(28, 5)
                assert Fraction(28, 5)**2 < 34
                print('separating chord', left, right, 'left weight', frac,
                      'weighted norm deficit upper bounds in hundredths', uppers)
    assert fixed_x in successes
    # This named pair's second, directly priced successor is its native above-cap intersection.
    first, second = anchors[4], anchors[1]
    delta = poly(sub(second, first))
    corr = divide(phases[1]*(delta-phases[5]*conjugate(delta, 4)), phases[1]-phases[5], modulus)
    center, den = coefficients(poly(first)+corr, 4)
    assert den == 1 and center == (-1, -1, 1, 0) and energy(center) == 3
    assert dot(center, hrow) == target
    affordable = [b for b in ball if dot(hrow, b)%17 == target]
    assert len(affordable) == 2
    assert len(successes) == 2 and tuple(work.values()) == (210, 158, 12640)
    assert all(dot(center, b)<=0 for b in affordable)
    assert dot(center, fixed_x) == Fraction(9, 5)
    digit_box = [b for b in product((-1, 0, 1), repeat=4) if dot(hrow, b) % 17 == target]
    assert len(digit_box) == 6 and sum(dot(hrow, b) == target for b in digit_box) == 5
    assert max(dot((-6, -13, -1, 20), b) for b in digit_box) == 26
    assert [b for b in digit_box if 20 - 8 * dot(center, b) < 6] == [center]
    assert sorted(energy(b) for b in digit_box if dot(center, b) > 0) == [3, 4]
    print('input work', dict(work), 'distinct strict chords', len(successes),
          'new native center', center)


if __name__ == '__main__':
    run()
