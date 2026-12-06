"""Blindly try all physical-hull chords and opposite norm-one weights on two anchors."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

from native_failed_phase_cut import dot, energy, physical_ball
from native_failed_phase_cut import run as verify_phase_exhaustion
from paired_foreign_views import rotate


def sqrt_two_times(c):
    return tuple(x+y for x, y in zip(rotate(c, 1), rotate(c, -1)))


def run():
    # This verifies all 560 empty secant solves for these five anchors, their
    # collinearity bound, and every original integral word through the bound.
    verify_phase_exhaustion()
    row, target, cap, t2 = (1, -8, -4, -2), 3, 2, 136
    pool = [c for c in physical_ball(4, 13) if energy(c) >= 5 and dot(row, c) % 17 == target]
    anchors = sorted(pool, key=lambda c: (c[1]-c[3], c))[:5]
    actual = physical_ball(4, cap)
    a, b = Fraction(11, 7), Fraction(6, 7)
    assert a*a-2*b*b == 1
    work = Counter()
    cuts = []
    for left, right in product(actual, repeat=2):
        low, high = dot(row, left), dot(row, right)
        if not low < target < high:
            continue
        work['chords'] += 1
        frac = Fraction(high-target, high-low)
        x = tuple(frac*c + (1-frac)*d for c, d in zip(left, right))
        assert dot(row, x) == target and energy(x) <= cap
        costs = [cap+energy(c)-2*dot(c, x) for c in anchors]
        assert all(t >= 0 for t in costs)
        active = [t for t in costs if t*t < t2]
        # K=2 with no three collinear: the complete unweighted LP passes iff
        # the sum of the positive deficits is at most two.
        if len(active)>2 and sum(active)**2 < (len(active)-2)**2*t2:
            continue
        work['unweighted passes'] += 1
        chi = [dot(sqrt_two_times(c), tuple(z-2*y for z, y in zip(c, x))) for c in anchors]
        for i, j in combinations(range(len(anchors)), 2):
            work['pair scans'] += 1
            sign = -1 if chi[i] >= chi[j] else 1
            weighted_sum = sum(costs)+(a-1)*(costs[i]+costs[j])+sign*b*(chi[i]-chi[j])
            assert weighted_sum >= 0
            if weighted_sum**2 < 9*t2:
                cuts.append((x, i, j, sign, weighted_sum, left, right))
    print('weighted acquisition', dict(work), 'strict certificates', len(cuts))
    assert dict(work) == {'chords': 210, 'unweighted passes': 210, 'pair scans': 2100}
    assert len(cuts) == len({item[0] for item in cuts}) == 2
    x, i, j, sign, bound, left, right = cuts[0]
    assert (i, j, sign) == (3, 4, 1)
    assert x == (Fraction(-1, 3), Fraction(-2, 3), 0, 1) and bound == Fraction(680, 21)
    assert left == (-1, 0, 0, 1) and right == (0, -1, 0, 1)
    transformed = []
    for k, c in enumerate(anchors):
        if k in (i, j):
            mult = sign*b if k == i else -sign*b
            transformed.append(tuple(a*z + mult*t for z, t in zip(c, sqrt_two_times(c))))
        else:
            transformed.append(c)
    v = tuple(map(sum, zip(*transformed)))
    c0 = (3+2*a)*cap + sum(dot(c, w) for c, w in zip(anchors, transformed))
    normal = (-6, -13, -1, 20)
    assert c0 == Fraction(472, 7) and v == tuple(Fraction(4*z, 7) for z in normal)
    assert c0-2*dot(v, x) == bound and bound**2 < 9*t2
    assert (472-8*29)**2 < 9*t2*49 <= (472-8*28)**2
    native = [z for z in actual if dot(row, z) % 17 == target]
    assert sorted(dot(normal, z) for z in native) == [-26, 7]
    print('first chord', x, 'weighted majorant', bound, 'integer cut', normal,
          '<= 28; value at chord', dot(normal, x))


if __name__ == '__main__':
    run()
