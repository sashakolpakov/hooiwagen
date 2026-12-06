"""Edge-module intersection and projective cuts over a local principal ring."""

from itertools import combinations, product
from math import comb, isqrt
from random import Random


def center(x, modulus):
    return (x + modulus // 2) % modulus - modulus // 2


def verify_small_intersections():
    modulus = 27
    plane = frozenset(product(range(modulus), repeat=2))
    rng = Random(662)
    checked = 0
    for _ in range(50):
        equations = [tuple(rng.randrange(modulus) for _ in range(3)) for _ in range(7)]
        allowed = [frozenset((x, y) for x, y in plane if (a*x + b*y + c) % modulus == 0)
                   for a, b, c in equations]
        for mask in range(1, 1 << len(allowed)):
            parts = [allowed[j] for j in range(len(allowed)) if mask >> j & 1]
            intersection = plane.intersection(*parts)
            assert any(plane.intersection(*sub) == intersection
                       for count in range(min(3, len(parts)) + 1)
                       for sub in combinations(parts, count))
            checked += 1
    return checked


def root_cuts(poly, p, precision):
    """Small residue-field control. Each returned pair is (reciprocal, slope)."""
    degree = len(poly) - 1
    assert degree >= 1 and any(a % p for a in poly)
    depth = (precision + degree - 1) // degree
    nodes = 0

    def descend(coeffs, prefix, e, reciprocal, infinity_only=False):
        nonlocal nodes
        nodes += 1
        if e == depth:
            return [(reciprocal, prefix)]
        shifted = [p**(e*i) * sum(coeffs[j] * comb(j, i) * prefix**(j-i)
                                   for j in range(i, degree+1))
                   for i in range(degree+1)]
        while all(x % p == 0 for x in shifted):
            shifted = [x // p for x in shifted]
        out = []
        # This control scans only the small residue field F3.
        for digit in ([0] if infinity_only else range(p)):
            if sum(x * digit**i for i, x in enumerate(shifted)) % p == 0:
                out.extend(descend(coeffs, prefix + p**e * digit, e + 1, reciprocal))
        if e and not out:
            out.append((reciprocal, prefix))
        return out

    cuts = descend(poly, 0, 0, False)
    cuts.extend(descend(poly[::-1], 0, 0, True, True))
    return p**depth, cuts or [(False, 0)], nodes


def verify_projective_cuts():
    rng = Random(19)
    checks = solutions = nodes = 0
    for precision in (2, 3, 4, 5):
        modulus = 3**precision
        for degree in range(1, 6):
            for index in range(6):
                coeffs = [rng.randrange(modulus) for _ in range(degree+1)]
                if all(c % 3 == 0 for c in coeffs):
                    continue
                if index == 0:
                    coeffs = [comb(degree, i) * (-3)**(degree-i)
                              for i in range(degree+1)]
                size, cuts, spent = root_cuts(coeffs, 3, precision)
                nodes += spent
                assert len(cuts) <= degree
                for u, v in product(range(modulus), repeat=2):
                    if sum(c*u**i*v**(degree-i) for i, c in enumerate(coeffs)) % modulus:
                        continue
                    assert any(((v-a*u) if rev else (u-a*v)) % size == 0
                               for rev, a in cuts)
                    solutions += 1
                checks += 1
    return checks, solutions, nodes


def small_word_audit(n, p, cap):
    words = set()
    count = 0
    word = [0]*n

    def visit(i, energy, value):
        nonlocal count
        if i == n:
            count += 1
            if energy and not value % p:
                words.add(tuple(word))
            return
        lim = isqrt(cap-energy)
        for x in range(-lim, lim+1):
            word[i] = x
            visit(i+1, energy+x*x, value+(x << i))

    visit(0, 0, 0)
    return words, count


def two_view_source():
    n, p, omega = 16, 65537, 2
    assert pow(omega, n, p) == p-1
    cap = omega**2 + 1  # Native incumbent X - omega.
    local = 3**80
    limit = isqrt(2 * cap)
    positions = range(-limit, limit+1)
    # In the plus view the initial branch emits (s,0); at each power 3**j
    # the three edges emit d*(-3**j,3**j), d=-1,0,1. The minus view
    # replaces the emitted pair by d*(3**j,3**j). Each individual branch
    # fills the whole line modulo local. The total module before its branch
    # is the entire affine plane, since s can differ by one unit.
    inverse_two = pow(2, -1, local)
    hits = set()
    arms = grade_hits = 0
    for s, t in product(positions, repeat=2):
        u = center((s+t)*inverse_two, local)
        v = center((s-t)*inverse_two, local)
        # This pair is the exact intersection of the two branch equations,
        # including on the original upper cap since local > 2*sqrt(cap).
        for frame in range(n):
            arms += 1
            if not 0 < u*u + v*v <= cap:
                continue
            grade_hits += 1
            word = [0]*n
            word[frame] = u
            word[(frame+1) % n] = v if frame+1 < n else -v
            if sum(w * (1 << i) for i, w in enumerate(word)) % p == 0:
                hits.add(tuple(word))
    original, checked = small_word_audit(n, p, cap)
    assert hits == original
    assert len(hits) == 32 and {sum(x*x for x in w) for w in hits} == {cap}
    # On fixed branch input the coefficient multiplying the unbounded digit
    # in the late original native check is omega - 1 or omega + 1.
    assert all((omega + sign) % p for sign in (-1, 1)) and local > p
    print(f"native n={n} p={p} input cap={cap} auxiliary modulus=3^80")
    print(f"per view {len(positions)+3*80} edges and {len(positions)}*3^80 paths; "
          f"native residue image per branch={p}")
    print(f"affine points per frame={len(positions)**2} frame/point trials={arms} "
          f"nonzero affordable trials={grade_hits} distinct native hits={len(hits)}")
    print(f"original words including zero checked independently={checked}")


if __name__ == "__main__":
    two_view_source()
    print("affine subfamilies checked:", verify_small_intersections())
    print("binary forms / exact roots checked / trie nodes:", verify_projective_cuts())
