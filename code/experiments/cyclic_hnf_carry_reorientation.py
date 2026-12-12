#!/usr/bin/env python3
"""Acquire equivalent generators of a large quotient from centered inverse coordinates."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, lcm
from random import Random


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def column_sum(columns, coeffs):
    return tuple(dot(row, coeffs) for row in zip(*columns))


def rational_inverse(rows):
    n = len(rows)
    mat = [[Fraction(x) for x in row] + [Fraction(i == j) for j in range(n)]
           for i, row in enumerate(rows)]
    det = Fraction(1)
    for j in range(n):
        pivot = next(i for i in range(j, n) if mat[i][j])
        if pivot != j:
            mat[pivot], mat[j] = mat[j], mat[pivot]
            det = -det
        val = mat[j][j]
        det *= val
        mat[j] = [x/val for x in mat[j]]
        for i in range(n):
            if i != j and mat[i][j]:
                val = mat[i][j]
                mat[i] = [x-val*y for x, y in zip(mat[i], mat[j])]
    return [row[n:] for row in mat], det


def center(x, m):
    return (x + m//2) % m - m//2


def cyclic_candidates(a, m, height):
    out = {1}
    solves = 0
    for x in a:
        d = gcd(x, m)
        if d > height or d == m:
            continue
        order = m//d
        inv = pow(x//d, -1, order)
        for small in range(1, height//d+1):
            for sign in (-1, 1):
                start = sign*small*inv % order
                solves += 1
                for j in range(d):
                    q = start + j*order
                    if gcd(q, m) == 1:
                        out.add(q)
    return sorted(out), solves


def ceil_sqrt_rational(x):
    y = isqrt(x.numerator//x.denominator)
    return y if y*y == x else y+1


def native_fixture():
    p, omega = 41, 3
    base = [(-3, 1, 0, 0), (0, -3, 1, 0), (0, 0, -3, 1), (p, 0, 0, 0)]
    m = 3**45 * 5**20
    rng = Random(74209)
    while True:
        gamma = rng.randrange(m//5, 4*m//5)
        if gcd(gamma, m) == 1 and all(abs(center(gamma*k, m)) > 3 for k in (1, 2, 3)):
            break
    first = column_sum(base, (m, -2, 3, -m//3))
    v = [first, *base[1:]]
    while True:
        translate = column_sum(v, [rng.randrange(-16, 17) for _ in base])
        u = tuple(gamma*x+y for x, y in zip(base[0], translate))
        if gcd(*u) == 1:
            break
    return p, omega, v, u


def search_native(p, omega, v, u):
    degree = len(u)
    height = 3
    cap = min(dot(x, x) for x in [*v, u])
    vinv, det = rational_inverse(list(zip(*v)))
    d = [dot(row, u) for row in vinv]
    m = lcm(*(x.denominator for x in d))
    a = [int(m*x) % m for x in d]
    check = [pow(omega, i, p) for i in range(degree)]
    assert abs(det) == p*m and all(dot(check, x) % p == 0 for x in [*v, u])
    assert sum(abs(center(x, m)) > height for x in a) > 1
    candidates, solves = cyclic_candidates(a, m, height)
    hits = set()
    kept = []
    boundary_calls = bag_tests = outer_values = 0
    for q in candidates:
        b = [center(q*x, m) for x in a]
        bad = [i for i, x in enumerate(b) if abs(x) > height]
        if len(bad) != 1:
            continue
        numerator = column_sum(v, b)
        assert all(x % m == 0 for x in numerator)
        uprime = tuple(x//m for x in numerator)
        large_cols = [uprime, v[bad[0]]]
        inside = [i for i in range(degree) if any(col[i] for col in large_cols)]
        if len(inside) != 2:
            continue
        # This fixture has two independent bag columns on two sites.
        bag_inverse, _ = rational_inverse([[col[i] for col in large_cols] for i in inside])
        good = [i for i in range(degree) if i not in bad]
        neighbors = [i for i in good if any(v[i][j] for j in inside)]
        other = [i for i in good if i not in neighbors]
        bounds = {i: ceil_sqrt_rational(cap*dot(vinv[i], vinv[i])) +
                     (abs(b[i])+1)//2 for i in good}
        outside = [i for i in range(degree) if i not in inside]
        kept.append((q, tuple(bad), tuple(inside), tuple(bounds[i] for i in good)))
        for nvals in product(*(range(-bounds[i], bounds[i]+1) for i in neighbors)):
            base = (column_sum([v[i] for i in neighbors], nvals) if neighbors
                    else (0,)*degree)
            boundary_calls += 1
            bag_points = []
            for part in product(range(-isqrt(cap), isqrt(cap)+1), repeat=len(inside)):
                cost = dot(part, part)
                if cost > cap:
                    continue
                bag_tests += 1
                delta = [x-base[i] for x, i in zip(part, inside)]
                if all(dot(row, delta).denominator == 1 for row in bag_inverse):
                    bag_points.append((cost, part))
            for small in product(*(range(-bounds[i], bounds[i]+1) for i in other)):
                outer_values += 1
                shift = (column_sum([v[i] for i in other], small) if other
                         else (0,)*degree)
                out = [base[i]+shift[i] for i in outside]
                extcost = dot(out, out)
                for cost, part in bag_points:
                    if 0 < cost+extcost <= cap:
                        word = [0]*degree
                        for indices, values in ((inside, part), (outside, out)):
                            for j, x in zip(indices, values):
                                word[j] = x
                        hits.add(tuple(word))
    expected = {x for x in product(range(-isqrt(cap), isqrt(cap)+1), repeat=degree)
                if 0 < dot(x, x) <= cap and dot(check, x) % p == 0}
    assert hits == expected and len(kept) == 2 and all(q != 1 for q, *_ in kept)
    mu = min(dot(x, x) for x in hits)
    print(f"n={degree}, p={p}, omega={omega}, cap={cap}, quotient order={m} ({m.bit_length()} bits)")
    print(f"identity large rows={sum(abs(center(x, m))>height for x in a)}, "
          f"small congruences={solves}, unit candidates={len(candidates)}, kept={len(kept)}")
    for q, bad, sites, bounds in kept:
        print(f"  q={q}, exceptional rows={bad}, physical bag={sites}, good bounds={bounds}")
    print(f"boundary calls={boundary_calls}, two-site physical membership tests={bag_tests}, "
          f"outside assignments={outer_values}, all words={len(hits)}, "
          f"minimum={mu} ({sum(dot(x,x)==mu for x in hits)} words)")
    print(f"independent original cube audit={(2*isqrt(cap)+1)**degree} tuples")


def field_rank(rows, p):
    a = [[x % p for x in row] for row in rows]
    piv = 0
    for j in range(len(rows[0]) if rows else 0):
        i = next((i for i in range(piv, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[piv], a[i] = a[i], a[piv]
        val = pow(a[piv][j], -1, p)
        a[piv] = [x*val % p for x in a[piv]]
        for i in range(piv+1, len(a)):
            c = a[i][j]
            a[i] = [(x-c*y) % p for x, y in zip(a[i], a[piv])]
        piv += 1
    return piv


def extend(rows, p, r):
    rows = list(rows)
    for i in range(r):
        axis = tuple(int(i==j) for j in range(r))
        if field_rank([*rows, axis], p) > len(rows):
            rows.append(axis)
    return rows


def product_mod(a, b, p):
    return tuple(tuple(dot(row, col) % p for col in zip(*b)) for row in a)


def inverse2(a, p):
    (x, y), (z, w) = a
    scale = pow((x*w-y*z) % p, -1, p)
    return ((w*scale % p, -y*scale % p), (-z*scale % p, x*scale % p))


def field_candidates(rows, p, height):
    # Replay the theorem for r=2, including good-row rank zero and one.
    candidates = set()
    span_charts = set()
    small = list(product(range(-height, height+1), repeat=2))
    for k in range(3):
        for selected in combinations(rows, k):
            if field_rank(selected, p) != k:
                continue
            left = inverse2(extend(selected, p, 2), p)
            span = tuple(i for i, row in enumerate(rows)
                         if field_rank([*selected, row], p) == k)
            for images in product(small, repeat=k):
                if field_rank(images, p) == k:
                    q = product_mod(left, extend(images, p, 2), p)
                    candidates.add(q)
                    span_charts.add((q, span))
    return candidates, span_charts


def field_check():
    p = 101
    desired = ((1,-1), (-1,1), (2,-2), (35,12), (41,24))
    hidden = ((17,42), (33,8))
    rows = product_mod(desired, inverse2(hidden, p), p)
    candidates, span_charts = field_candidates(rows, p, 2)
    good = desired[:3]
    assert field_rank(good, p) == 1 and field_rank(rows, p) == 2
    assert any(any(abs(center(x,p)) > 2 for x in row) for row in rows[:3])
    matches = [q for q in candidates
               if all(all(center(x-y,p)==0 for x,y in zip(row, target))
                      for row, target in zip(product_mod(rows[:3],q,p), good))]
    assert matches
    assert any(span == (0,1,2) and q in matches for q, span in span_charts)
    print(f"rank-two quotient: {len(candidates)} maps, {len(matches)} agree on the "
          "rank-one good rows; no full-rank good pivot was available")


if __name__ == "__main__":
    search_native(*native_fixture())
    field_check()
