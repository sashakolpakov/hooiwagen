"""Read a native minimum from two light sides and one exact pivot digit."""

import argparse
from bisect import bisect_right
from collections import Counter
from fractions import Fraction

from congruence_dither_anchors import SplitBall, ball, dot, energy, native_rows


def side(p, weights, cap, work):
    best, nonzero = {}, {}
    for grade, word in ball(len(weights), cap):
        r = dot(weights, word) % p
        work["catalogue records"] += 1
        record = (grade, word)
        if r not in best or record < best[r]:
            best[r] = record
        if grade and (r not in nonzero or record < nonzero[r]):
            nonzero[r] = record
    return best, nonzero


def envelope(p, table, work):
    hull, cuts = [], []
    for center in sorted(r + p * shift for r in table for shift in (-1, 0, 1)):
        grade, word = table[center % p]
        work["parabola offers"] += 1
        while hull:
            previous, prev_grade, _ = hull[-1]
            at = Fraction(
                grade + center**2 - prev_grade - previous**2, 2 * (center - previous)
            )
            if not cuts or at > cuts[-1]:
                break
            hull.pop()
            cuts.pop()
        if hull:
            cuts.append(at)
        hull.append((center, grade, word))
    return hull, cuts


def solve(p, powers, cap):
    work = Counter()
    best = (p * p, (p,) + (0,) * (len(powers) - 1))
    for j, u in enumerate(powers):
        inv = pow(u, -1, p)
        left_coefficients = tuple(inv * a % p for a in powers[:j])
        right_coefficients = tuple(inv * a % p for a in powers[j + 1 :])
        left, left_nonzero = side(p, left_coefficients, cap // 2, work)
        right, right_nonzero = side(p, right_coefficients, cap // 2, work)
        work["cartesian residue pairs"] += (len(left_nonzero) + 1) * len(right)
        ordinary = envelope(p, right, work)
        spare = envelope(p, right_nonzero, work)
        left_records = [(0, r, v) for r, v in left_nonzero.items()]
        left_records.append((1, 0, left[0]))
        for zero, r, (grade, word) in left_records:
            hull, cuts = spare if zero else ordinary
            if not hull:
                continue
            x = -r % p
            center, h, suffix = hull[bisect_right(cuts, x)]
            digit = x - center
            candidate = grade + h + digit * digit
            work["envelope queries"] += 1
            if candidate < best[0]:
                best = candidate, (*word, digit, *suffix)
    assert any(best[1]) and energy(best[1]) == best[0] and dot(powers, best[1]) % p == 0
    return best, work


def arc_rigidity_control():
    # Use the actual order-16 native row at p=17. The three-site cube has
    # one double score, while its other subword scores remain distinct.
    p, powers = 17, tuple(pow(3, i, 17) for i in range(8))
    search = {frozenset((a, -a % p)): i for i, a in enumerate(powers)}
    sites = [search[frozenset((a, -a % p))] for a in (1, 2, 3)]
    assert len(set(sites)) == 3
    reference = [x for x in SplitBall(p, powers, 3).fiber(0, 3) if any(x)]
    assert min(map(energy, reference)) == 3
    sums = Counter((i + 2 * j + 3 * k) for i in (0, 1) for j in (0, 1) for k in (0, 1))
    assert sums == {i: 1 + (i == 3) for i in range(7)}
    print(f"p=17 first-shell packed arc: sites={sites}, lengths=(1,2,3), doubled key=3")


def replay(n, p, omega):
    powers = tuple(pow(omega, i, p) for i in range(n))
    ceiling = min(map(energy, native_rows(p, powers)))
    result, work = solve(p, powers, ceiling)
    if n <= 16:
        words = [
            x for x in SplitBall(p, powers, result[0]).fiber(0, result[0]) if any(x)
        ]
        assert result[1] in words and all(energy(x) == result[0] for x in words)
    else:
        assert result[0] == 4
    assert result[0] <= ceiling
    print(
        f"n={n} p={p} incumbent={ceiling} optimal={result[0]} witness={result[1]} work={dict(work)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--large", action="store_true")
    args = parser.parse_args()
    arc_rigidity_control()
    replay(*(64, 67073, 1266) if args.large else (16, 47809, 21588))
