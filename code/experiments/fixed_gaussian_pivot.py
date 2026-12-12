"""Use one light native list and a fixed antipodal pair of pivot sites."""

import argparse
from collections import Counter
from math import isqrt

from congruence_dither_anchors import dot, energy, native_rows
from pivot_completed_native_join import side


def gaussian_pivots(p, i, cap):
    best = {}
    offers = 0
    for a in range(-isqrt(cap), isqrt(cap) + 1):
        radius = isqrt(cap - a * a)
        for b in range(-radius, radius + 1):
            if not (a or b):
                continue
            record = a * a + b * b, a, b
            r = (a + i * b) % p
            offers += 1
            if r not in best or record < best[r]:
                best[r] = record
    return sorted((h, r, a, b) for r, (h, a, b) in best.items()), offers


def complete(p, powers, incumbent):
    n = len(powers)
    m = n // 2
    i = powers[m]
    assert n % 2 == 0 and i * i % p == p - 1
    cap = energy(incumbent)
    work = Counter()
    index, _ = side(p, powers[1:m], cap // 2, work)
    work["distinct half keys"] = len(index)
    corrections, work["nonzero pivot offers"] = gaussian_pivots(p, i, cap)
    work["distinct pivot keys"] = len(corrections)
    max_light = (cap - 1) // 2
    best_grade, best = cap, None
    for r, (h, u) in index.items():
        if h > max_light or r > (-r) % p:
            continue
        work["light queries"] += 1
        for g, t, a, b in corrections:
            if h + g > best_grade:
                break
            # Since i^2 = -1, v's required key is i*(r + t).
            hit = index.get(i * (r + t) % p)
            work["pair lookups"] += 1
            if hit is None:
                continue
            j, v = hit
            grade = h + j + g
            if grade <= best_grade:
                f = (a, *u, b, *v)
                assert energy(f) == grade and dot(f, powers) % p == 0
                work["verified completions"] += 1
                if grade < best_grade or best is None:
                    best_grade, best = grade, f
    assert best is not None, "the nonzero pivot cover must reach the incumbent cap"
    return (best_grade, best), work


def run(n, p, omega, expected):
    powers = tuple(pow(omega, j, p) for j in range(n))
    incumbent = min(native_rows(p, powers), key=energy)
    result, work = complete(p, powers, incumbent)
    assert result[0] == expected and any(result[1])
    support = [(j, a) for j, a in enumerate(result[1]) if a]
    print(
        f"n={n} p={p} ceiling={energy(incumbent)} minimum={result[0]} support={support} work={dict(work)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", choices=("47809", "67073", "6394600193"))
    args = parser.parse_args()
    for case in (
        (16, 47809, 21588, 8),
        (64, 67073, 1266, 4),
        (128, 6394600193, 2277866849, 5),
    ):
        if not args.fixture or int(args.fixture) == case[1]:
            run(*case)
