"""Rank homogeneous carrier directions without an input witness or energy cap.

Each result includes the first omitted squared projection length at every
depth. Its ceiling is a lower bound for original integer energies of words
first lost there. Run python3 experiments/native_ranked_flags.py.
"""

import argparse
import heapq
import json
from collections import Counter
from itertools import count
from math import ceil, gcd, lcm

from native_binary_row_slicing import gauss_basis, precompute_residuals
from native_centered_gauss import order_menu, reading_basis
from native_interval_inverse import dot
from native_interval_progressions import centered


def primitive_rays(aa, ab, cc, stats):
    """Exactly ordered primitive rays a*u+b*v for a Gauss-reduced binary basis."""
    # A common scale permits integral heap keys in every single parent.
    den = lcm(aa.denominator, ab.denominator, cc.denominator)
    A, D, C = (int(x * den) for x in (aa, ab, cc))
    assert A <= C and 2 * abs(D) <= A
    yield aa, 1, 0
    heap = []

    def push(a, b, delta):
        heapq.heappush(heap, (A*a*a + 2*D*a*b + C*b*b, b, a, delta))

    def insert_next(b):
        left = -b*D // A
        push(left, b, -1)
        push(left+1, b, 1)

    largest = 1
    insert_next(largest)
    while True:
        cost, b, a, delta = heapq.heappop(heap)
        stats["binary_heap_pops"] += 1
        push(a + delta, b, delta)
        # The minimum for b+1 is strictly larger than that for b:
        # (2b+1)(C-D²/A) exceeds the rounding correction A/4.
        if b == largest:
            largest += 1
            insert_next(largest)
        if gcd(abs(a), b) == 1:
            yield aa * cost / A, a, b


def children(step, tag, row, multiplier, normal, norm, p, stats):
    unconstrained = tag is None and multiplier != 0
    modulus = 1 if unconstrained else p
    s = 0 if tag is None else centered(multiplier * tag, p)
    drift = dot(row, step)
    u, v, aa, ab, cc = gauss_basis(modulus, s, dot(step, step), drift, norm)
    stats["gauss_reductions"] += 1
    for cost, a, b in primitive_rays(aa, ab, cc, stats):
        z, y = a*u[0] + b*v[0], a*u[1] + b*v[1]
        correction = y - z*drift
        physical = tuple(z*x + correction*t for x, t in zip(step, normal))
        assert dot(physical, physical) == cost
        if unconstrained:
            newtag = y * pow(multiplier, -1, p) % p
        elif tag is None:
            newtag = None
        else:
            newtag = z * tag % p
        # The common prefix image determines the primitive generator up to sign.
        if next(x for x in physical if x) < 0:
            physical = tuple(-x for x in physical)
            if newtag is not None:
                newtag = -newtag % p
        yield cost, physical, newtag


def ranked_flag(weights, schedule, p, order, width):
    assert width >= 1
    rows = precompute_residuals([schedule[i] for i in order])
    _, multiplier, normal, _ = rows[0]
    active = [
        (normal, pow(multiplier, -1, p)) if multiplier
        else (tuple(p * x for x in normal), None)
    ]
    stats = Counter()
    bounds = []
    for row, multiplier, normal, norm in rows[1:]:
        heap = []
        serial = count()

        def advance(stream):
            cost, physical, tag = next(stream)
            heapq.heappush(heap, (cost, next(serial), physical, tag, stream))

        for step, tag in active:
            advance(children(step, tag, row, multiplier, normal, norm, p, stats))
        selected = {}
        while True:
            cost, _, physical, tag, stream = heapq.heappop(heap)
            if physical in selected:
                stats["duplicate_rays"] += 1
                assert selected[physical] == tag
            elif len(selected) == width:
                bounds.append(cost)
                break
            else:
                selected[physical] = tag
            advance(stream)
        active = list(selected.items())

    word = tuple(int(x) for x in active[0][0])
    assert word == active[0][0] and any(word) and dot(word, weights) % p == 0
    q = dot(word, word)
    lower = min(q, min(map(ceil, bounds)))
    return {
        "energy": q, "word": word, "provable_lower": lower,
        "certified": lower == q,
        "first_discard": [[x.numerator, x.denominator] for x in bounds],
        "work": dict(stats),
    }


def replay(n, p, omega, widths):
    weights, sched = reading_basis(n, p, omega)
    out = []
    for width in widths:
        records = []
        for name, ix in order_menu(n):
            result = ranked_flag(weights, sched, p, ix, width)
            records.append({"order": name, **result})
        best = min(records, key=lambda r: r["energy"])
        lower = max(r["provable_lower"] for r in records)
        out.append({
            "width": width, "histogram": dict(sorted(Counter(r["energy"] for r in records).items())),
            "best": {k: best[k] for k in ("order", "energy", "word")},
            "combined_lower": lower, "combined_exact": lower == best["energy"],
            "orders": records,
        })
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instance", nargs=3, type=int, default=(16, 1153, 194))
    parser.add_argument("--widths", nargs="+", type=int, default=(1, 2, 4))
    args = parser.parse_args()
    print(json.dumps(replay(*args.instance, args.widths), indent=2))
