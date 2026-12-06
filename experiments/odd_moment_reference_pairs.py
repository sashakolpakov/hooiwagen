"""Exact two-reference rational-span plus one-edit finite replay.

Run with python3 experiments/odd_moment_reference_pairs.py.
Uses only input-generated references from odd_moment_reference_search.py.
All scalar/pair zero-edit and individual one-edit controls precede joint search.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt
from time import perf_counter

import odd_moment_reference_search as source


def primitive(g):
    divisor = gcd(*g)
    sign = 1 if next(a for a in g if a) > 0 else -1
    return tuple(sign * a // divisor for a in g)


def pivots(g, h, excluded=-1):
    first = next((i for i in range(len(g)) if i != excluded and (g[i] or h[i])), None)
    if first is None:
        return None
    second = next(
        (
            j
            for j in range(len(g))
            if j != excluded and g[first] * h[j] - g[j] * h[first]
        ),
        None,
    )
    return None if second is None else (first, second)


def physical_grid(g, h, indices, bound, work):
    i, j = indices
    determinant = g[i] * h[j] - g[j] * h[i]
    assert determinant
    radius = isqrt(bound)
    for u, v in product(range(-radius, radius + 1), repeat=2):
        work["grid_points"] += 1
        if u * u + v * v > bound:
            continue
        a = Fraction(u * h[j] - v * h[i], determinant)
        b = Fraction(g[i] * v - g[j] * u, determinant)
        base = tuple(a * x + b * y for x, y in zip(g, h))
        assert base[i] == u and base[j] == v
        yield a, b, base


def zero_price(g, h, weights, p, bound, work):
    best = None
    for a, b, base in physical_grid(g, h, pivots(g, h), bound, work):
        if any(x.denominator != 1 for x in base):
            continue
        word = tuple(map(int, base))
        q = source.energy(word)
        if 0 < q <= bound and source.syndrome(word, weights, p) == 0:
            work["verified_zero_hits"] += 1
            if best is None or q < source.energy(best[0]):
                best = word, a, b
    return best


def joint_price(g, h, weights, inverses, p, bound, work):
    """At most three row-basis grids; every possible edited row is covered."""
    original = pivots(g, h)
    assignments = defaultdict(list)
    for bad in range(len(g)):
        basis = original if bad not in original else pivots(g, h, bad)
        if basis is None:
            # Here e_bad belongs to span(g,h), so editing it adds no direction.
            work["rank_loss_edits_in_zero_control"] += 1
        else:
            assignments[basis].append(bad)
    assert len(assignments) <= 3
    work["pivot_grids"] += len(assignments)
    for basis, allowed in assignments.items():
        for a, b, base in physical_grid(g, h, basis, bound, work):
            fractional = [i for i, value in enumerate(base) if value.denominator != 1]
            if len(fractional) > 1:
                work["fractional_rejections"] += 1
                continue
            positions = fractional if fractional else allowed
            integer_base = tuple(
                int(value) if value.denominator == 1 else 0 for value in base
            )
            qbase, residue = (
                source.energy(integer_base),
                source.syndrome(integer_base, weights, p),
            )
            for bad in positions:
                if bad not in allowed:
                    continue
                qoutside = qbase - integer_base[bad] ** 2
                if qoutside > bound:
                    continue
                work["residue_queries"] += 1
                partial = (residue - integer_base[bad] * weights[bad]) % p
                digit = (-partial * inverses[bad] + p // 2) % p - p // 2
                q = qoutside + digit * digit
                if not 0 < q <= bound or Fraction(digit) == base[bad]:
                    continue
                word = integer_base[:bad] + (digit,) + integer_base[bad + 1 :]
                assert (
                    source.energy(word) == q and source.syndrome(word, weights, p) == 0
                )
                assert [j for j in range(len(g)) if Fraction(word[j]) != base[j]] == [
                    bad
                ]
                work["verified_joint_hits"] += 1
                yield word, a, b, bad


def menu(n, p, omega, mode, count):
    acquisition = Counter()
    weights, baseline, acquired = source.anchors(n, p, omega, acquisition)
    selected = {}
    for g, origin in acquired:
        if mode == "raw" and origin[0] not in ("native", "embedded"):
            continue
        if source.support(g) > 2:
            selected.setdefault(primitive(g), origin)
    pool = sorted(
        selected.items(), key=lambda item: (source.energy(item[0]), item[1], item[0])
    )[:count]
    inverses, work = tuple(pow(w, -1, p) for w in weights), Counter()
    individual, zero_best = baseline, baseline
    for g, _ in pool:
        if source.syndrome(g, weights, p) == 0:
            individual = min(individual, source.energy(g))
        for word, _, _ in source.repair_one(
            g, weights, inverses, p, baseline - 1, work
        ):
            individual = min(individual, source.energy(word))
    pairs = [
        (i, j)
        for i, j in combinations(range(len(pool)), 2)
        if pivots(pool[i][0], pool[j][0]) is not None
    ]
    for i, j in pairs:
        work["zero_pairs"] += 1
        hit = zero_price(pool[i][0], pool[j][0], weights, p, baseline - 1, work)
        if hit:
            zero_best = min(zero_best, source.energy(hit[0]))
    control, best, certificate = (
        min(individual, zero_best),
        min(individual, zero_best),
        None,
    )
    if control > 1:
        for i, j in pairs:
            work["joint_pairs"] += 1
            for word, a, b, bad in joint_price(
                pool[i][0], pool[j][0], weights, inverses, p, control - 1, work
            ):
                if source.energy(word) < best:
                    best, certificate = source.energy(word), (i, j, word, a, b, bad)
    return (
        n,
        p,
        omega,
        mode,
        len(pool),
        baseline,
        individual,
        zero_best,
        best,
        certificate,
        pool,
        weights,
        acquisition,
        work,
    )


def audit_small():
    """Any rational plane plus some coordinate axis spans Q^3: exhaustive audit."""
    tests = (
        ((1, 1, 0), (0, 1, 1), (1, 2, 4), 7),
        ((2, 1, 0), (0, 0, 1), (1, 2, 4), 7),  # fractional edited-coordinate baseline
        (
            (2, 1, 0),
            (0, 1, 2),
            (1, 3, 4),
            11,
        ),  # genuinely fractional reference coefficients
        ((1, 1, 1), (2, 1, 1), (1, 2, 4), 7),
    )  # rank-loss deletion already lies in the plane
    for g, h, weights, p in tests:
        work, bound = Counter(), 3
        hits = {
            word
            for word, _, _, _ in joint_price(
                g, h, weights, tuple(pow(w, -1, p) for w in weights), p, bound, work
            )
        }
        for _, _, base in physical_grid(g, h, pivots(g, h), bound, work):
            if all(x.denominator == 1 for x in base):
                word = tuple(map(int, base))
                if (
                    0 < source.energy(word) <= bound
                    and source.syndrome(word, weights, p) == 0
                ):
                    hits.add(word)
        truth = {
            word
            for word in product((-1, 0, 1), repeat=3)
            if 0 < source.energy(word) <= bound
            and source.syndrome(word, weights, p) == 0
        }
        assert hits == truth
    print(
        "PASS four exhaustive 3D controls: ordinary/fractional grids, forced fractional edit, rank-loss deletion"
    )


def main():
    started = perf_counter()
    audit_small()
    inputs = [(64, 67073, 1266)] + list(source.triples(64, 6))
    results = []
    print(
        "FIXED MENU: original64 input + first6 split primes; raw/augmented pools12; "
        "same-pool individual1-edit and pair0-edit controls before pair1-edit.",
        flush=True,
    )
    for triple in inputs:
        for mode in ("raw", "augmented"):
            result = menu(*triple, mode, 12)
            results.append(result)
            n, p, omega, mode, count, baseline, individual, zero_best, best = result[:9]
            print(
                f"SEARCH {(n, p, omega)} {mode}: refs={count}, rawNative={baseline}, "
                f"individual={individual}, pairZero={zero_best}, jointOne={best}, "
                f"work={dict(result[-1])}",
                flush=True,
            )
    search_seconds, hits = perf_counter() - started, 0
    aggregate = Counter()
    for result in results:
        aggregate.update(result[-1])
    for result in results:
        (
            n,
            p,
            omega,
            mode,
            count,
            baseline,
            individual,
            zero_best,
            best,
            certificate,
            pool,
            weights,
            acq,
            work,
        ) = result
        if certificate is None:
            continue
        hits += 1
        i, j, word, a, b, bad = certificate
        minimum, _, reference_work = source.independent_reference(n, p, weights)
        assert minimum is None or minimum <= best
        print(
            f"STRICT JOINT HIT {(n, p, omega)} {mode}: controls={min(individual, zero_best)} "
            f"-> {best}, independentMinimum={minimum}, refs={(pool[i][1], pool[j][1])}, "
            f"coefficients={(a, b)}, edit={bad}, "
            f"g={[(k, x) for k, x in enumerate(pool[i][0]) if x]}, "
            f"h={[(k, x) for k, x in enumerate(pool[j][0]) if x]}, "
            f"word={[(k, x) for k, x in enumerate(word) if x]}, referenceWork={dict(reference_work)}"
        )
    for n, p, omega in inputs:
        weights = tuple(pow(omega, i, p) for i in range(n))
        minimum, _, reference_work = source.independent_reference(n, p, weights)
        print(
            f"POST-SWEEP global reference {(n, p, omega)}: minimumThrough6={minimum}, "
            f"work={dict(reference_work)}"
        )
    print(
        f"PASS menus={len(results)}, strictJointHits={hits}, searchSeconds={search_seconds:.3f}, "
        f"totalSeconds={perf_counter() - started:.3f}, aggregate={dict(aggregate)}; finite declared menus only"
    )


if __name__ == "__main__":
    main()
