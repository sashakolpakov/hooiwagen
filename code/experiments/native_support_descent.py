"""Search for a strict improvement on supports from one or two reduced basis rows.

The only mathematical inputs are n, p, and omega. An optional independent
small-shell check runs after witness discovery. Requires python-flint.
"""

import argparse
from itertools import combinations
import json
from math import comb, isqrt

from flint import fmpz, fmpz_mat

from multiplicative_gaussian_replay import check_small_native_shells, energy, evaluate


def acquire_anchors(n, p, powers):
    # In row HNF, the first n-1 coordinates are free and the last pays the syndrome.
    last_inverse = pow(powers[-1], -1, p)
    native = [[int(i == j) for j in range(n - 1)] + [(-powers[i] * last_inverse) % p]
              for i in range(n - 1)] + [[0] * (n - 1) + [p]]
    embedded = [[int(i == j) for j in range(n)] + [powers[i]] for i in range(n)]
    embedded.append([0] * n + [p])
    anchors = []
    for name, rows in (("native", native), ("embedded", embedded)):
        basis = fmpz_mat(rows)
        reduced, change = basis.lll(delta=0.75, eta=0.51, gram="exact", transform=True)
        assert abs(change.det()) == 1 and change * basis == reduced
        for index, row in enumerate(reduced.tolist()):
            word = tuple(map(int, row[:n]))
            if not any(word):
                continue
            syndrome = 0 if name == "native" else int(row[-1])
            assert sum(a * b for a, b in zip(word, powers)) % p == syndrome % p
            mask = sum(1 << i for i, coefficient in enumerate(word) if coefficient)
            anchors.append((name, index, mask, energy(word), syndrome % p))
    return anchors


def support_charts(anchors, n):
    """Deduplicate signed-rotation-equivalent supports, prioritizing small unions."""
    all_bits = (1 << n) - 1
    charts = []
    seen = set()

    def insert(mask, parents):
        rotated = mask
        smallest = mask
        for _ in range(1, n):
            rotated = ((rotated << 1) & all_bits) | (rotated >> (n - 1))
            smallest = min(smallest, rotated)
        if smallest not in seen:
            seen.add(smallest)
            charts.append((len(parents), mask.bit_count(), parents, mask))

    for i, row in enumerate(anchors):
        insert(row[2], (i,))
    for i, j in combinations(range(len(anchors)), 2):
        insert(anchors[i][2] | anchors[j][2], (i, j))
    return sorted(charts)


def zero_equations(powers, p, bound):
    """Every eligible integral x satisfies z*x=0 for each returned row z."""
    dimension = len(powers)
    inv = pow(powers[0], -1, p)
    normalized = [v * inv % p for v in powers]
    # Rows generate p Z^dimension + Z normalized, whose first entry is 1.
    rows = [normalized] + [[p * int(i == j) for i in range(dimension)]
                           for j in range(1, dimension)]
    reduced = fmpz_mat(rows).lll(delta=0.99, eta=0.51, gram="exact")
    equations = []
    for row in reduced.tolist():
        z = list(map(int, row))
        if bound * energy(z) < p * p:
            assert all((value - z[0] * w) % p == 0 for value, w in zip(z, normalized))
            equations.append(z)
    return equations


def price(powers, p, bound, equations):
    """Enumerate physical free coordinates, then recover pivot coordinates exactly."""
    dimension = len(powers)
    pivots = []
    rows = []
    denominator = 1
    if equations:
        echelon, denom, rank = fmpz_mat(equations).rref()
        assert rank == len(equations)
        denominator = int(denom)
        rows = [list(map(int, row)) for row in echelon.tolist()]
        pivots = [next(i for i, value in enumerate(row) if value) for row in rows]
        assert all(row[i] == denominator * int(j == k)
                   for j, row in enumerate(rows) for k, i in enumerate(pivots))
    free = [i for i in range(dimension) if i not in pivots]
    word = [0] * dimension
    nodes = 0
    leaves = 0

    def visit(level, used):
        nonlocal nodes, leaves
        nodes += 1
        if level == len(free):
            leaves += 1
            if not used:
                return None
            total = used
            for pivot, row in zip(pivots, rows):
                numerator = -sum(row[i] * word[i] for i in free)
                if numerator % denominator:
                    return None
                word[pivot] = numerator // denominator
                total += word[pivot] ** 2
                if total > bound:
                    return None
            if sum(z * w for z, w in zip(word, powers)) % p == 0:
                return tuple(word)
            return None
        index = free[level]
        radius = isqrt(bound - used)
        for value in range(-radius, radius + 1):
            word[index] = value
            hit = visit(level + 1, used + value * value)
            if hit is not None:
                return hit
        return None

    witness = visit(0, 0)
    return witness, nodes, leaves


def certify_through_three(n, p, powers, charts, anchors, max_free):
    """Cover every three-site support up to rotation by independently priced charts."""
    # (0, a, b) has cyclic gaps a, b-a, n-b. Moving the first site rotates these gaps.
    classes = {}
    triple_bit = {}
    for a, b in combinations(range(1, n), 2):
        gaps = (a, b - a, n - b)
        key = min(gaps, (gaps[1], gaps[2], gaps[0]), (gaps[2], gaps[0], gaps[1]))
        index = classes.setdefault(key, len(classes))
        triple_bit[a, b] = 1 << index
    missing = (1 << len(classes)) - 1
    counts = {"triple_orbits": len(classes), "candidate_masks_scored": 0,
              "triple_incidences_scored": 0, "greedy_scores": 0, "support_lll_calls": 0,
              "over_dimension_cap": 0, "pivot_tree_nodes": 0, "pivot_leaves": 0}
    cover = []
    # Try smaller supports first, then all remaining acquired supports if needed.
    size_cutoff = max(3, 2 * max_free)
    for small in (True, False):
        candidates = []
        for _, size, parents, mask in charts:
            if size < 3 or (size <= size_cutoff) != small:
                continue
            sites = [i for i in range(n) if mask & (1 << i)]
            covered = 0
            for i, j, k in combinations(sites, 3):
                covered |= triple_bit[j - i, k - i]
            counts["candidate_masks_scored"] += 1
            counts["triple_incidences_scored"] += comb(size, 3)
            candidates.append((covered, sites, parents))
        while missing and candidates:
            counts["greedy_scores"] += len(candidates)
            best = max(range(len(candidates)),
                       key=lambda i: (candidates[i][0] & missing).bit_count())
            covered, sites, parents = candidates.pop(best)
            gain = (covered & missing).bit_count()
            if not gain:
                break
            weights = [powers[i] for i in sites]
            equations = zero_equations(weights, p, 3)
            counts["support_lll_calls"] += 1
            free = len(sites) - len(equations)
            if free > max_free:
                counts["over_dimension_cap"] += 1
                continue
            hit, nodes, leaves = price(weights, p, 3, equations)
            counts["pivot_tree_nodes"] += nodes
            counts["pivot_leaves"] += leaves
            if hit is not None:
                word = [0] * n
                for i, value in zip(sites, hit):
                    word[i] = value
                assert 0 < energy(word) <= 3 and sum(a * b for a, b in zip(word, powers)) % p == 0
                return {"certified_through_three": False, "shorter_word": word, "counts": counts}
            missing &= ~covered
            cover.append({"anchor_rows": [list(anchors[i][:2]) for i in parents],
                          "sites": sites, "free_coordinates": free, "new_orbits": gain})
        if not missing:
            break
    return {"certified_through_three": not missing, "missing_orbits": missing.bit_count(),
            "cover": cover, "counts": counts}


def run(n, p, omega, max_free=None, audit=False, coverage_audit=False):
    if n < 4 or n & (n - 1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("expected dyadic n >= 4, a split odd prime and a root of order 2n")
    if max_free is None:
        max_free = (n - 1).bit_length()
    if max_free < 0:
        raise ValueError("max_free must be nonnegative")
    powers = [pow(omega, i, p) for i in range(n)]
    anchors = acquire_anchors(n, p, powers)
    native_best = min(a[3] for a in anchors if a[0] == "native")
    baseline = min(a[3] for a in anchors if a[4] == 0)
    # Two binary words have the same syndrome if 2^n > p; their difference has energy <= n.
    bound = min(baseline - 1, n) if p < (1 << n) else baseline - 1
    charts = support_charts(anchors, n)
    counts = {"anchor_rows": len(anchors), "anchor_lll_calls": 2,
              "single_and_pair_supports_generated": len(anchors) * (len(anchors) + 1) // 2,
              "distinct_support_orbits": len(charts), "support_lll_calls": 0,
              "priced": 0, "over_dimension_cap": 0, "pivot_tree_nodes": 0, "pivot_leaves": 0}
    result = {"input": [n, p, omega], "native_basis_best": native_best, "anchor_best": baseline,
              "search_bound": bound, "max_free": max_free, "counts": counts, "improvement": None}
    for _, size, parents, mask in charts:
        sites = [i for i in range(n) if mask & (1 << i)]
        weights = [powers[i] for i in sites]
        equations = zero_equations(weights, p, bound)
        counts["support_lll_calls"] += 1
        free = size - len(equations)
        if free > max_free:
            counts["over_dimension_cap"] += 1
            continue
        hit, nodes, leaves = price(weights, p, bound, equations)
        counts["priced"] += 1
        counts["pivot_tree_nodes"] += nodes
        counts["pivot_leaves"] += leaves
        if hit is None:
            continue
        word = [0] * n
        for i, value in zip(sites, hit):
            word[i] = value
        q = energy(word)
        assert 0 < q <= bound < baseline and evaluate(word, omega, p) == 0
        assert all(sum(x * y for x, y in zip(row, hit)) == 0 for row in equations)
        result["improvement"] = {"energy": q, "word": word, "sites": sites,
                                 "anchor_rows": [list(anchors[i][:2]) for i in parents],
                                 "zero_forms": equations, "free_coordinates": free,
                                 "local_nodes": nodes, "local_leaves": leaves}
        if audit:
            lower = check_small_native_shells(n, p, omega, min(7, q - 1))
            result["independent_lower_check"] = lower
            result["certified_global_minimum"] = q if lower["lower_bound"] == q else None
        if coverage_audit and q == 4:
            coverage = certify_through_three(n, p, powers, charts, anchors, max_free)
            result["coverage_audit"] = coverage
            if coverage["certified_through_three"]:
                result["certified_global_minimum"] = q
        break
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=int, nargs="*", metavar="INT", help="n p omega")
    parser.add_argument("--max-free", type=int, help="maximum priced residual dimension")
    parser.add_argument("--audit", action="store_true", help="independently check energies below the hit, up to 7")
    parser.add_argument("--coverage-audit", action="store_true",
                        help="after an energy-4 hit, price acquired supports to cover all three-site words")
    args = parser.parse_args()
    if len(args.native) not in (0, 3):
        parser.error("supply n p omega, or omit for the degree-64 fixture")
    print(json.dumps(run(*(args.native or [64, 67073, 1266]), max_free=args.max_free,
                         audit=args.audit, coverage_audit=args.coverage_audit), indent=2))
