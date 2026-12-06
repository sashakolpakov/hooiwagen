"""Exact budgeted search on unions of rotated native LLL-row supports.

Only n, p and omega determine the anchors. A seeded rule selects the charts.
A node-budget abort leaves a chart undecided. The optional independent lower
check runs after every chart trial is finished. Requires python-flint.

The degree-128 fixture was previously studied. Unshifted anchor pairs were
tried first. The first rotated-pair experiment used seed 0 and the half-degree
pool of largest supports. Its improvements occurred at trials 4 and 28.
The default 64-trial replay budget was chosen after observing those trials.
"""
import argparse
import json
from math import isqrt
from random import Random

from flint import fmpz, fmpz_mat

from multiplicative_gaussian_replay import check_small_native_shells, energy, evaluate
from native_support_descent import acquire_anchors


def native_normal_form(weights, p, bound):
    """Recover the entire native lattice satisfying the certified zero equations."""
    s = len(weights)
    inv = pow(weights[0], -1, p)
    normalized = [w * inv % p for w in weights]
    dual = fmpz_mat([normalized] + [[p * int(i == j) for i in range(s)] for j in range(1, s)])
    reduced = dual.lll(delta=0.99, eta=0.51, gram="exact")
    assert abs(reduced.det()) == p ** (s - 1)
    dual_rows = [list(map(int, row)) for row in reduced.tolist()]
    assert all(all((z - row[0] * w) % p == 0 for z, w in zip(row, normalized))
               for row in dual_rows)
    inverse = p * reduced.inv().transpose()
    native = fmpz_mat([[int(x) for x in row] for row in inverse.tolist()])
    pairing = reduced * native.transpose()
    assert all(pairing[i, j] == p * int(i == j) for i in range(s) for j in range(s))
    rows = [row for row, z in zip(native.tolist(), dual_rows) if bound * energy(z) >= p * p]
    if not rows:
        return []
    matrix = fmpz_mat(rows)
    basis, transform = matrix.lll(delta=0.99, eta=0.51, gram="exact", transform=True)
    assert abs(transform.det()) == 1 and transform * matrix == basis
    return [list(map(int, row)) for row in basis.tolist()]


def gram_minors(rows):
    """Compute GS numerators and leading Gram determinants without fractions."""
    matrix = fmpz_mat(rows)
    gram = [list(map(int, row)) for row in (matrix * matrix.transpose()).tolist()]
    minors = [1]
    for k in range(len(rows)):
        pivot = gram[k][k]
        previous = minors[-1]
        assert pivot > 0
        minors.append(pivot)
        for i in range(k + 1, len(rows)):
            for j in range(k + 1, i + 1):
                numerator = pivot * gram[i][j] - gram[i][k] * gram[j][k]
                assert numerator % previous == 0
                gram[i][j] = numerator // previous
    return gram, minors


def sphere(rows, bound, limit):
    """Return the first nonzero hit, actual node count, and whether the budget ran out."""
    if not rows:
        return None, 1, False
    gram, minors = gram_minors(rows)
    rank = len(rows)
    coefficients = [0] * rank
    nodes = 0

    class BudgetReached(Exception):
        pass

    def visit(j, spent):
        nonlocal nodes
        if nodes == limit:
            raise BudgetReached
        nodes += 1
        if j < 0:
            return tuple(coefficients) if spent else None
        # spent is the tail energy multiplied by minors[j+1]. One step
        # changes that denominator to minors[j], keeping every radius exact.
        det = minors[j + 1]
        previous = minors[j]
        shift = sum(coefficients[i] * gram[i][j] for i in range(j + 1, rank))
        radius = isqrt((bound * det - spent) * previous)
        lo, hi = -((radius + shift) // det), (radius - shift) // det
        left = -shift // det
        right = left + 1
        while left >= lo or right <= hi:
            if right > hi or (left >= lo and abs(det * left + shift) <= abs(det * right + shift)):
                value = left
                left -= 1
            else:
                value = right
                right += 1
            coefficients[j] = value
            numerator = previous * spent + (det * value + shift) ** 2
            assert numerator % det == 0
            hit = visit(j - 1, numerator // det)
            if hit is not None:
                return hit
        return None

    try:
        hit = visit(rank - 1, 0)
    except BudgetReached:
        return None, nodes, True
    if hit is None:
        return None, nodes, False
    word = [sum(x * y for x, y in zip(hit, column)) for column in zip(*rows)]
    assert 0 < energy(word) <= bound
    return word, nodes, False


def charts(anchors, n, trials, seed):
    mask = (1 << n) - 1
    yield mask, {"full_support": True}
    rng = Random(seed)
    pool = sorted(anchors, key=lambda a: -a[2].bit_count())[:max(16, n // 2)]
    for _ in range(trials):
        a, b = rng.sample(pool, 2)
        k = rng.randrange(n)
        rotated = ((b[2] << k) | (b[2] >> (n - k))) & mask
        yield a[2] | rotated, {"anchor_rows": [list(a[:2]), list(b[:2])], "rotation": k}


def run(n, p, omega, trials, node_limit, seed, audit):
    if n < 4 or n & (n - 1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("expected dyadic n >= 4, a split odd prime and a root of order 2n")
    if trials < 0 or node_limit < 1:
        raise ValueError("expected nonnegative trials and a positive node budget")
    powers = [pow(omega, i, p) for i in range(n)]
    anchors = acquire_anchors(n, p, powers)
    best = min(a[3] for a in anchors if a[4] == 0)
    baseline = best
    events = []
    seen = set()
    counts = {"anchor_lll_calls": 2, "input_rows": len(anchors), "charts_generated": 0,
              "duplicate_masks": 0, "dual_lll_calls": 0, "native_lll_calls": 0,
              "native_rows_scored": 0, "sphere_nodes": 0, "sphere_aborts": 0,
              "sphere_exhaustions": 0, "sphere_hits": 0}
    for trial, (mask, origin) in enumerate(charts(anchors, n, trials, seed)):
        counts["charts_generated"] += 1
        if mask in seen:
            counts["duplicate_masks"] += 1
            continue
        seen.add(mask)
        sites = [i for i in range(n) if mask & (1 << i)]
        cap = min(n, best - 1) if p < (1 << n) else best - 1
        rows = native_normal_form([powers[i] for i in sites], p, cap)
        counts["dual_lll_calls"] += 1
        counts["native_lll_calls"] += int(bool(rows))
        counts["native_rows_scored"] += len(rows)

        def record(local_word, source):
            nonlocal best
            word = [0] * n
            for i, z in zip(sites, local_word):
                word[i] = z
            value = energy(word)
            assert 0 < value <= cap and value < best and evaluate(word, omega, p) == 0
            best = value
            events.append({"trial": trial, **origin, "sites": sites, "residual_rank": len(rows),
                           "source": source, "energy": best, "word": word})

        if rows:
            shortest = min(rows, key=energy)
            if energy(shortest) <= cap:
                record(shortest, "restricted_lll_row")
        hit, nodes, aborted = sphere(rows, min(cap, best - 1), node_limit)
        counts["sphere_nodes"] += nodes
        counts["sphere_aborts"] += int(aborted)
        counts["sphere_exhaustions"] += int(not aborted and hit is None)
        counts["sphere_hits"] += int(hit is not None)
        if hit is not None:
            record(hit, "sphere")
    result = {"input": [n, p, omega], "seed": seed, "pair_trials": trials,
              "node_limit_per_chart": node_limit, "anchor_best": baseline, "best": best,
              "counts": counts, "improvements": events}
    if audit:
        # This check supplies neither a search cap nor a stopping rule.
        lower = check_small_native_shells(n, p, omega, min(5, best - 1))
        result["independent_lower_check"] = lower
        result["certified_global_minimum"] = best if lower["lower_bound"] == best else None
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=int, metavar="INT", nargs="*", help="n p omega")
    parser.add_argument("--trials", type=int, default=64, help="rotated pairs after the full chart")
    parser.add_argument("--nodes", type=int, default=4096, help="per-chart sphere node budget")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--audit", action="store_true", help="check below the best original energy, up to 5")
    args = parser.parse_args()
    if len(args.native) not in (0, 3):
        parser.error("supply n p omega, or omit for the degree-128 fixture")
    print(json.dumps(run(*(args.native or [128, 4294968833, 3579871529]), trials=args.trials,
                         node_limit=args.nodes, seed=args.seed, audit=args.audit), indent=2))
