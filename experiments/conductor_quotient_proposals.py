"""Compare exact quotient minima and quotient LLL rows at the actual conductor split.

For each native LLL row a, take the half-field line Q(X^2)a. Integer projected
LLL gives a saturated kernel and lifts of every proposed quotient vector. The
projected minimum control enumerates the full shortest shell exactly. Each
proposal gets its own exact affine fiber search through the input incumbent.
Use --audit-global for the independent original-lattice minimum certificate.
"""
import argparse
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, lcm
import json

from flint import fmpz, fmpz_mat
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from multiplicative_gaussian_replay import rotate
from native_support_sphere import sphere

DEFAULT_N = 32
DEFAULT_P = 79228162514264337593544297601
DEFAULT_OMEGA = 10036722331269305444635444603


def rows_to_ints(matrix):
    return [list(map(int, row)) for row in matrix.tolist()]


def gram_matrix(rows):
    matrix = fmpz_mat(rows)
    return rows_to_ints(matrix * matrix.transpose())


def gram_minors(gram):
    """Fraction-free Gram--Schmidt data for an independent row family."""
    data = [row[:] for row in gram]
    minors = [1]
    for j in range(len(data)):
        pivot = data[j][j]
        assert pivot > 0
        old = minors[-1]
        minors.append(pivot)
        for i in range(j + 1, len(data)):
            for h in range(j + 1, i + 1):
                val = pivot * data[i][h] - data[i][j] * data[h][j]
                data[i][h], rem = divmod(val, old)
                assert rem == 0
    return data, minors


def shortest_coefficients(gram, cap, affine=False):
    """All nonzero minimizers through cap. In affine mode the last coefficient is one."""
    data, minors = gram_minors(gram)
    r = len(data)
    c = [0] * r
    ans = []
    nodes = 0
    best = cap

    def visit(j, spent):
        nonlocal nodes, best, ans
        if spent > best * minors[j + 1]:
            return
        nodes += 1
        if j < 0:
            if spent > 0:
                if spent < best:
                    best, ans = spent, []
                ans.append(tuple(c))
            return
        det, prev = minors[j + 1], minors[j]
        shift = sum(c[l] * data[l][j] for l in range(j + 1, r))
        rad = isqrt((best * det - spent) * prev)
        lo, hi = -((rad + shift) // det), (rad - shift) // det
        for v in range(lo, hi + 1):
            c[j] = v
            numerator = prev * spent + (det * v + shift) ** 2
            sub, rem = divmod(numerator, det)
            assert rem == 0
            visit(j - 1, sub)

    if affine:
        c[-1] = 1
        visit(r - 2, minors[r])
    else:
        visit(r - 1, 0)
    return ans, nodes


def combination(c, rows):
    return tuple(sum(x * y for x, y in zip(c, col)) for col in zip(*rows))


def projection(rows, seed, d):
    n = len(seed)
    anchor = fmpz_mat([rotate(seed, j * (n // d)) for j in range(d)])
    basis = fmpz_mat(rows)
    gram = anchor * anchor.transpose()
    correction = basis * anchor.transpose() * gram.inv() * anchor
    scale = lcm(*(int(v.denominator) for v in correction.entries()))
    integral = basis * scale - fmpz_mat([[int(v * scale) for v in row]
                                         for row in correction.tolist()])
    projected, unimodular = integral.lll(transform=True)
    assert projected == unimodular * integral and abs(unimodular.det()) == 1
    kernel, image, lift = [], [], []
    for u, v in zip(rows_to_ints(projected), rows_to_ints(unimodular * basis)):
        if any(u):
            image.append(u)
            lift.append(v)
        else:
            kernel.append(v)
    assert len(kernel) == d and len(image) == n - d
    reduced, change = fmpz_mat(kernel).lll(transform=True)
    assert reduced == change * fmpz_mat(kernel) and abs(change.det()) == 1
    return rows_to_ints(reduced), image, lift, scale


def orbit(v, d):
    step = len(v) // d
    return min(rotate(v, j * step) for j in range(2 * d))


def price(proposals, image, lift, kernel, d, scale, cap, p, omega):
    seen = set()
    winners = []
    counted = 0
    for j, c in enumerate(proposals):
        u = combination(c, image)
        key = orbit(u, d)
        if key in seen:
            continue
        seen.add(key)
        v = combination(c, lift)
        affine_rows = kernel + [list(v)]
        coeffs, nodes = shortest_coefficients(gram_matrix(affine_rows), cap, affine=True)
        counted += nodes
        if coeffs:
            word = combination(coeffs[0], affine_rows)
            assert evaluate(word, omega, p) == 0 and 0 < energy(word) <= cap
            winners.append({"proposal": j, "energy": energy(word),
                            "projection": str(Fraction(energy(u), scale ** 2)),
                            "witness": word})
    return {"proposals": len(proposals), "orbits": len(seen),
            "fiber_nodes": counted, "hits": winners}


def run(n, p, omega, direction_degree=None, global_audit=False):
    if n < 4 or n & (n - 1) or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("Require a dyadic degree and an odd split prime with primitive root.")
    d = direction_degree or n // 2
    if not 1 <= d < n or n % d:
        raise ValueError("The direction field degree must properly divide n.")
    rows = reduce_rows(native_basis(n, p, omega), .99)
    cap = min(map(energy, rows))
    report = []
    best = cap
    for i, seed in enumerate(rows):
        kernel, image, lift, scale = projection(rows, seed, d)
        pure, pure_nodes = shortest_coefficients(gram_matrix(kernel), cap)
        pure_min = energy(combination(pure[0], kernel)) if pure else None
        gram = gram_matrix(image)
        content = gcd(*(x for row in gram for x in row))
        primitive = [[x // content for x in row] for row in gram]
        rank = len(image)
        minima, nodes = shortest_coefficients(primitive, min(primitive[j][j] for j in range(rank)))
        assert minima
        shortest = energy(combination(minima[0], image))
        assert all(energy(combination(c, image)) == shortest for c in minima)
        attain = price(minima, image, lift, kernel, d, scale, cap, p, omega)
        lll = price([tuple(int(h == j) for j in range(rank)) for h in range(rank)],
                    image, lift, kernel, d, scale, cap, p, omega)
        best = min([best, pure_min if pure else cap] +
                   [hit["energy"] for answer in (attain, lll) for hit in answer["hits"]])
        report.append({"direction": i, "kernel_rank": d, "quotient_rank": rank,
                       "quotient_minimum": str(Fraction(shortest, scale ** 2)),
                       "quotient_svp_nodes": nodes, "pure_nodes": pure_nodes,
                       "pure_minimum_through_cap": pure_min, "quotient_minimizers": attain,
                       "quotient_basis": lll})
    counts = {}
    for group in ("quotient_minimizers", "quotient_basis"):
        costs = Counter(hit["energy"] for rec in report for hit in rec[group]["hits"])
        counts[group] = {"best_including_seed": min([cap] + list(costs)),
                         "lift_energies": dict(sorted(costs.items())),
                         "orbits": sum(rec[group]["orbits"] for rec in report),
                         "fiber_nodes": sum(rec[group]["fiber_nodes"] for rec in report)}
    out = {"input": [n, p, omega], "direction_degree": d, "lll_incumbent": cap,
           "best": best, "counts": counts, "directions": report}
    if global_audit:
        word, nodes, aborted = sphere(rows, best - 1, None)
        out["global_audit"] = {"through": best - 1, "nodes": nodes,
                               "shorter_word": word, "aborted": aborted,
                               "certified": word is None and not aborted}
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, default=DEFAULT_N)
    ap.add_argument("--p", type=int, default=DEFAULT_P)
    ap.add_argument("--omega", type=int, default=DEFAULT_OMEGA)
    ap.add_argument("--degree", type=int)
    ap.add_argument("--audit-global", action="store_true")
    args = ap.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.degree, args.audit_global), indent=2))
