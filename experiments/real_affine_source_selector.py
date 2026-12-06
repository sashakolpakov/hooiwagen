"""Price native real-affine sources g=u+X in exact energy order.

The fixture and source-energy cap were selected after exploratory trials. The
search uses only n, p, omega, the cap and the dyadic modulus. A separate native
sphere check runs after all sources have been priced. Requires python-flint and
the dependencies of conductor_projection_cover.
"""

import argparse
import json
from collections import Counter

from flint import fmpq_mat, fmpz, fmpz_mat, fmpz_poly

from conductor_projection_cover import list_coefficients
from conductor_quotient_proposals import combination, gram_matrix, rows_to_ints, shortest_coefficients
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from multiplicative_gaussian_replay import rotate
from native_support_sphere import sphere


def real_prime_basis(n, p, omega):
    """A reduced physical basis for the real evaluation ideal at omega+omega^-1."""
    rows = [[p] + [0] * (n - 1)]
    for j in range(1, n // 2):
        row = [0] * n
        row[j], row[n - j] = 1, -1
        row[0] = -evaluate(row, omega, p) % p
        rows.append(row)
    return reduce_rows(rows, .99)


def enumerate_sources(real_rows, p, omega, cap):
    n = len(real_rows[0])
    offset = [(-omega) % p, 1] + [0] * (n - 2)
    rows = real_rows + [offset]
    coefficients, nodes = list_coefficients(gram_matrix(rows), cap, affine=True)
    sources = sorted((energy(word), word) for word in (combination(c, rows) for c in coefficients))
    assert all(evaluate(word, omega, p) == 0 and q <= cap for q, word in sources)
    return sources, nodes


def scalar_basis(g):
    """Physical basis g, g*(X^j+X^-j) for gT."""
    rows = [list(g)]
    for j in range(1, len(g) // 2):
        rows.append([a + b for a, b in zip(rotate(g, j), rotate(g, -j))])
    return reduce_rows(rows, .99)


def projected_residuals(line, residuals, bound):
    """List each nonzero M*c up to sign if its continuous fiber meets the ball."""
    kernel = fmpz_mat(line)
    mixed = fmpz_mat(residuals)
    cross = mixed * kernel.transpose()
    schur = fmpq_mat(mixed * mixed.transpose()) - cross * (
        kernel * kernel.transpose()
    ).inv() * cross.transpose()
    numerator, denominator = schur.numer_denom()
    reduced, change = numerator.lll(rep="gram", gram="exact", transform=True)
    assert abs(change.det()) == 1 and reduced == change * numerator * change.transpose()
    reduced_lifts = rows_to_ints(change * mixed)
    coefficients, nodes = list_coefficients(rows_to_ints(reduced), int(denominator) * bound)
    lifts = [
        combination(c, reduced_lifts)
        for c in sorted(coefficients)
        if next(value for value in c if value) > 0
    ]
    assert 2 * len(lifts) == len(coefficients)
    return lifts, nodes


def price_source(g, residuals, p, omega, modulus, bound, check_full=False):
    n = len(g)
    m = n // 2
    absolute_norm = abs(int(fmpz_poly(list(g)).resultant(fmpz_poly([1] + [0] * (n - 1) + [1]))))
    pure_only = 4 ** (m - 1) * bound**m * absolute_norm < modulus ** (2 * m) * p**2
    pure_excluded = absolute_norm > bound**m
    line = scalar_basis(g) if check_full or not (pure_only and pure_excluded) else []
    candidates = []
    pure_nodes = 0
    if not pure_excluded:
        pure, pure_nodes = shortest_coefficients(gram_matrix(line), bound)
        candidates.extend(combination(coefficients, line) for coefficients in pure)
    mixed_nodes = projection_nodes = 0
    lifts = []
    if not pure_only:
        lifts, projection_nodes = projected_residuals(line, residuals, bound)
        for offset in lifts:
            fiber = line + [list(offset)]
            answers, nodes = shortest_coefficients(gram_matrix(fiber), bound, affine=True)
            mixed_nodes += nodes
            candidates.extend(combination(coefficients, fiber) for coefficients in answers)
    assert all(0 < energy(word) <= bound and evaluate(word, omega, p) == 0 for word in candidates)
    hit = min(candidates, key=lambda word: (energy(word), word), default=None)
    if check_full:
        complete = reduce_rows(line + residuals, .99)
        direct, _ = shortest_coefficients(gram_matrix(complete), bound)
        direct_energy = energy(combination(direct[0], complete)) if direct else None
        assert direct_energy == (energy(hit) if hit is not None else None)
    return hit, {
        "absolute_source_norm": absolute_norm,
        "determinant_shortcut": pure_only,
        "pure_excluded_by_norm": pure_excluded,
        "pure_fiber_nodes": pure_nodes,
        "projection_nodes": projection_nodes,
        "nonzero_residuals_up_to_sign": len(lifts),
        "mixed_fiber_nodes": mixed_nodes,
    }


def run(n=16, p=99713, omega=43978, source_cap=80, modulus=8, check_full=False):
    if n < 4 or n & (n - 1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("expected a dyadic n >= 4, odd split prime p, and primitive root omega")
    if source_cap < 1 or modulus < 2 or modulus & (modulus - 1):
        raise ValueError("expected a positive source cap and dyadic modulus >= 2")
    original = reduce_rows(native_basis(n, p, omega), .99)
    incumbent = min(map(energy, original))
    bound = incumbent - 1
    real = real_prime_basis(n, p, omega)
    residuals = [[modulus * x for x in row] for row in real]
    sources, source_nodes = enumerate_sources(real, p, omega, source_cap)

    totals = Counter()
    hits_by_energy = Counter()
    first_source = None
    improvements = []
    best = incumbent
    for index, (cost, g) in enumerate(sources, start=1):
        hit, stats = price_source(g, residuals, p, omega, modulus, bound, check_full)
        for key in ("pure_fiber_nodes", "projection_nodes", "nonzero_residuals_up_to_sign",
                    "mixed_fiber_nodes"):
            totals[key] += stats[key]
        totals["determinant_shortcuts"] += int(stats["determinant_shortcut"])
        totals["pure_fibers_excluded_by_norm"] += int(stats["pure_excluded_by_norm"])
        totals["sources_excluded_by_both_norm_tests"] += int(
            stats["determinant_shortcut"] and stats["pure_excluded_by_norm"]
        )
        totals["schur_pricings"] += int(not stats["determinant_shortcut"])
        if index == 1:
            first_source = {"energy": cost, "word": g, "hit_energy": energy(hit) if hit else None,
                            **stats}
        if hit is not None:
            value = energy(hit)
            hits_by_energy[value] += 1
            if value < best:
                best = value
                improvements.append({"source_index": index, "source_energy": cost, "source": g,
                                     "energy": best, "witness": hit, **stats})

    # This check can only audit the resulting bound. It supplies no word to the selector.
    smaller, nodes, aborted = sphere(original, best - 1, None)
    assert not aborted
    return {
        "input": [n, p, omega], "modulus": modulus, "source_energy_cap": source_cap,
        "lll_incumbent": incumbent, "native_search_bound": bound,
        "sources_priced": len(sources), "source_enumeration_nodes": source_nodes,
        "first_source": first_source, "strict_improvements_in_order": improvements,
        "source_hits_by_least_energy": dict(sorted(hits_by_energy.items())),
        "pricing_totals": dict(totals), "best_including_input": best,
        "post_search_native_audit": {"through": best - 1, "nodes": nodes,
                                     "shorter_word": smaller, "certified": smaller is None},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=16)
    parser.add_argument("--p", type=int, default=99713)
    parser.add_argument("--omega", type=int, default=43978)
    parser.add_argument("--source-cap", type=int, default=80)
    parser.add_argument("--modulus", type=int, default=8)
    parser.add_argument("--cross-check", action="store_true",
                        help="compare every chart price with independent full chart enumeration")
    args = parser.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.source_cap, args.modulus, args.cross_check),
                     indent=2))
