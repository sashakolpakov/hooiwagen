"""Recover a rational multiplier blend for two half-width product windows.

Run with python-flint, for example:
    python3 experiments/paired_window_pencil.py 8 2417 1443

The fixed pool consists of the least positive representatives of the first
three distinct signed root orbits. The default fixture was found in a scan
of small split primes. Ordinary native LLL also obtains its minimum.
"""

import argparse
import json
from collections import Counter
from itertools import combinations

from flint import fmpq_poly, fmpz, fmpz_mat

from paired_product_windows import exact_shell, integral_image, lower_sphere, numerator, price_residual, window_positions
from scattered_residue_replay import energy, evaluate, exact_line, native_basis, rational_roots, reduce_rows, rotate


DEFAULT_INPUT = (8, 2417, 1443)


def multiplier_labels(n, p, omega):
    root_powers = [pow(omega, j, p) for j in range(2*n)]
    seen = set()
    labels = []
    # Two root orbits cover at most 4n nonzero scalars.
    for c in range(1, min(p, 4*n+2)):
        orbit = min(c * power % p for power in root_powers)
        if orbit not in seen:
            seen.add(orbit)
            labels.append(c)
            if len(labels) == 3:
                break
    return labels


def interpolate(values):
    """Recover a polynomial of degree at most len(values)-1 from its consecutive values."""
    result = fmpq_poly([])
    basis = fmpq_poly([1])
    differences = list(values)
    for i in range(len(values)):
        result += differences[0] * basis
        differences = [b-a for a, b in zip(differences, differences[1:])]
        basis = basis * fmpq_poly([-i, 1]) / (i+1)
    return result


def chart_minimum(equations, native, p, omega, bound, windows, images, stats):
    kernel, dim = equations.nullspace()
    stats["kernel_calls"] += 1
    if dim == 0:
        return None, dim
    stats["singular_charts_priced"] += 1
    if dim == 1:
        stats["saturated_rays"] += 1
        ray = [int(kernel[i, 0]) for i in range(len(native))]
        return exact_line(ray, p, omega, bound), dim
    word, rank = price_residual(native, images, windows, bound, stats)
    assert rank == dim
    return word, dim


def combine_images(left, right, theta):
    return [[theta.denominator * a + theta.numerator * b for a, b in zip(row_a, row_b)]
            for row_a, row_b in zip(left, right)]


def run(n=8, p=2417, omega=1443, audit_cap=11):
    if n < 4 or n & (n-1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p-1:
        raise ValueError("expected dyadic n >= 4, odd prime p, and omega of order 2n")
    labels = multiplier_labels(n, p, omega)
    if len(labels) < 3:
        raise ValueError("the three-source pencil requires at least three distinct signed root orbits")
    native = native_basis(n, p, omega)
    bound = min(map(energy, reduce_rows(native, .75)))
    width = n // 2
    numerators = [numerator(c, n, p, omega) for c in labels]
    # Matrix row i gives coefficient i of the product with an unknown physical f.
    operators = [[list(row) for row in zip(*(rotate(a, k) for k in range(n)))] for a in numerators]
    modulus = fmpq_poly([1] + [0] * (n-1) + [1])
    polys = [fmpq_poly(row) for row in numerators]
    images = [[integral_image(poly, row, modulus, p) for row in native] for poly in polys]
    sites = set(range(n))
    pairs = list(combinations(range(3), 2))
    endpoint_stats = Counter()
    base_results = {pair: {"scalars": [labels[k] for k in pair], "charts": 0,
                           "singular": 0, "hits_at_cap": 0, "minimum_at_cap": None} for pair in pairs}
    pencil_stats = Counter(identically_singular_pencils=0)
    root_counts = Counter()
    winner = None
    for step in range(1, n // 2, 2):
        first = window_positions(step, 0, width, n)
        first_blocks = [[op[k] for k in sorted(sites-first)] for op in operators]
        for offset in range(n):
            second = window_positions(step, offset, width, n)
            windows = [first, second]
            second_blocks = [[op[k] for k in sorted(sites-second)] for op in operators]

            # Price every unmixed pair separately at the same closed input cap.
            # Small kernels use the physical native intersection, including on
            # singular windows that contain no affordable word.
            for i, j in pairs:
                eq = fmpz_mat(first_blocks[i] + second_blocks[j])
                word, dim = chart_minimum(eq, native, p, omega, bound, windows,
                                          [images[i], images[j]], endpoint_stats)
                summary = base_results[i, j]
                summary["charts"] += 1
                summary["singular"] += int(dim > 0)
                if word is not None:
                    summary["hits_at_cap"] += 1
                    q = energy(word)
                    previous = summary["minimum_at_cap"]
                    summary["minimum_at_cap"] = q if previous is None else min(previous, q)

            for fixed in range(3):
                left, right = [k for k in range(3) if k != fixed]
                constant = fmpz_mat(first_blocks[fixed] + second_blocks[left])
                slope = fmpz_mat([[0]*n for _ in range(width)] + second_blocks[right])
                # Only the last width rows depend on theta, so width+1
                # consecutive samples determine the determinant exactly.
                values = [int((constant + t*slope).det()) for t in range(width+1)]
                pencil_stats["pencils"] += 1
                pencil_stats["determinants"] += len(values)
                polynomial = interpolate(values)
                if not polynomial:
                    pencil_stats["identically_singular_pencils"] += 1
                    continue
                roots = rational_roots(polynomial.numer())
                root_counts[len(roots)] += 1
                for theta in sorted(roots):
                    if theta == 0:
                        continue  # Both individual endpoints were separately priced.
                    if not any(theta.denominator * a + theta.numerator * b
                               for a, b in zip(numerators[left], numerators[right])):
                        pencil_stats["zero_multiplier_roots"] += 1
                        continue
                    pencil_stats["nonzero_finite_root_visits"] += 1
                    equations = theta.denominator * constant + theta.numerator * slope
                    merged = combine_images(images[left], images[right], theta)
                    cap = bound if winner is None else winner["energy"] - 1
                    word, dim = chart_minimum(equations, native, p, omega, cap, windows,
                                              [images[fixed], merged], pencil_stats)
                    assert dim > 0
                    if word is None:
                        continue
                    assert 0 < energy(word) <= cap and evaluate(word, omega, p) == 0
                    products = [integral_image(poly, word, modulus, p) for poly in polys]
                    blend = [theta.denominator * a + theta.numerator * b
                             for a, b in zip(products[left], products[right])]
                    assert all(not products[fixed][k] for k in sites-first)
                    assert all(not blend[k] for k in sites-second)
                    coeffs = polynomial.numer()
                    primitive = coeffs // coeffs.content()
                    if primitive.leading_coefficient() < 0:
                        primitive = -primitive
                    winner = {
                        "word": word, "energy": energy(word), "step": step, "second_offset": offset,
                        "fixed": labels[fixed], "left": labels[left], "right": labels[right],
                        "theta": [theta.numerator, theta.denominator], "kernel_dimension": dim,
                        "primitive_determinant": list(map(int, primitive.coeffs())),
                        "products_in_pool_order": products, "cleared_blend_product": blend,
                    }
    result = {
        "input": [n, p, omega], "fixed_pool": labels, "ordinary_lll_075_best": bound,
        "unmixed_pairs": list(base_results.values()), "unmixed_work": dict(endpoint_stats),
        "pencil_work": dict(pencil_stats), "finite_root_count_histogram": dict(sorted(root_counts.items())),
        "winner": winner,
    }
    if winner and winner["energy"] <= audit_cap:
        result["independent_lower"] = lower_sphere(n, p, omega, winner["energy"]-1)
        result["independent_shell"] = exact_shell(n, p, omega, winner)
        if result["independent_lower"]["hits"] == 0:
            result["certified_minimum"] = winner["energy"]
    if (n, p, omega) == DEFAULT_INPUT:
        assert winner and winner["energy"] == 11 and winner["theta"] == [-2, 1]
        assert not any(row["hits_at_cap"] for row in result["unmixed_pairs"])
        if audit_cap >= 11:
            assert result["certified_minimum"] == 11
            assert result["independent_lower"]["nonzero_words"] == 47_920
            assert result["independent_shell"]["native_words"] == 32
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=int, nargs="*", help="n p omega, or omit for the default replay")
    parser.add_argument("--audit-cap", type=int, default=11, help="maximum energy for full physical audits")
    args = parser.parse_args()
    if len(args.native) not in (0, 3):
        parser.error("supply all three native parameters or omit them")
    print(json.dumps(run(*(args.native or DEFAULT_INPUT), audit_cap=args.audit_cap), indent=2))
