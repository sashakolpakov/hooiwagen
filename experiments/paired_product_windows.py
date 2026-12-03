"""Search paired product windows for a strict improvement over native LLL.

Run with python-flint, for example:
    python3 experiments/paired_product_windows.py 32 5953 2840

The default input was selected by comparing two LLL settings on small split
primes. Only n, p and omega enter the selector. Stronger native LLL, complete
lower-shell enumeration and ideal factorizations are independent follow-ups.
"""

import argparse
import json
from collections import Counter
from itertools import combinations
from math import isqrt, prod

from flint import fmpq_poly, fmpz, fmpz_mat, fmpz_poly, nmod_poly

from scattered_residue_replay import energy, evaluate, exact_line, native_basis, reduce_rows, rotate, sphere


DEFAULT_INPUT = (32, 5953, 2840)


def numerator(scalar, n, p, omega):
    """Return p*a_c in the coefficient basis, with centered residues."""
    return [(scalar * pow(omega, -j, p) + p // 2) % p - p // 2 for j in range(n)]


def multiplier_pool(n, p, omega):
    # Rows with residue fixed by their first coordinate form p P^{-1}.
    basis = [numerator(1, n, p, omega)]
    basis.extend([p * int(i == j) for j in range(n)] for i in range(1, n))
    dual_rows = reduce_rows(basis, .99)
    sources = [(c, "small scalar") for c in range(1, n // 2 + 1)]
    sources.extend((row[0] % p, f"dual row {i}") for i, row in enumerate(dual_rows))
    root_powers = [pow(omega, j, p) for j in range(2*n)]
    pool = {}
    for scalar, label in sources:
        if scalar:
            # Centered numerators in one orbit differ by a signed rotation.
            orbit = min(scalar * power % p for power in root_powers)
            pool.setdefault(orbit, (scalar, label))
    return list(pool.values()), len(sources)


def integral_image(poly, word, modulus, p):
    image = (poly * fmpq_poly(word) % modulus) / p
    assert image.denom() == 1
    return [int(image[i]) for i in range(len(word))]


def window_positions(step, offset, width, n):
    return {step * (offset + k) % n for k in range(width)}


def price_residual(native, images, windows, bound, stats):
    """Compute the saturated physical kernel and exhaust its strict improvements."""
    n = len(native)
    omitted = [sorted(set(range(n)) - window) for window in windows]
    constraints = fmpz_mat([
        [image[row][j] for image, missing in zip(images, omitted) for j in missing]
        for row in range(n)
    ])
    echelon, transform = constraints.hnf(transform=True)
    physical = transform * fmpz_mat(native)
    kernel = [
        [int(physical[i, j]) for j in range(n)]
        for i in range(n) if all(not echelon[i, j] for j in range(echelon.ncols()))
    ]
    rank = len(kernel)
    reduced = reduce_rows(kernel, .99)
    stats["restricted_lattice_reductions"] += 1
    best = None
    while bound > 0:
        # Every squared GS length is at least 2^{1-rank} since this is an
        # integral lattice and its displayed basis is LLL-reduced.
        max_nodes = (rank + 1) * (2 * isqrt(bound << rank) + 3) ** rank
        candidate, nodes, exhausted = sphere(reduced, bound, max_nodes)
        assert not exhausted
        stats["restricted_sphere_calls"] += 1
        stats["restricted_sphere_nodes"] += nodes
        if candidate is None:
            break
        best = candidate
        bound = energy(best) - 1
    return best, rank


def price_ray(basis, width, step, inverse, modulus, p, omega, bound):
    n = modulus.degree()
    unwrapped = [0] * n
    for k in range(width):
        wraps, index = divmod(step * k, n)
        unwrapped[index] = int(basis[k, 0]) * (-1 if wraps % 2 else 1)
    ray = ((fmpq_poly(unwrapped) * inverse) % modulus).numer()
    return exact_line([int(ray[k]) for k in range(n)], p, omega, bound)


def select(n, p, omega, native):
    pool, source_count = multiplier_pool(n, p, omega)
    nums = [numerator(c, n, p, omega) for c, _ in pool]
    polys = [fmpq_poly(coefficients) for coefficients in nums]
    modulus = fmpq_poly([1] + [0] * (n-1) + [1])
    inverses = [poly.xgcd(modulus)[1] for poly in polys]
    images = [[integral_image(poly, row, modulus, p) for row in native] for poly in polys]
    incumbent = min(map(energy, reduce_rows(native, .75)))
    width = n // 2
    max_dimension = n.bit_length() - 1
    histogram = Counter()
    stats = Counter()
    best = None
    for step in range(1, n // 2, 2):
        # Opposite steps describe the same support intervals in reverse.
        rotations = [[rotate(row, step*k) for k in range(n+width)] for row in nums]
        for i, j in combinations(range(len(pool)), 2):
            # By rotating f, the first window starts at zero. For Y=X^step
            # the second starts at offset and b*U - a*Y^offset*V must vanish.
            left = rotations[j][:width]
            right = [[-value for value in col] for col in rotations[i]]
            for offset in range(n):
                columns = left + right[offset:offset + width]
                equations = fmpz_mat([list(row) for row in zip(*columns)])
                basis, dim = equations.nullspace()
                histogram[dim] += 1
                if dim == 0 or dim > max_dimension:
                    continue
                bound = (incumbent if best is None else best["energy"]) - 1
                if dim == 1:
                    word = price_ray(basis, width, step, inverses[i], modulus, p, omega, bound)
                    stats["saturated_rays"] += 1
                else:
                    windows = [window_positions(step, o, width, n) for o in (0, offset)]
                    word, rank = price_residual(native, [images[i], images[j]], windows, bound, stats)
                    assert dim == rank
                if word is None:
                    continue
                assert 0 < energy(word) <= bound and evaluate(word, omega, p) == 0
                products = [integral_image(polys[k], word, modulus, p) for k in (i, j)]
                for product, start in zip(products, (0, offset)):
                    support = {k for k in range(n) if product[k]}
                    assert support and support <= window_positions(step, start, width, n)
                best = {
                    "energy": energy(word), "word": word, "step": step, "second_offset": offset,
                    "widths": [width, width], "nullity": dim, "multipliers": [pool[i], pool[j]],
                    "products": products,
                }
                stats["verified_improvements"] += 1
    return {
        "input": [n, p, omega], "ordinary_lll_075_best": incumbent, "pool": pool,
        "raw_multiplier_sources": source_count, "distinct_multiplier_orbits": len(pool),
        "charts": sum(histogram.values()), "chart_nullity_histogram": dict(sorted(histogram.items())),
        "maximum_priced_dimension": max_dimension, "counters": dict(stats), "winner": best,
    }


def lower_sphere(n, p, omega, bound):
    """Independent physical-coordinate search including every nonzero word through bound."""
    powers = [pow(omega, i, p) for i in range(n)]
    stats = {"bound": bound, "nodes": 0, "nonzero_words": 0, "hits": 0}

    def visit(i, remaining, residue):
        stats["nodes"] += 1
        if i == n:
            if remaining != bound:
                stats["nonzero_words"] += 1
                stats["hits"] += int(residue == 0)
            return
        radius = isqrt(remaining)
        for value in range(-radius, radius + 1):
            visit(i + 1, remaining - value**2, (residue + value * powers[i]) % p)

    visit(0, bound, 0)
    return stats


def exact_shell(n, p, omega, winner):
    """Enumerate all physical words of the selected energy by increasing support."""
    target = winner["energy"]
    orbit = {tuple(rotate(winner["word"], k)) for k in range(2*n)}
    powers = [pow(omega, i, p) for i in range(n)]
    word = [0] * n
    stats = {
        "energy": target, "nodes": 0, "physical_words": 0, "native_words": 0,
        "signed_orbit_size": len(orbit), "native_words_outside_signed_orbit": 0,
    }

    def visit(start, remaining, residue):
        stats["nodes"] += 1
        if remaining == 0:
            stats["physical_words"] += 1
            if residue == 0:
                stats["native_words"] += 1
                stats["native_words_outside_signed_orbit"] += int(tuple(word) not in orbit)
            return
        for i in range(start, n):
            for magnitude in range(1, isqrt(remaining) + 1):
                for value in (-magnitude, magnitude):
                    word[i] = value
                    visit(i + 1, remaining - magnitude**2, (residue + value * powers[i]) % p)
            word[i] = 0

    visit(0, target, 0)
    assert stats["native_words"] - stats["native_words_outside_signed_orbit"] == len(orbit)
    return stats


def ideal_and_product_certificate(n, p, omega, winner):
    numerators = [numerator(c, n, p, omega) for c, _ in winner["multipliers"]]
    generators = [rotate(row, k) for row in numerators for k in range(n)]
    echelon = fmpz_mat(generators).hnf()
    index = abs(prod(int(echelon[j, j]) for j in range(n)))
    ambient_index = p ** (n - 1)
    assert index > 0 and index % ambient_index == 0

    unwrapped = []
    step = winner["step"]
    offsets = (0, winner["second_offset"])
    for product, offset, width in zip(winner["products"], offsets, winner["widths"]):
        coefficients = []
        for k in range(width):
            wraps, j = divmod(step * (offset + k), n)
            coefficients.append((-1 if wraps % 2 else 1) * product[j])
        unwrapped.append(fmpz_poly(coefficients))

    common = unwrapped[0].gcd(unwrapped[1])
    modulus = fmpz_poly([1] + [0] * (n-1) + [1])
    word = fmpz_poly(winner["word"])
    norm = abs(int(modulus.resultant(word)))
    assert norm > 0 and norm % p == 0
    result = {
        "numerator_ideal_index_in_R": index, "p_times_inverse_ideal_index_in_R": ambient_index,
        "numerator_ideal_index_in_p_times_inverse_ideal": index // ambient_index,
        "unwrapped_coefficients": [list(map(int, poly.coeffs())) for poly in unwrapped],
        "unwrapped_degrees": [poly.degree() for poly in unwrapped],
        "unwrapped_contents": [int(poly.content()) for poly in unwrapped],
        "unwrapped_gcd": list(map(int, common.coeffs())),
        "word_absolute_norm": norm, "principal_word_ideal_index_in_native": norm // p,
    }
    # Factoring is only a postselection check, limited to small integer norms.
    if norm.bit_length() <= 48:
        factors = [(int(q), int(e)) for q, e in fmpz(norm).factor()]
        assert prod(q**e for q, e in factors) == norm
        result["word_norm_factorization"] = factors
        prime_data = []
        for q, exponent in factors:
            word_mod = nmod_poly(winner["word"], q)
            ring_mod = nmod_poly(list(map(int, modulus.coeffs())), q)
            common_mod = ring_mod.gcd(word_mod)
            assert common_mod.degree() > 0
            roots = [(int(root), int(mult)) for root, mult in common_mod.roots()]
            assert all(evaluate(winner["word"], r, q) == 0 and pow(r, n, q) == q-1 for r, _ in roots)
            prime_data.append({"prime": q, "norm_exponent": exponent, "gcd_mod_prime":
                               list(map(int, common_mod.coeffs())), "roots_with_multiplicity": roots})
        result["common_factors_mod_norm_primes"] = prime_data
    return result


def run(n=32, p=5953, omega=2840, audit_cap=3, shell_cap=4):
    if n < 4 or n & (n-1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p-1:
        raise ValueError("expected dyadic n >= 4, odd prime p, and omega of order 2n")
    native = native_basis(n, p, omega)
    result = select(n, p, omega, native)
    winner = result["winner"]
    if winner:
        result["postselection"] = ideal_and_product_certificate(n, p, omega, winner)
        result["ordinary_lll_099_best"] = min(map(energy, reduce_rows(native, .99)))
        if winner["energy"] - 1 <= audit_cap:
            lower = lower_sphere(n, p, omega, winner["energy"] - 1)
            result["independent_lower"] = lower
            result["certified_minimum"] = winner["energy"] if lower["hits"] == 0 else None
        if winner["energy"] <= shell_cap:
            result["independent_shell"] = exact_shell(n, p, omega, winner)
    if (n, p, omega) == DEFAULT_INPUT:
        assert winner and winner["energy"] == 4
        certificate = result["postselection"]
        assert certificate["numerator_ideal_index_in_p_times_inverse_ideal"] == 1
        assert certificate["unwrapped_gcd"] == [1]
        assert certificate["word_absolute_norm"] == 4 * 193 * 5953
        if audit_cap >= 3:
            assert result["certified_minimum"] == 4
            assert result["independent_lower"]["nonzero_words"] == 41_728
        if shell_cap >= 4:
            shell = result["independent_shell"]
            assert shell["physical_words"] == 575_424
            assert shell["native_words"] == 64 and shell["native_words_outside_signed_orbit"] == 0
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", nargs="*", type=int, help="n p omega, or omit for the default replay")
    parser.add_argument("--audit-cap", type=int, default=3, help="maximum independent lower-shell energy")
    parser.add_argument("--shell-cap", type=int, default=4, help="maximum selected energy for a separate orbit count")
    args = parser.parse_args()
    if len(args.native) not in (0, 3):
        parser.error("supply all three native parameters or omit them")
    print(json.dumps(run(*(args.native or DEFAULT_INPUT), audit_cap=args.audit_cap, shell_cap=args.shell_cap), indent=2))
