"""Recover real affine source phases from a native unitary ideal.

The default fixture was studied previously. No source-energy cutoff, winning
slope or target word enters this search. The optional panel replay allows all
exponents on the discovered pair P,bar(P) and prices its distinct local slopes.
Requires python-flint and the dependencies of real_affine_source_selector.
"""

import argparse
import json
from collections import Counter

from flint import fmpq_poly, fmpz, fmpz_mat, fmpz_poly

from conductor_quotient_proposals import rows_to_ints
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from multiplicative_gaussian_replay import rotate
from native_support_sphere import sphere
from real_affine_source_selector import price_source, real_prime_basis


def unitary_seed(n, p, omega, ring):
    rows = native_basis(n, p, omega)
    dual_row = fmpz_poly([pow(omega, i, p) for i in range(n)])
    generators = [[p * x for x in row] for row in rows]
    for row in rows:
        product = dual_row * fmpz_poly(row) % ring
        generators.append([int(product[i]) for i in range(n)])
    hnf = rows_to_ints(fmpz_mat(generators).hnf())
    basis = reduce_rows([row for row in hnf if any(row)], .99)
    assert abs(fmpz_mat(basis).det()) == p**n
    seed, nodes, aborted = sphere(basis, p**2, None)
    assert not aborted
    if seed is not None:
        conj = fmpz_poly([seed[0]] + [-seed[n - i] for i in range(1, n)])
        assert (fmpz_poly(seed) * conj) % ring == p**2
    return seed, nodes


def real_slope(word, modulus=None):
    n = len(word)
    u = list(word)
    u[1] -= 1
    differences = [u[n // 2]] + [u[i] + u[n - i] for i in range(1, n // 2)]
    if modulus is None:
        assert not any(differences)
        return tuple(u[:n // 2])
    assert all(x % modulus == 0 for x in differences)
    return tuple(x % modulus for x in u[:n // 2])


def integral_sources(seed, p, omega, ring, delta):
    n = len(seed)
    rational_ring = fmpq_poly(ring)
    output = []
    for j in range(2 * n):
        numerator = fmpq_poly(list(rotate(seed, j)))
        if numerator == p:
            continue
        gcd, inverse, _ = (numerator - p).xgcd(rational_ring)
        assert gcd == 1
        candidate = (fmpq_poly(delta) * numerator * inverse) % rational_ring
        if any(coefficient.denominator != 1 for coefficient in candidate):
            continue
        word = tuple(int(candidate[i]) for i in range(n))
        real_slope(word)
        if evaluate(word, omega, p) == 0:
            norm = abs(int(ring.resultant(fmpz_poly(list(word)))))
            # (g)/bar(g) = P/bar(P), and the common divisor divides Delta.
            assert norm in (p, 2 * p)
            output.append((word, norm))
    return sorted(output, key=lambda entry: (energy(entry[0]), entry[0]))


def local_slopes(seed, p, k, ring, delta):
    n = len(seed)
    modulus = 1 << k
    full_modulus = 2 * modulus
    one = (1,) + (0,) * (n - 1)
    pi_inverse_twice = fmpz_poly([1] * n)

    def reduce_poly(polynomial, scale):
        return tuple(int(polynomial[j]) % scale for j in range(n))

    def multiply(a, b, scale):
        prod = (fmpz_poly(list(a)) * fmpz_poly(list(b))) % ring
        return reduce_poly(prod, scale)

    def unit_inverse(a):
        exponent = n * (modulus // 2) - 1
        acc = one
        power = a
        while exponent:
            if exponent & 1:
                acc = multiply(acc, power, modulus)
            power = multiply(power, power, modulus)
            exponent //= 2
        assert multiply(acc, a, modulus) == one
        return acc

    seed_mod = tuple(x * pow(p, -1, full_modulus) % full_modulus for x in seed)
    phase = one
    seen = set()
    slopes = set()
    depths = Counter()
    for _ in range(n * modulus):
        if phase in seen:
            break
        for j in range(2 * n):
            c = tuple(x % full_modulus for x in rotate(phase, j))
            assert c not in seen
            seen.add(c)
            denominator = fmpz_poly(list(c)) - 1
            divided_delta = delta
            t = 0
            while t < 2 and int(denominator(1)) % 2 == 0:
                denominator = (denominator * pi_inverse_twice % ring) // 2
                divided_delta = (divided_delta * pi_inverse_twice % ring) // 2
                t += 1
            if int(denominator(1)) % 2 == 0:
                depths["at_least_3"] += 1
                continue
            assert t in (1, 2)
            depths[str(t)] += 1
            denominator_inv = unit_inverse(reduce_poly(denominator, modulus))
            g = multiply(multiply(c, reduce_poly(divided_delta, modulus), modulus),
                         denominator_inv, modulus)
            slopes.add(real_slope(g, modulus))
        phase = multiply(phase, seed_mod, full_modulus)
    assert phase in seen
    return sorted(slopes), len(seen), dict(depths)


def price_slope(slope, p, omega, modulus, real_rows, bound):
    """An integral CRT lift suffices because Gamma depends only on its residue."""
    m = len(slope)
    n = 2 * m
    word = [0] * n
    for i, coefficient in enumerate(slope):
        value = (coefficient + modulus // 2) % modulus - modulus // 2
        word[i] = value
        if i:
            word[n - i] = -value
    word[1] += 1
    word[0] += modulus * (-evaluate(word, omega, p) * pow(modulus, -1, p) % p)
    assert evaluate(word, omega, p) == 0
    # Reduce the complete compatible lattice before its exact classical audit.
    # This avoids expanding all Schur residuals of a large CRT lift.
    line = [word]
    for j in range(1, m):
        line.append([a + b for a, b in zip(rotate(word, j), rotate(word, -j))])
    residuals = [[modulus * x for x in row] for row in real_rows]
    basis = reduce_rows(line + residuals, .99)
    hit, nodes, aborted = sphere(basis, bound, None)
    assert not aborted
    if hit is not None:
        assert 0 < energy(hit) <= bound and evaluate(hit, omega, p) == 0
    return hit, nodes


def run(n=16, p=99713, omega=43978, precision=3, panel=False):
    if n < 4 or n & (n - 1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p-1:
        raise ValueError("expected dyadic degree >= 4, an odd prime, and a primitive root")
    if precision < 1:
        raise ValueError("precision must be positive")
    ring = fmpz_poly([1] + [0] * (n - 1) + [1])
    delta = fmpz_poly([0, 1] + [0] * (n - 3) + [1])
    modulus = 1 << precision
    native = reduce_rows(native_basis(n, p, omega), .99)
    incumbent = min(map(energy, native))
    seed, norm_one_nodes = unitary_seed(n, p, omega, ring)
    report = {"input": [n, p, omega], "precision": precision, "incumbent": incumbent,
              "norm_one_nodes": norm_one_nodes, "norm_one_found": seed is not None}
    if seed is None:
        report["status"] = "no unitary generator of P/bar(P)"
        return report

    real_rows = real_prime_basis(n, p, omega)
    residuals = [[modulus * x for x in row] for row in real_rows]
    records = []
    exact_slopes = set()
    best = incumbent
    for word, norm in integral_sources(seed, p, omega, ring, delta):
        hit, stats = price_source(word, residuals, p, omega, modulus, incumbent - 1, True)
        exact_slopes.add(real_slope(word, modulus))
        records.append({"energy": energy(word), "norm_over_p": norm // p,
                        "hit_energy": energy(hit) if hit else None, "source": word, "hit": hit,
                        "pure_nodes": stats["pure_fiber_nodes"],
                        "projection_nodes": stats["projection_nodes"],
                        "mixed_nodes": stats["mixed_fiber_nodes"]})
        if hit is not None:
            best = min(best, energy(hit))
    report["exact_sources"] = records
    if panel:
        slopes, group_size, depths = local_slopes(seed, p, precision, ring, delta)
        assert exact_slopes <= set(slopes)
        costs = Counter()
        total_nodes = 0
        extra_hits = 0
        panel_best = incumbent
        panel_witness = None
        for slope in slopes:
            hit, nodes = price_slope(slope, p, omega, modulus, real_rows, incumbent - 1)
            total_nodes += nodes
            if hit is not None:
                costs[energy(hit)] += 1
                extra_hits += int(slope not in exact_slopes)
                best = min(best, energy(hit))
                if energy(hit) < panel_best:
                    panel_best = energy(hit)
                    panel_witness = {"energy": panel_best, "word": hit, "real_slope": slope}
        report["local_panel"] = {"group_size_at_extra_binary_digit": group_size,
                                 "denominator_depths": depths, "distinct_slopes": len(slopes),
                                 "exact_source_slopes": len(exact_slopes),
                                 "hits_by_first_returned_energy": dict(costs),
                                 "successful_slopes_outside_exact_source_list": extra_hits,
                                 "best_returned_witness": panel_witness,
                                 "pricing_nodes": total_nodes}
    lower, nodes, aborted = sphere(native, best - 1, None)
    assert not aborted
    report["best"] = best
    report["post_search_native_audit"] = {"through": best - 1, "nodes": nodes,
                                           "shorter_word": lower, "certified": lower is None}
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=16)
    parser.add_argument("--p", type=int, default=99713)
    parser.add_argument("--omega", type=int, default=43978)
    parser.add_argument("--precision", type=int, default=3)
    parser.add_argument("--panel", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.precision, args.panel), indent=2))
