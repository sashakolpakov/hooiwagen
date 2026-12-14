"""Exact coefficient-SVP census for prime ideals of Z[X]/(X^1024+1).

Requires Python 3 and python-flint. Example:
    python3 prime-census.py --output prime-census.json

The JSON includes each original witness as [power, coefficient] pairs.
"""
import argparse
import hashlib
import json
import math
import platform
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
from time import perf_counter

import flint
from flint import fmpz_mat

N = 1024


def is_prime(p):
    return p >= 2 and all(p % i for i in range(2, math.isqrt(p) + 1))


def order_at_two_power(p, modulus):
    power = 1
    while pow(p, power, modulus) != 1:
        power *= 2
    return power


def complex_power(value, exponent, p):
    """Exponentiation in F_p[i], for p = 3 mod 4."""
    def multiply(x, y):
        return ((x[0]*y[0] - x[1]*y[1]) % p, (x[0]*y[1] + x[1]*y[0]) % p)

    result = (1, 0)
    while exponent:
        if exponent % 2:
            result = multiply(result, value)
        value = multiply(value, value)
        exponent //= 2
    return result


def reduced_factor(p, d):
    """Choose a deterministic monic factor of Y^d+1, in ascending order."""
    if p % 4 == 1:
        exponent = (p - 1) // (2*d)
        for seed in range(2, p):
            root = pow(seed, exponent, p)
            if pow(root, d, p) == p-1:
                return [(-root) % p, 1]
    else:
        exponent = (p*p - 1) // (2*d)
        for seed in range(p):
            root = complex_power((seed, 1), exponent, p)
            if complex_power(root, d, p) == (p-1, 0):
                a, b = root
                assert b and pow((a*a + b*b) % p, p-1, p) == 1
                return [(a*a + b*b) % p, (-2*a) % p, 1]
    raise ArithmeticError("no primitive root found")


def reduced_powers(p, d, factor):
    """Coefficients of Y^i mod (p,factor) as pairs, also for linear factors."""
    x, y = 1, 0
    powers = []
    for _ in range(d):
        powers.append((x, y))
        if len(factor) == 2:
            x = -x*factor[0] % p
        else:
            x, y = -y*factor[0] % p, (x-y*factor[1]) % p
    assert (x, y) == (p-1, 0)
    return powers


def kernel_basis(p, powers, f):
    d = len(powers)
    rows = [[0]*d for _ in range(d)]
    for i in range(d):
        if i < f:
            rows[i][i] = p
        else:
            rows[i][i] = 1
            for j in range(f):
                rows[i][j] = -powers[i][j]
    reduced = fmpz_mat(rows).lll().tolist()
    basis = [list(map(int, row)) for row in reduced]
    assert abs(fmpz_mat(basis).det()) == p**f
    for row in basis:
        assert all(sum(a*v[j] for a, v in zip(row, powers)) % p == 0 for j in range(f))
    return basis


def dot(row, other):
    return sum(x*y for x, y in zip(row, other))


def exact_ldl_search(basis):
    """Rational Gram-Schmidt. Exhaust every partial vector below the incumbent."""
    d = len(basis)
    orthogonal, squared, mu = [], [], []
    for row in basis:
        residual = list(map(Fraction, row))
        coeff = [dot(row, v)/length for v, length in zip(orthogonal, squared)]
        for m, v in zip(coeff, orthogonal):
            residual = [x-m*y for x, y in zip(residual, v)]
        orthogonal.append(residual)
        squared.append(dot(residual, residual))
        mu.append(coeff)

    best = min(basis, key=lambda w: dot(w, w))
    best_q = dot(best, best)
    start_q = best_q
    nodes = 0
    z = [0]*d

    def visit(i, spent):
        nonlocal best, best_q, nodes
        nodes += 1
        if i < 0:
            if 0 < spent < best_q:
                best = [sum(z[j]*basis[j][a] for j in range(d)) for a in range(d)]
                best_q = dot(best, best)
                assert best_q == spent
            return
        cap = best_q - 1 - spent
        if cap < 0:
            return
        center = -sum((mu[j][i]*z[j] for j in range(i+1, d)), Fraction())
        # Exact endpoints of (z-center)^2 <= cap/squared[i].
        radius_sq = cap * center.denominator**2 / squared[i]
        radius = math.isqrt(radius_sq.numerator // radius_sq.denominator)
        low = -((radius-center.numerator)//center.denominator)
        high = (center.numerator+radius)//center.denominator
        for a in range(low, high+1):
            z[i] = a
            next_spent = spent + squared[i]*(a-center)**2
            if next_spent <= best_q-1:
                visit(i-1, next_spent)

    visit(d-1, Fraction())
    witness = [[i, v] for i, v in enumerate(best) if v]
    return witness, {"method": "exact_rational_LDL", "nodes": nodes, "initial_squared_cap": start_q}


def square_shapes(grade, largest=None):
    """All partitions of grade into positive squares; yield descending roots."""
    if grade == 0:
        yield ()
        return
    limit = math.isqrt(grade)
    if largest is not None:
        limit = min(limit, largest)
    for value in range(limit, 0, -1):
        for tail in square_shapes(grade-value*value, value):
            yield (value,) + tail


def signed_assignments(indices, magnitudes, powers, p):
    for signs in product((1, -1), repeat=len(indices)):
        coeffs = tuple(v*sign for v, sign in zip(magnitudes, signs))
        u = sum(c*powers[i][0] for c, i in zip(coeffs, indices)) % p
        v = sum(c*powers[i][1] for c, i in zip(coeffs, indices)) % p
        yield u, v, coeffs


def search_template(p, powers, anchor, magnitudes, counts):
    """Merge ordered, disjoint coordinate supports with one syndrome representative."""
    d = len(powers)
    target = (-anchor) % p
    if not magnitudes:
        return [[0, anchor]] if target == 0 else None
    left_size = len(magnitudes)//2
    right_size = len(magnitudes)-left_size
    table = {} if left_size else {(0, 0): ((), ())}
    for cut in range(1+left_size, d-right_size+1):
        if left_size:
            for before in combinations(range(1, cut-1), left_size-1):
                positions = before + (cut-1,)
                for u, v, coeffs in signed_assignments(positions, magnitudes[:left_size], powers, p):
                    table.setdefault((u, v), (positions, coeffs))
                    counts[0] += 1
        for after in combinations(range(cut+1, d), right_size-1):
            positions = (cut,) + after
            for u, v, coeffs in signed_assignments(positions, magnitudes[left_size:], powers, p):
                counts[1] += 1
                left = table.get(((target-u) % p, (-v) % p))
                if left is not None:
                    a, b = left
                    return [[0, anchor]] + [list(pair) for pair in zip(a+positions, b+coeffs)]
    return None


def sparse_search(p, powers, limit):
    counts = [0, 0]
    for grade in range(1, limit+1):
        for shape in square_shapes(grade):
            if len(shape) > len(powers):
                continue
            # Signed negacyclic rotation places a largest coefficient, positive, at zero.
            for magnitudes in sorted(set(permutations(shape[1:]))):
                witness = search_template(p, powers, shape[0], magnitudes, counts)
                if witness is not None:
                    return witness, {"method": "rotation_pinned_exact_grade", "left_generated": counts[0],
                                     "right_probes": counts[1], "exhausted_through": grade-1}
    return None, {"method": "rotation_pinned_exact_grade", "left_generated": counts[0],
                  "right_probes": counts[1], "exhausted_through": limit}


def solve_prime(p, dense_limit, sparse_limit):
    start = perf_counter()
    d = min(N, ((p-1) & (1-p))//2 if p % 4 == 1 else ((p+1) & (-p-1)))
    f = order_at_two_power(p, 2*d)
    parent_degree = order_at_two_power(p, 2*N)
    stride = N//d
    assert f in (1, 2) and stride*f == parent_degree
    factor = reduced_factor(p, d)
    assert len(factor)-1 == f
    powers = reduced_powers(p, d, factor)
    if d <= dense_limit:
        witness, evidence = exact_ldl_search(kernel_basis(p, powers, f))
    else:
        witness, evidence = sparse_search(p, powers, sparse_limit)
    result = {"p": p, "reduced_rank": d, "lane_stride": stride, "reduced_factor": factor,
              "residue_degree": parent_degree, "prime_ideals": N//parent_degree, "certificate": evidence}
    if witness:
        assert all(c and 0 <= i < d for i, c in witness) and len({i for i, _ in witness}) == len(witness)
        assert all(sum(c*powers[i][j] for i, c in witness) % p == 0 for j in range(f))
        grade = sum(c*c for i, c in witness)
        if d > dense_limit:
            assert evidence["exhausted_through"] == grade-1
        result.update(status="certified", squared_minimum=grade,
                      original_word=[[i*stride, c] for i, c in witness])
    else:
        result.update(status="cutoff")
    result["wall_seconds"] = round(perf_counter()-start, 6)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lo", type=int, default=1024)
    parser.add_argument("--hi", type=int, default=2048)
    parser.add_argument("--ldl-rank", type=int, default=16)
    parser.add_argument("--sparse-cap", type=int, default=8)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 3 <= args.lo <= args.hi or args.sparse_cap < 1:
        parser.error("use a nonempty range above 2 and a positive sparse cap")
    start = perf_counter()
    records = []
    for p in range(args.lo, args.hi+1):
        if is_prime(p):
            records.append(solve_prime(p, args.ldl_rank, args.sparse_cap))
    certified = [r for r in records if r["status"] == "certified"]
    result = {"rank": N, "rational_prime_interval": [args.lo, args.hi],
              "ldl_rank_limit": args.ldl_rank, "sparse_grade_cap": args.sparse_cap,
              "representative": "P=(p, F(X^stride)), where reduced_factor lists coefficients of F in ascending powers",
              "transport": "For each odd j mod 2048, X -> X^j is a signed isometric permutation. Apply the same substitution to P and original_word.",
              "python": platform.python_version(), "python_flint": flint.__version__,
              "platform": [platform.system(), platform.release(), platform.machine()],
              "program_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "rational_primes": len(records), "certified_rational_primes": len(certified),
              "prime_ideals": sum(r["prime_ideals"] for r in records),
              "certified_prime_ideals": sum(r["prime_ideals"] for r in certified),
              "wall_seconds": round(perf_counter()-start, 6), "records": records}
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k: v for k, v in result.items() if k != "records"}, indent=2))


if __name__ == "__main__":
    main()
