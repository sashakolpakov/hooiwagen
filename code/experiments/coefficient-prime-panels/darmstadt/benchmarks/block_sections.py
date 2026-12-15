"""Certify a closed-ball exclusion for each two-class coefficient section of an official ideal."""
import argparse
import hashlib
import json
import math
import re
import time
from pathlib import Path

from flint import arb, ctx, fmpz_mat

from rank_scaling import CASES, load

# Largest eligible integer squared grade under the organizer's strict Approx-SVP rule.
BOARD_CAPS = {512: 274772303847, 1024: 1098602858018}


def checked_input(n, cache):
    raw, _, member = load(n, cache)
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == CASES[n][2]
    lines = raw.splitlines()
    numbers = lambda line: list(map(int, re.findall(rb"-?\d+", line)))
    assert len(lines) == n + 3 and numbers(lines[-2]) == [n, 2 * n, 0]
    assert numbers(lines[-1]) == [1] + [0] * (n - 1) + [1]
    p = numbers(lines[0])[0]
    a = -numbers(lines[1])[0] % p
    powers = [pow(a, i, p) for i in range(n)]
    for i in range(n):
        assert numbers(lines[i]) == [p if i == 0 else -powers[i] % p] + [
            int(i == l) for l in range(1, n)]
    assert pow(a, n, p) == p - 1
    cap = BOARD_CAPS[n]
    assert cap ** (n // 2) < n ** n * p < (cap + 1) ** (n // 2)
    return p, powers, cap, member, digest


def section(n, d, j, p, powers, cap):
    # After a signed rotation, the allowed exponents are 0 and j modulo k.
    k = n // d
    exponents = [s + k * i for s in (0, j) for i in range(d)]
    m = 2 * d
    assert len(set(exponents)) == m and exponents[0] == 0
    readings = [powers[i] for i in exponents]
    hnf = [[p] + [0] * (m - 1)] + [
        [-readings[i] % p] + [int(i == l) for l in range(1, m)]
        for i in range(1, m)]
    start = time.monotonic()
    matrix = fmpz_mat(hnf).lll()
    rows = [list(map(int, r)) for r in matrix.tolist()]
    # These tests establish equality with the section kernel even if the reducer is untrusted.
    assert abs(int(matrix.det())) == p
    assert all(sum(x * y for x, y in zip(r, readings)) % p == 0 for r in rows)
    lower = gs_lower(matrix, rows, p, cap)
    return dict(difference=j, board_cap_excluded=lower > cap,
                squared_lower=lower, seconds=time.monotonic() - start)


def gs_lower(matrix, rows, determinant, cap):
    norm_squares = [sum(x * x for x in r) for r in rows]
    # The product of squared Gram–Schmidt lengths is determinant^2. Each of the other
    # lengths is at most its original row length. Thus *every* squared
    # Gram–Schmidt length is >= determinant^2 min_i ||b_i||^2 / product_i ||b_i||^2.
    # For integer coefficient vectors, the last nonzero row coefficient has absolute value >=1.
    product = math.prod(norm_squares)
    hadamard = (determinant * determinant * min(norm_squares) + product - 1) // product
    lower = hadamard
    if lower <= cap:
        # Interval Cholesky supplies stronger lower bounds when the row-length
        # product loses too much precision to nonorthogonality. Each diagonal
        # square is exactly a Gram–Schmidt squared length before enclosure.
        ctx.prec = 256
        gram = (matrix * matrix.transpose()).tolist()
        triangle = []
        diagonals = []
        for i in range(matrix.nrows()):
            current = []
            for l in range(i):
                product_sum = sum(x*y for x,y in zip(current,triangle[l]))
                current.append((arb(gram[i][l])-product_sum)/triangle[l][-1])
            diagonal = arb(gram[i][i]) - sum(x*x for x in current)
            assert diagonal > 0
            diagonals.append(diagonal)
            current.append(diagonal.sqrt())
            triangle.append(current)
        bound = 1 << (2*determinant.bit_length()//matrix.nrows())
        while bound and not all(d > bound for d in diagonals):
            bound //= 2
        lower = max(lower, bound)
    return lower


def rounded_section(n, d, j, p, powers, cap):
    # Each original modular zero yields a short vector in this smaller-height
    # auxiliary lattice. The extra coordinate is an exact integer rounding error.
    k = n // d
    m = 2*d
    start = time.monotonic()
    N = 1 << (34*(m+1))
    seed = f"blocked-sections-{n}-{d}-{j}".encode()
    multiplier = int.from_bytes(hashlib.shake_256(seed).digest((p.bit_length()+7)//8),"big") % p
    sites = [t*k+s for s in (0,j) for t in range(d)]
    residues = [(multiplier*powers[i]) % p for i in sites]
    rounded = [(2*N*c+p)//(2*p) for c in residues]
    assert all(2*abs(p*b-N*c) <= p for b,c in zip(rounded,residues))
    checks = [b % N for b in rounded]
    hnf = [[int(i==l) for l in range(m)]+[checks[i]] for i in range(m)]
    hnf.append([0]*m+[N])
    matrix = fmpz_mat(hnf).lll()
    rows = [list(map(int,r)) for r in matrix.tolist()]
    assert abs(int(matrix.det())) == N
    assert all((sum(z*c for z,c in zip(row,checks))-row[-1]) % N == 0 for row in rows)
    # If the true word is z, the last coordinate of a possible lift has
    # square <= m ||z||^2 / 4. Nonzero z always gives a nonzero lift.
    aux_lower = gs_lower(matrix, rows, N, (m+4)*cap//4)
    lower = (4*aux_lower+m+3)//(m+4)
    return dict(difference=j, board_cap_excluded=lower>cap, squared_lower=lower,
                auxiliary_squared_lower=aux_lower, seconds=time.monotonic()-start)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, help="cache of official HNFs, as in rank_scaling.py")
    parser.add_argument("--n", type=int, choices=BOARD_CAPS, required=True)
    parser.add_argument("--d", type=int, default=16, help="number of coefficients per residue class")
    parser.add_argument("--rounded", action="store_true", help="use the rigorous smaller-height auxiliary lattice")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--through-difference", type=int, help="check only separations 1 through this value")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    n, d = args.n, args.d
    if d < 1 or n % d or d > n // 2:
        parser.error("d must divide n and leave at least two residue classes")
    k = n // d
    stop = k // 2 if args.through_difference is None else args.through_difference
    if not 1 <= stop <= k // 2:
        parser.error("Invalid final separation")
    started = time.monotonic()
    p, powers, cap, member, digest = checked_input(n, args.input_dir)
    info = dict(rank=n, member=member, input_sha256=digest, squared_board_cap=cap,
                coefficients_per_class=d, residue_modulus=k, section_rank=2*d,
                requested_separations=stop, expected_separations=k//2, sections=[],
                method="rounded evaluation" if args.rounded else "exact section basis")
    check = rounded_section if args.rounded else section
    for j in range(1, stop + 1):
        info["sections"].append(check(n, d, j, p, powers, cap))
        info["all_separations_excluded"] = (len(info["sections"]) == k//2 and
                                              all(r["board_cap_excluded"] for r in info["sections"]))
        info["elapsed_seconds"] = time.monotonic() - started
        args.output.write_text(json.dumps(info, indent=2) + "\n")
    print(f'{n}: {len(info["sections"])} separations, '
          f'complete exclusion={info["all_separations_excluded"]}, '
          f'minimum checked squared lower={min(r["squared_lower"] for r in info["sections"])}')


if __name__ == "__main__":
    main()
