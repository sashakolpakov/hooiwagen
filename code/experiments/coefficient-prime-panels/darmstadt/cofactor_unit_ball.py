"""Test the surviving cofactors via a unitary fractional ideal in the degree-64 CM field."""

import gzip
import hashlib
import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path

from flint import fmpz_mat


HERE = Path(__file__).resolve().parent
N = 64


def evaluates(root, mod):
    """Evaluate the fixed-ring basis 1, z^j + (-1)^j z^-j."""
    inverse = pow(root, -1, mod)
    return [1] + [
        (pow(root, j, mod) + (-1) ** j * pow(inverse, j, mod)) % mod
        for j in range(1, N)
    ]


def numerator_conditions(P, a, p, b):
    D = P * p
    s = (a * a + P * (((b * b - a * a) * pow(P, -1, p)) % p)) % D
    assert pow(s, 128, D) == D - 1
    # Hensel lift X^128+1 at a simple root from D to D^2.
    s2 = s + D * (
        (-(pow(s, 128, D * D) + 1) // D * pow(128 * pow(s, 127, D), -1, D)) % D
    )
    assert pow(s2, 128, D * D) == D * D - 1 and s2 % D == s
    values = evaluates(s2, D * D)
    # h/D gives the extra generator of the inverse conjugate ideal.
    half = pow(2, -1, D)
    h = [1] + [(v * half) % D for v in values[1:]]
    for m in (P, p):
        count = 0
        for j in range(1, 256, 2):
            # The fixed subgroup on exponents is {1,127}.
            if j > (127 * j) % 256:
                continue
            y = sum(c * v for c, v in zip(h, evaluates(pow(s, j, m), m))) % m
            if j in (129, 255):  # pair of exponents -127, -1
                assert y == 64 % m
                count += 1
            else:
                assert y == 0
        assert count == 1
    return D, s2, h


def gram_after_reduction(Y, D, s2, h):
    assert len(Y) == N and all(len(row) == N for row in Y)
    v = evaluates(s2, D * D)
    for row in Y:
        assert all((int(row[j]) - int(row[0]) * h[j]) % D == 0 for j in range(1, N))
        assert sum(int(c) * w for c, w in zip(row, v)) % (D * D) == 0
    basis = fmpz_mat(Y)
    weighted = fmpz_mat([[int(row[0])] + [2 * int(c) for c in row[1:]] for row in Y])
    gram = basis * weighted.transpose()
    g = [[int(gram[i, j]) // (D * D) for j in range(N)] for i in range(N)]
    for i in range(N):
        for j in range(N):
            assert int(gram[i, j]) == D * D * g[i][j]
    assert int(fmpz_mat(g).det()) == 2 ** (N - 1)
    return g


def unit_ball(g, limit):
    """Complete rational LDL enumeration at squared radius one."""
    d = []
    lower = [[Q(0) for j in range(N)] for i in range(N)]
    for i in range(N):
        for j in range(i):
            lower[i][j] = (
                g[i][j] - sum(lower[i][k] * lower[j][k] * d[k] for k in range(j))
            ) / d[j]
        d.append(Q(g[i][i]) - sum(lower[i][k] ** 2 * d[k] for k in range(i)))
        assert d[-1] > 0
    z = [0] * N
    solutions = []
    nodes = 0

    def visit(i, remaining):
        nonlocal nodes
        nodes += 1
        if nodes > limit:
            raise RuntimeError("enumeration node limit")
        if i < 0:
            if any(z):
                assert (
                    sum(z[j] * z[k] * g[j][k] for j in range(N) for k in range(N)) == 1
                )
                solutions.append(z[:])
            return
        offset = sum((z[j] * lower[j][i] for j in range(i + 1, N) if z[j]), Q(0))
        # |b z_i + a|^2 <= remaining*b^2/d_i.
        a, b = offset.numerator, offset.denominator
        bound = math.isqrt(math.floor(remaining * b * b / d[i]))
        for zi in range(-((a + bound) // b), (bound - a) // b + 1):
            z[i] = zi
            visit(i - 1, remaining - d[i] * (zi + offset) ** 2)

    visit(N - 1, Q(1))
    return {
        "nodes": nodes,
        "unit_vectors": solutions,
        "minimum_gs_squared": str(min(d)),
    }


def verify_orientation(prime, root, candidate, candidate_root, exponent):
    start = time.monotonic()
    denominator, lifted_root, residue_line = numerator_conditions(
        prime, root, candidate, candidate_root
    )
    name = HERE / f"basis-{exponent}.json.gz"
    raw = gzip.decompress(name.read_bytes())
    reduced_rows = json.loads(raw)
    gram = gram_after_reduction(reduced_rows, denominator, lifted_root, residue_line)
    certified = time.monotonic()
    ball = unit_ball(gram, 100_000)
    return {
        "exponent_mod_256": exponent,
        "field_degree": N,
        "decompressed_basis_sha256": hashlib.sha256(raw).hexdigest(),
        "gram_determinant": 2**63,
        "nodes": ball["nodes"],
        "nonzero_count": len(ball["unit_vectors"]),
        "wall_basis_check_seconds": round(certified - start, 3),
        "wall_unit_ball_seconds": round(time.monotonic() - certified, 3),
    }
