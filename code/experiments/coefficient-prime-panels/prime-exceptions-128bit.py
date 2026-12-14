"""Verify the separate follow-up to the frozen 128-bit prime panel.

Run python3 prime-exceptions-128bit.py. Requires python-flint and fplll.
The integer lower-bound replay on the two smaller blocks needs no SVP oracle.
"""
import hashlib
import json
import math
import re
import runpy
import subprocess
from fractions import Fraction
from pathlib import Path

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
PARENT = HERE / "prime-census-128bit.json"
FROZEN = "73863e88"
DECODERS = runpy.run_path(str(HERE / "prime-census.py"))
TRANSPORT = runpy.run_path(str(HERE / "prime-census-128bit.py"))["verify_original_places"]


def integer_ball_proof(basis, cap):
    """Exhaust a conservative integer enlargement of the exact Gram ellipsoid."""
    gram = fmpz_mat(basis) * fmpz_mat(basis).transpose()
    inverse = gram.inv()
    d = len(basis)
    max_z = [math.isqrt(math.floor(cap * Fraction(str(inverse[i, i])))) for i in range(d)]
    scale = 1 << 15
    unit = 1 << 10
    sizes, mu = [], [[Fraction(0) for _ in range(d)] for _ in range(d)]
    for i in range(d):
        for j in range(i):
            prior = sum(mu[i][k] * mu[j][k] * sizes[k] for k in range(j))
            mu[i][j] = (Fraction(int(gram[i, j])) - prior) / sizes[j]
        sizes.append(Fraction(int(gram[i, i])) - sum(mu[i][k]**2 * sizes[k] for k in range(i)))
    weights = [math.floor(w * unit) for w in sizes]
    assert min(weights) > 0
    entries = [[math.floor(scale * x) for x in row] for row in mu]
    errors = [sum(max_z[j] for j in range(i + 1, d) if scale * mu[j][i] != entries[j][i])
              for i in range(d)]
    z = [0] * d
    nodes = leaves = 0

    def visit(i, remaining, partial):
        nonlocal nodes, leaves
        nodes += 1
        if i < 0:
            leaves += 1
            if any(z):
                actual = sum(sum(a*b for a, b in zip(z, col))**2 for col in zip(*basis))
                if 0 < actual <= cap:
                    raise ArithmeticError(f"lower bound failed, found grade {actual}")
            return
        # The true scaled GS coordinate differs from scale*z_i+partial[i]
        # by at most errors[i], since every admissible |z_j| <= max_z[j].
        radius = math.isqrt(remaining // weights[i]) + errors[i]
        low = max(-max_z[i], -((radius + partial[i]) // scale))
        high = min(max_z[i], (radius - partial[i]) // scale)
        for a in range(low, high + 1):
            z[i] = a
            residual = max(0, abs(a * scale + partial[i]) - errors[i])
            cost = residual**2 * weights[i]
            next_partial = [v + a*c for v, c in zip(partial[:i], entries[i][:i])]
            visit(i - 1, remaining - cost, next_partial)
        z[i] = 0

    visit(d - 1, cap * unit * scale**2, [0] * d)
    return {"nodes": nodes, "leaves_repriced": leaves}


def fplll_vector(basis, timeout):
    matrix = "[" + "\n".join("[" + " ".join(map(str, r)) + "]" for r in basis) + "]\n"
    result = subprocess.run(["fplll", "-a", "svp", "-m", "proved"], input=matrix,
                            text=True, capture_output=True, timeout=timeout, check=True)
    word = list(map(int, re.findall(r"-?\d+", result.stdout)))
    assert len(word) == len(basis)
    return word


def main():
    if not __debug__:
        raise ValueError("run with assertions enabled")
    raw = PARENT.read_bytes()
    assert hashlib.sha256(raw).hexdigest().startswith(FROZEN)
    original = {r["residue_mod_64"]: r for r in json.loads(raw)["records"]}
    data = json.loads((HERE / "prime-exceptions-128bit.json").read_text())
    assert hashlib.sha256(raw).hexdigest() == data["parent_sha256"]
    assert {r["residue_mod_64"] for r in data["records"]} == {1, 31, 63}
    for record in data["records"]:
        parent = original[record["residue_mod_64"]]
        assert parent["status"] == "unrun_rank_cutoff" and record["p"] == parent["p"]
        p, d = parent["p"], parent["reduced_rank"]
        factor = DECODERS["reduced_factor"](p, d)
        assert factor == record["reduced_factor"]
        powers = DECODERS["reduced_powers"](p, d, factor)
        basis = DECODERS["kernel_basis"](p, powers, len(factor)-1)
        f = len(factor)-1
        assert DECODERS["order_at_two_power"](p, 2048) == (1024//d)*f
        word = record["original_word"]
        upper = sum(v*v for _, v in word)
        assert upper == record["upper_squared"] > 0
        # The transport routine checks the representative, signed permutations,
        # and actual full prime ideals. It does not determine optimality.
        passed = TRANSPORT({**parent, "reduced_factor": factor, "original_word": word,
                            "squared_minimum": upper})
        assert passed == parent["prime_ideals"]
        if d == 32:
            assert record["lower_squared"] == upper
            proof = integer_ball_proof(basis, upper - 1)
            assert proof == record["integer_lower_proof"]
            assert sum(a*a for a in fplll_vector(basis, 45)) == upper
        else:
            amgm = record["norm_bound_squared"]
            assert (amgm-1)**d < p**(2*f) <= amgm**d
            b = record["certified_anchor"]
            assert record["lower_squared"] == max(amgm, b*b)
            proof = {"algebraic_norm_floor": amgm}
            if b:
                matrix = "[" + "\n".join("["+" ".join(map(str,r))+"]" for r in basis) + "]"
                bkz = subprocess.run(["fplll", "-a", "bkz", "-b", "32", "-bkzmaxloops", "4"],
                                     input=matrix, text=True, capture_output=True, timeout=10)
                if bkz.returncode not in (0, 8):
                    raise RuntimeError(bkz.stderr)
                rows = [list(map(int,re.findall(r"-?\d+",line))) for line in bkz.stdout.splitlines()
                        if re.search(r"\d",line)]
                reduced = fmpz_mat(rows)
                assert abs(int(reduced.det())) == p**f
                rows = [list(map(int,row)) for row in reduced.tolist()]
                assert all(sum(x*v[j] for x,v in zip(row,powers))%p == 0
                           for row in rows for j in range(f))
                augmented = [[b]+[0]*d]+[[0]+row for row in rows]
                result = fplll_vector(augmented, 45)
                assert sum(a*a for a in result) == b*b
                proof["anchored_squared_floor"] = b*b
        print(record["residue_mod_64"], record["lower_squared"], upper, passed, proof)


if __name__ == "__main__":
    main()
