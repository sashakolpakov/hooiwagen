"""Certify the half-field correlation improvement on the remaining d=64 case."""
import argparse
import json
import math
import runpy
import subprocess
from pathlib import Path
from time import perf_counter

from flint import fmpz_mat, fmpz_mod_poly_ctx


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seconds", type=float, default=30)
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("run with Python assertions enabled")
    folder = Path(__file__).resolve().parent
    solver = runpy.run_path(str(folder/"prime-census.py"))
    eigen_solver = runpy.run_path(str(folder/"prime-census-128bit-eigen.py"))
    eigen = json.loads((folder/"prime-census-128bit-eigen.json").read_text())
    p = eigen["p"]
    d = 32
    eta = eigen["both_eigensection_squared_minima"]
    start = perf_counter()
    F = eigen["reduced_factor"]
    assert F[0] == p-1 and len(F) == 3
    G = [1, -(F[1]*F[1]+2) % p, 1]
    ring = fmpz_mod_poly_ctx(p)
    x = ring.gen()
    assert ring(G).is_irreducible() and ring(G)(x*x) % ring(F) == 0
    powers = solver["reduced_powers"](p, d, G)
    basis = fmpz_mat(solver["kernel_basis"](p, powers, 2))
    encoded = "["+"\n".join("["+" ".join(map(str,r))+"]" for r in basis.tolist())+"]"
    res = subprocess.run(["fplll", "-a", "svp", "-m", "proved"], input=encoded,
                         text=True, capture_output=True, check=True, timeout=args.seconds)
    word = list(map(int, res.stdout.strip().strip("[]").split()))
    assert len(word) == d and any(word) and ring(word) % ring(G) == 0
    g = sum(c*c for c in word)
    nodes = eigen_solver["prove_below"](basis, g-1, start+args.seconds)
    field_bound = math.isqrt((g-1)//d)+1
    analytic_bound = 44
    assert (d*(analytic_bound-1)**2)**8 < p <= (d*analytic_bound**2)**8
    result = {"p": p, "local_dimension": 64, "even_field_dimension": d, "contracted_factor": G,
              "contraction_index": p*p, "exact_contraction_squared_minimum": g,
              "contraction_word_in_even_field": word, "contraction_word_in_original_X":
                  [[i*32, c] for i, c in enumerate(word) if c],
              "exact_lower_proof_nodes": nodes, "eigensection_squared_minimum": eta,
              "coefficient_lower_from_norm": analytic_bound, "coefficient_lower_from_contraction": field_bound,
              "lower_from_norm": (eta+1)//2+analytic_bound,
              "original_squared_minimum_interval": [(eta+1)//2+field_bound, eta],
              "seconds_budget": args.seconds, "elapsed_seconds": round(perf_counter()-start, 6)}
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k: v for k, v in result.items() if "word" not in k}, indent=2))


if __name__ == "__main__":
    main()
