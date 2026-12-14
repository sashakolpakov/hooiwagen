"""Certified Frobenius-eigensection bounds at the panel prime 2^127 + 575."""
import argparse
import json
import math
import runpy
import subprocess
from pathlib import Path
from time import perf_counter

from flint import fmpz_mat, fmpz_mod_poly_ctx

P = 2**127 + 575
D = 64
STRIDE = 16


def image(i):
    k = i*P % (2*D)
    return k % D, (1 if k < D else -1)


def rotate(word, exponent):
    out = [0]*D
    for i, c in enumerate(word):
        k = i+exponent
        out[k % D] = c if (k//D)%2 == 0 else -c
    return out


def plus_basis(powers):
    """Full integral fixed module, followed by the single residue equation."""
    fixed = []
    for i in range(D):
        j, sign = image(i)
        if j < i or (j == i and sign == -1):
            continue
        row = [0]*D
        row[i] = 1
        if i != j:
            row[j] = sign
        fixed.append(row)
    assert len(fixed) == D//2 and fixed[0][0] == 1
    syndromes = []
    for v in fixed:
        a, b = (sum(c*t[k] for c, t in zip(v, powers)) % P for k in (0, 1))
        assert b == 0
        syndromes.append(a)
    assert syndromes[0] == 1
    K = fmpz_mat(len(fixed), len(fixed))
    K[0, 0] = P
    for j in range(1, len(fixed)):
        K[j, 0] = -syndromes[j]
        K[j, j] = 1
    assert abs(K.det()) == P
    A = K*fmpz_mat(fixed)
    C, U = A.lll(transform=True)
    assert C == U*A and abs(U.det()) == 1
    return C


def prove_below(C, bound, deadline):
    """Exact integer sphere enumeration on the rectangular basis' Gram matrix."""
    gram = C*C.transpose()
    d = gram.nrows()
    a = [list(map(int, row)) for row in gram.tolist()]
    previous = 1
    rows, den = [], []
    for i in range(d):
        diagonal = a[i][i]
        assert diagonal > 0
        rows.append(a[i][i:])
        den.append(previous*diagonal)
        for j in range(i+1, d):
            for k in range(i+1, d):
                a[j][k], r = divmod(a[j][k]*diagonal-a[j][i]*a[i][k], previous)
                assert r == 0
        previous = diagonal
    mult = math.lcm(*den)
    w = [mult//v for v in den]
    T = fmpz_mat([[0]*i+r for i, r in enumerate(rows)])
    W = fmpz_mat([[v if i == j else 0 for j in range(d)] for i, v in enumerate(w)])
    assert T.transpose()*W*T == mult*gram
    nodes = 0

    def check(i, tail, budget):
        nonlocal nodes
        nodes += 1
        if nodes % 8192 == 0 and perf_counter() > deadline:
            raise TimeoutError("exact eigensection lower replay exceeded its clock")
        if i < 0:
            assert not any(tail), tail
            return
        pivot, *off = rows[i]
        shift = sum(c*v for c, v in zip(off, tail))
        r = math.isqrt(budget//w[i])
        for v in range(-((shift+r)//pivot), (r-shift)//pivot+1):
            check(i-1, [v]+tail, budget-w[i]*(pivot*v+shift)**2)
    check(d-1, [], bound*mult)
    return nodes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seconds", type=float, default=30)
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("run with Python assertions enabled")
    start = perf_counter()
    base = runpy.run_path(str(Path(__file__).with_name("prime-census.py")))
    factor = base["reduced_factor"](P, D)
    powers = base["reduced_powers"](P, D, factor)
    c = plus_basis(powers)
    encoded = "["+"\n".join("["+" ".join(map(str, r))+"]" for r in c.tolist())+"]"
    out = subprocess.run(["fplll", "-a", "svp", "-m", "proved"], input=encoded,
                         text=True, capture_output=True, check=True, timeout=args.seconds)
    word = list(map(int, out.stdout.strip().strip("[]").split()))
    assert len(word) == D and any(word)
    mu = sum(v*v for v in word)
    minus = rotate(word, 32)
    ring = fmpz_mod_poly_ctx(P)
    x = ring.gen()
    lifted_factor = ring(factor)(x**STRIDE)
    for eigen, w in ((1, word), (-1, minus)):
        assert sum(v*v for v in w) == mu
        assert all(w[image(i)[0]] == eigen*image(i)[1]*w[i] for i in range(D))
        assert ring(w)(x**STRIDE) % lifted_factor == 0
    found_seconds = perf_counter()-start
    nodes = prove_below(c, mu-1, start+args.seconds)
    result = {"p": P, "reduced_rank": D, "reduced_factor": factor, "original_rank": 1024,
              "stride": STRIDE, "eigensection_rank": 32, "both_eigensection_squared_minima": mu,
              "original_squared_minimum_interval_from_eigensections": [(mu+1)//2, mu],
              "plus_word": [[i*STRIDE,v] for i,v in enumerate(word) if v],
              "minus_word": [[i*STRIDE,v] for i,v in enumerate(minus) if v],
              "exact_lower_proof_nodes": nodes, "seconds_to_word": round(found_seconds, 6),
              "total_seconds": round(perf_counter()-start, 6), "solver_time_budget_seconds": args.seconds}
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k not in ('plus_word','minus_word')}, indent=2))
if __name__ == "__main__":
    main()
