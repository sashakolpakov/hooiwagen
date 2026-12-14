"""Exact two-eigensection SVP certificate at the 128-bit class-63 panel prime."""
import argparse
import hashlib
import json
import os
import re
import runpy
import subprocess
import tempfile
from fractions import Fraction
from math import isqrt
from pathlib import Path
from time import perf_counter

from flint import fmpz_mat, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
D = 32
SCALE = 1 << 14
GRAM_SCALE = 256
COST_SCALE = 16


def make_basis(p, factor):
    base = runpy.run_path(str(HERE / "prime-census.py"))
    eig = runpy.run_path(str(HERE / "prime-census-128bit-eigen.py"))
    powers = base["reduced_powers"](p, 64, factor)
    previous = eig["plus_basis"](powers)
    rows = [list(map(int, row)) for row in previous.tolist()]
    k = next(j for j, row in enumerate(rows) if row[0] % 2)
    for j, row in enumerate(rows):
        if j != k and row[0] % 2:
            rows[j] = [a-b for a, b in zip(row, rows[k])]
    rows[k] = [2*a for a in rows[k]]
    lattice = fmpz_mat(rows)
    data = "[" + "\n".join("["+" ".join(map(str, r))+"]" for r in rows) + "]"
    hkz = subprocess.run(["fplll", "-a", "hkz"], input=data, text=True,
                         capture_output=True, check=True, timeout=30)
    reduced = [list(map(int, line.split())) for line in re.findall(r"\[([\s\d-]+)\]", hkz.stdout)]
    basis = fmpz_mat(reduced)
    assert basis.nrows() == D and basis.ncols() == 64
    for row in reduced:
        assert row[0] % 2 == row[32] == 0
        assert all(row[eig["image"](i)[0]] == eig["image"](i)[1] * row[i] for i in range(64))
        assert all(sum(a * t[j] for a, t in zip(row, powers)) % p == 0 for j in (0, 1))
    assert (basis*basis.transpose()).det() == (lattice*lattice.transpose()).det() == 4*p*p*2**31
    return basis


def decomposition(basis, g):
    gram = basis * basis.transpose()
    a = [list(map(int, r)) for r in gram.tolist()]
    gs, mu, previous = [], [], 1
    for i in range(D):
        diag = a[i][i]
        gs.append(Fraction(diag, previous))
        mu.append([Fraction(a[i][j], diag) if j >= i else Fraction(0) for j in range(D)])
        for j in range(i+1, D):
            for k in range(i+1, D):
                a[j][k], r = divmod(a[j][k]*diag - a[j][i]*a[i][k], previous)
                assert r == 0
        previous = diag
    assert all(sum(gs[k]*mu[k][i]*mu[k][j] for k in range(min(i,j)+1))
               == int(gram[i,j]) for i in range(D) for j in range(i+1))
    pivot = [int(v*GRAM_SCALE) for v in gs]
    centered = [[round(v*SCALE) for v in row] for row in mu]
    assert min(pivot) > 0
    # Bound every loop candidate, including the first candidate rejected at each end.
    radius = 4*g
    bounds = [0] * D
    for i in reversed(range(D)):
        shift = sum(abs(centered[i][j])*bounds[j] for j in range(i+1, D))
        err = sum(bounds[i+1:])
        max_adjusted = isqrt(((radius*COST_SCALE+1)*GRAM_SCALE*SCALE**2)//(pivot[i]*COST_SCALE))+1
        bounds[i] = (shift+err+max_adjusted)//SCALE+3
        assert (max_adjusted+2*SCALE)**2*pivot[i] < 2**63
        assert bounds[i] < 2**30 and shift+err < 2**62
    assert sum(bounds) < 2**30
    return pivot, centered, bounds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seconds", type=float, default=240)
    parser.add_argument("--plain", action="store_true", help="use only the two eigensection identities")
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("Run with Python assertions enabled")
    start = perf_counter()
    eigen = json.loads((HERE/"prime-census-128bit-eigen.json").read_text())
    p, F = eigen["p"], eigen["reduced_factor"]
    eta = eigen["both_eigensection_squared_minima"]
    drop = 0
    if not args.plain:
        contraction = json.loads((HERE/"prime-census-128bit-correlation.json").read_text())
        assert contraction["p"] == p and contraction["coefficient_lower_from_contraction"] == 69
        drop = 2*contraction["coefficient_lower_from_contraction"]
    assert eta == 1068
    basis = make_basis(p, F)
    pivot, centered, bounds = decomposition(basis, eta)
    rows = [list(map(int, r)) for r in basis.tolist()]
    assert max(sum(b*abs(rows[j][i]) for j,b in enumerate(bounds)) for i in range(64)) < 2**26
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"glue"
        subprocess.run([os.getenv("CXX", "c++"), "-std=c++17", "-O3", str(HERE/"prime-glue.cpp"),
                        "-o", str(exe)], check=True)
        input_lines = [[eta,drop],pivot]+centered+rows
        data = "\n".join(" ".join(map(str,row)) for row in input_lines)+"\n"
        raw = subprocess.run([str(exe)], input=data, text=True, stdout=subprocess.PIPE,
                             check=True, timeout=args.seconds)
    result = json.loads(raw.stdout)
    g = result["squared_minimum"]
    if "local_word" in result:
        word = result["local_word"]
    else:
        assert g == eta
        word = [0]*64
        for e,v in eigen["plus_word"]:
            word[e//16] = v
    ring = fmpz_mod_poly_ctx(p)
    x = ring.gen()
    assert len(word) == 64 and any(word) and sum(v*v for v in word) == g
    assert ring(word)(x**16) % ring(F)(x**16) == 0
    result.update({"p":p, "eigen_minimum":eta, "correlation_coefficient_floor":drop//2,
                   "original_word":[[i*16,v] for i,v in enumerate(word) if v],
                   "search_time_limit_seconds":args.seconds,
                   "total_seconds":round(perf_counter()-start,6),
                   "enumerator_sha256":hashlib.sha256((HERE/"prime-glue.cpp").read_bytes()).hexdigest()})
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if "word" not in k}, indent=2))


if __name__ == "__main__":
    main()
