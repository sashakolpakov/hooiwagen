"""Replay the matched rank-1024 parity controls with a shared verified basis."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from time import perf_counter

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent


def load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


census = load("prime-census")
eigen = load("prime-census-128bit-eigen")
glue = load("prime-glue")
transports = load("verify_prime_transports")


def reduce_rows(rows, *options):
    data = "[" + "\n".join("[" + " ".join(map(str, row)) + "]" for row in rows) + "]"
    run = subprocess.run(["fplll", *options], input=data, text=True,
                         capture_output=True, check=True, timeout=60)
    return [list(map(int, row.split())) for row in re.findall(r"\[([\s\d-]+)\]", run.stdout)]


def prepare(bits):
    p = 2**(bits-1) + 63
    while not fmpz(p).is_prime():
        p += 128
    assert p.bit_length() == bits and census.order_at_two_power(p, 2048) == 32
    factor = census.reduced_factor(p, 64)
    powers = census.reduced_powers(p, 64, factor)
    ring = fmpz_mod_poly_ctx(p)
    assert len(factor) == 3 and ring(factor).is_irreducible()
    # Each control uses the same Frobenius action (p = 63 modulo 128).
    eigen.P = p
    section = eigen.plus_basis(powers)
    rows = section.tolist()
    [word] = reduce_rows(rows, "-a", "svp", "-m", "proved")
    eta = sum(v*v for v in word)
    assert len(word) == 64 and eta > 0 and ring(word) % ring(factor) == 0
    assert all(word[eigen.image(i)[0]] == eigen.image(i)[1]*v for i,v in enumerate(word))
    eigen.prove_below(section, eta-1, perf_counter()+60)
    pivot_row = next(i for i,row in enumerate(rows) if row[0] % 2)
    pivot = rows[pivot_row]
    for i, row in enumerate(rows):
        if i != pivot_row and row[0] % 2:
            rows[i] = [x - y for x, y in zip(row, pivot)]
    rows[pivot_row] = [2*x for x in pivot]
    rows = reduce_rows(rows, "-a", "hkz")
    M = fmpz_mat(rows)
    assert M.nrows() == 32 and M.ncols() == 64 and (M*M.transpose()).det() == 4*p*p*2**31
    for row in rows:
        assert row[0] % 2 == row[32] == 0 and ring(row) % ring(factor) == 0
        assert all(row[eigen.image(i)[0]] == eigen.image(i)[1]*v for i,v in enumerate(row))
    weights, centered, bounds = glue.decomposition(M, eta)
    assert max(sum(b*abs(row[i]) for b,row in zip(bounds,rows)) for i in range(64)) < 2**26
    table = [[eta,0], weights, *centered, *rows]
    data = "\n".join(" ".join(map(str,row)) for row in table) + "\n"
    return p, factor, eta, word, data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, required=True, choices=(128,160))
    parser.add_argument("--method", choices=("baseline","selective","both"), default="both")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    start = perf_counter()
    p, factor, eta, eigenword, data = prepare(args.bits)
    result = dict(p=p, bits=args.bits, factor=factor, eigen_squared_minimum=eta,
                  setup_seconds=perf_counter()-start,
                  input_sha256=hashlib.sha256(data.encode()).hexdigest(), arms={})
    sources = {"baseline":"prime-glue.cpp", "selective":"prime-parity-selective.cpp"}
    with tempfile.TemporaryDirectory() as tmp:
        for method,source in sources.items():
            if args.method not in ("both",method):
                continue
            exe = Path(tmp) / method
            start = perf_counter()
            subprocess.run([os.environ.get("CXX","c++"), "-O3", "-std=c++17",
                            str(HERE/source), "-o", str(exe)], check=True)
            compile_seconds = perf_counter()-start
            run = subprocess.run([str(exe)], input=data, text=True, capture_output=True,
                                 check=True, timeout=90)
            arm = json.loads(run.stdout)
            word = arm.get("local_word",eigenword)
            original = [[16*i,v] for i,v in enumerate(word) if v]
            record = dict(status="certified", p=p, reduced_rank=64, reduced_factor=factor,
                          original_word=original, squared_minimum=arm["squared_minimum"], prime_ideals=32)
            arm.update(places_verified=transports.verify_record(record,1024),
                       original_word=original, compile_seconds=compile_seconds)
            result["arms"][method] = arm
    minima = {arm["squared_minimum"] for arm in result["arms"].values()}
    assert len(minima) == 1
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
