"""Prove each predeclared d<=16 lower bound using fraction-free Gram minors."""
import argparse
import json
import math
from pathlib import Path
from time import perf_counter

from flint import fmpz_mat


def lower_bound(record):
    p, d = record["p"], record["reduced_rank"]
    factor = record["reduced_factor"]
    f = len(factor)-1
    # These monic polynomial multiples give a second exact basis of the kernel.
    rows = [[0]*d for _ in range(d)]
    for j in range(f):
        rows[j][j] = p
    for j in range(d-f):
        rows[j+f][j:j+f+1] = factor
    B = fmpz_mat(rows)
    C, U = B.lll(transform=True)
    assert C == U*B and abs(U.det()) == 1 and abs(C.det()) == p**f
    a = [list(map(int, row)) for row in (C*C.transpose()).tolist()]
    previous = 1
    minors, denominators = [], []
    for i in range(d):
        diagonal = a[i][i]
        assert diagonal > 0
        minors.append(a[i][i:].copy())
        denominators.append(previous*diagonal)
        for j in range(i+1, d):
            for k in range(i+1, d):
                numerator = a[j][k]*diagonal-a[j][i]*a[i][k]
                a[j][k], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = diagonal
    multiple = math.lcm(*denominators)
    weights = [multiple//denominator for denominator in denominators]
    # Before relying on the decomposition, verify the entire common-denominator
    # polynomial identity against the original integer Gram.
    triangular = fmpz_mat([[0]*i+row for i, row in enumerate(minors)])
    D = fmpz_mat([[weight if i == j else 0 for j in range(d)] for i, weight in enumerate(weights)])
    assert triangular.transpose()*D*triangular == (C*C.transpose())*multiple
    nodes = 0

    def reject(i, remaining, tail):
        nonlocal nodes
        nodes += 1
        if i < 0:
            assert not any(tail), (p, tail)
            return
        pivot, *rest = minors[i]
        k = sum(x*y for x, y in zip(rest, tail))
        radius = math.isqrt(remaining//weights[i])
        low, high = -((k+radius)//pivot), (radius-k)//pivot
        for v in range(low, high+1):
            reject(i-1, remaining-weights[i]*(pivot*v+k)**2, [v]+tail)

    reject(d-1, (record["squared_minimum"]-1)*multiple, [])
    return nodes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path, nargs="+")
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("run with Python assertions enabled")
    for source in args.panel:
        started = perf_counter()
        records = [r for r in json.loads(source.read_text())["records"] if r["reduced_rank"] <= 16]
        assert records and all(r["status"] == "certified" for r in records)
        nodes = sum(lower_bound(r) for r in records)
        print(json.dumps({"panel": source.name, "exact_lower_bounds": len(records),
                          "fraction_free_nodes": nodes, "seconds": round(perf_counter()-started, 6)}))


if __name__ == "__main__":
    main()
