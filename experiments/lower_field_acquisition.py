"""Frozen, input-only acquisition of short vectors on small conductor subspaces.

The input is an integer Gram matrix G and its integral primitive dyadic scalar
action J. The optimizer accepts no cap, target energy, or supplied vector.
Its witness is an upper bound on the original minimum.
"""
import argparse
import hashlib
import json
import time
from collections import Counter
from functools import reduce
from math import gcd
from pathlib import Path

from flint import fmpz_mat

from deterministic_gram_lll import lll_basis
from exact_svp import NodeLimit, enumerate_minimum


def int_rows(matrix):
    return [[int(value) for value in row] for row in matrix.tolist()]


def eye(d):
    return fmpz_mat(d, d, [int(i == j) for i in range(d) for j in range(d)])


def vector(column):
    return tuple(int(column[i, 0]) for i in range(column.nrows()))


def field_degree(action):
    ident = eye(action.nrows())
    power = action
    n = 1
    while n <= action.nrows():
        if power == -ident:
            return n
        power = power * power
        n *= 2
    raise ValueError("J does not have primitive dyadic order in this dimension")


def rational_span(rows):
    reduced, denominator, rank = fmpz_mat(rows).rref()
    entries = [int(reduced[i, j]) for i in range(rank) for j in range(reduced.ncols())]
    divisor = reduce(gcd, entries, abs(int(denominator)))
    sign = 1 if denominator > 0 else -1
    return rank, tuple(sign * x // divisor for x in entries)


def saturated_basis(signature, d):
    """Use the row lattice of rational-span generators to saturate their columns."""
    rank, entries = signature
    generators = fmpz_mat(rank, d, entries).transpose()
    row_hnf = generators.hnf()
    row_basis = fmpz_mat([[row_hnf[i, j] for j in range(rank)] for i in range(rank)])
    basis, denominator = (generators * row_basis.inv()).numer_denom()
    # generators = basis * row_basis. The coordinate rows of basis span Z^rank
    # since row_basis generates exactly the row lattice of generators.
    if denominator != 1 or basis * row_basis != generators:
        raise ArithmeticError("Nonintegral basis for purported saturated lattice")
    check = basis.hnf()
    if any(check[i, j] != int(i == j) for i in range(d) for j in range(rank)):
        raise ArithmeticError("Failed saturated-lattice certificate")
    return basis


def matrix_input(data, name):
    values = data[name]
    if not values or any(len(row) != len(values) for row in values):
        raise ValueError(f"{name} must be a nonempty square matrix")
    if any(type(x) is not int for row in values for x in row):
        raise ValueError(f"{name} must contain exact JSON integers")
    return fmpz_mat(values)


def update_best(stages, stage, energy, vectors):
    record = stages[stage]
    if record["energy"] is None or energy < record["energy"]:
        record.update(energy=energy, vectors=set())
    if energy == record["energy"]:
        record["vectors"].update(vectors)


def run_case(data, protocol):
    started = time.monotonic()
    gram = matrix_input(data, "G")
    action = matrix_input(data, "J")
    d = gram.nrows()
    if action.nrows() != d or gram != gram.transpose() or action.transpose() * gram * action != gram:
        raise ValueError("Incompatible Gram matrix and scalar action")
    n = field_degree(action)
    if n < 2 or d % n:
        raise ValueError("Expected a positive integral ring rank and degree at least two")
    m = max([x for x in protocol["subfield_degrees"] if 2 * x <= n // 2] or [1])
    stride = n // m
    reduced = fmpz_mat(lll_basis(int_rows(gram)))
    reduced_gram = reduced.transpose() * gram * reduced
    order = sorted(range(d), key=lambda j: (int(reduced_gram[j, j]), j))[:protocol["anchors"]]
    anchors = []
    phases = []
    for j in order:
        u = fmpz_mat(d, 1, [reduced[i, j] for i in range(d)])
        anchors.append({"lll_column": j, "energy": int(reduced_gram[j, j]), "vector": vector(u)})
        orbit = []
        for _ in range(n):
            orbit.append(vector(u))
            u = action * u
        phases.append(orbit)

    stages = {s: {"energy": None, "vectors": set()} for s in ("anchors", "singletons", "pairs")}
    for a in anchors:
        u = a["vector"]
        update_best(stages, "anchors", a["energy"], (u, tuple(-z for z in u)))

    records = []
    seen = {}
    solved = {}
    statuses = Counter()
    paid = 0
    rank_histogram = Counter()

    def consider(i, j=None, t=0):
        nonlocal paid
        stage = "singletons" if j is None else "pairs"
        rows = [phases[i][k * stride] for k in range(m)]
        if j is not None:
            rows.extend(phases[j][t + k * stride] for k in range(m))
        signature = rational_span(rows)
        rank = signature[0]
        rank_histogram[rank] += 1
        index = len(records)
        record = {"i": i, "j": j, "t": t, "rank": rank}
        records.append(record)
        if rank == 0 or rank == d:
            record["status"] = "zero_rank" if rank == 0 else "ambient_rank"
        elif signature in seen:
            ref = seen[signature]
            record.update(status="duplicate", reference=ref)
            if ref in solved:
                value, words = solved[ref]
                update_best(stages, stage, value, words)
        else:
            seen[signature] = index
            available = min(protocol["nodes_per_child"], protocol["nodes_per_case"] - paid)
            if available == 0:
                record.update(status="budget_exhausted", nodes_charged=0)
            else:
                basis = saturated_basis(signature, d)
                child_gram = basis.transpose() * gram * basis
                transform = fmpz_mat(lll_basis(int_rows(child_gram)))
                basis = basis * transform
                small = transform.transpose() * child_gram * transform
                bound = int(small[0, 0])
                record["child_upper"] = bound
                try:
                    value, coords, nodes = enumerate_minimum(int_rows(small), bound, available)
                except NodeLimit:
                    record.update(status="node_cap", nodes_charged=available)
                    paid += available
                else:
                    words = tuple(vector(basis * fmpz_mat(rank, 1, w)) for w in coords)
                    w = fmpz_mat(d, 1, min(words))
                    if (w.transpose() * gram * w)[0, 0] != value:
                        raise ArithmeticError("Child witness failed original-metric verification")
                    record.update(status="complete", energy=value, witness=vector(w),
                                  ties=len(words), nodes_charged=nodes)
                    paid += nodes
                    solved[index] = (value, words)
                    update_best(stages, stage, value, words)
        statuses[record["status"]] += 1

    for i in range(len(anchors)):
        consider(i)
    for i in range(len(anchors)):
        for j in range(i, len(anchors)):
            for t in range(stride):
                consider(i, j, t)

    for record in stages.values():
        record["vectors"] = sorted(record["vectors"])
    return {"id": data.get("id"), "dimension": d, "n": n, "m": m,
            "anchors": anchors, "stages": stages, "children": records,
            "status_counts": dict(statuses), "rank_counts": dict(rank_histogram),
            "attempted": len(records), "nodes_charged": paid,
            "elapsed_seconds": time.monotonic() - started}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    protocol_path = Path(__file__).with_name("lower_field_acquisition_protocol.json")
    frozen = protocol_path.read_bytes()
    protocol = json.loads(frozen)
    data = json.loads(args.input.read_text())
    cases = data if isinstance(data, list) else [data]
    result = {"protocol_sha256": hashlib.sha256(frozen).hexdigest(),
              "selector_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "cases": [run_case(case, protocol) for case in cases]}
    output = json.dumps(result, separators=(",", ":")) + "\n"
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
