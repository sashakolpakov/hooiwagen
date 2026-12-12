"""Reproduce the frozen selector and then compare every independent minimum orbit."""
import argparse
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EXP = ROOT / "experiments"
PANEL = ROOT / "research-audits/original-target-2026-12-05/hermitian-projection"
sys.path.insert(0, str(EXP))
from deterministic_gram_lll import lll_basis


def read(path):
    return json.loads(path.read_text())


def save(name, data):
    (HERE / name).write_text(json.dumps(data, indent=2) + "\n")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def entries(column):
    return tuple(map(int, column.entries()))


def column(matrix, j):
    return fmpz_mat([[matrix[i, j]] for i in range(matrix.nrows())])


def field_chart(action):
    n = action.nrows()
    orbit = []
    word = column(action**0, 0)
    for _ in range(n):
        orbit.append(entries(word))
        word = action * word
    basis = fmpz_mat(orbit).transpose()
    numerator, denominator = basis.inv().numer_denom()
    assert numerator * basis == int(denominator) * action**0
    hnf = numerator.transpose().hnf().transpose()
    local = min((local_unit(entries(column(hnf, j)))[0], j) for j in range(n))[1]
    return numerator, denominator, local, local_unit(entries(column(hnf, local)))


def local_unit(coefficients):
    """Exact v_pi and unit residue after repeated division by 1-X."""
    c = list(coefficients)
    if not any(c):
        raise ValueError("zero has no unit part")
    valuation = 0
    while sum(c) % 2 == 0:
        first = (c[0] - sum(c[1:])) // 2
        quotient = [first]
        for entry in c[1:]:
            quotient.append(quotient[-1] + entry)
        assert quotient[0] + quotient[-1] == c[0]
        c = quotient
        valuation += 1
    mask = 0
    for j in range(4):
        if sum(a * math.comb(i, j) for i, a in enumerate(c) if i >= j) % 2:
            mask |= 1 << j
    assert mask & 1
    return valuation, mask


def mul(a, b):
    result = 0
    for i in range(4):
        if b & (1 << i):
            result ^= a << i
    return result & 15


def bit(unit, local):
    inverse = next(i for i in range(1, 16, 2) if mul(i, local) == 1)
    residue = mul(unit, inverse)
    masks = set()
    for _ in range(4):
        masks.add(residue)
        residue = mul(residue, 3)
    assert len(masks) == 4 and min(masks) in (1, 7)
    return int(min(masks) == 7)


def select(cases):
    rows = []
    for case in cases:
        action = fmpz_mat(case["J"])
        n = action.nrows()
        if n < 4 or n & (n-1) or action**n != -(action**0):
            rows.append({"id": case["id"], "eligible": False, "reason": "action not rank one of stated ordinary dimension"})
            continue
        numerator, den, local_col, (val_a, residue_a) = field_chart(action)
        gram = fmpz_mat(case["G"])
        basis = fmpz_mat(lll_basis(case["G"]))
        reduced = basis.transpose() * gram * basis
        j = min(range(n), key=lambda i: (int(reduced[i, i]), i))
        val_x, residue_x = local_unit(entries(numerator * column(basis, j)))
        rows.append({"id": case["id"], "eligible": True, "dimension": n,
                     "chart_denominator": int(den), "hnf_column": local_col,
                     "lll_column": j, "lll_energy": int(reduced[j, j]),
                     "valuation_relative": val_x-val_a,
                     "hnf_unit_mask": residue_a, "lll_unit_mask": residue_x,
                     "prediction": bit(residue_x, residue_a)})
    return rows


def evaluate(cases, prediction):
    references = {r["id"]: r for r in read(EXP / "ramified_pullback_truth.json")["cases"]}
    for path in sorted((PANEL / "truth").glob("*.json")):
        references[path.stem] = read(path)
    ledger = []
    for case, row in zip(cases, prediction, strict=True):
        assert row["id"] == case["id"]
        item = dict(row)
        ledger.append(item)
        if not row["eligible"]:
            continue
        ref = references[case["id"]]
        gram, action = fmpz_mat(case["G"]), fmpz_mat(case["J"])
        n = action.nrows()
        chart, _, _, (_, ref_unit) = field_chart(action)
        assert ref_unit == row["hnf_unit_mask"]
        minimum = ref["minimum"]
        shell = {tuple(w) for w in ref["minima"]}
        remaining = set(shell)
        counts = Counter()
        while remaining:
            start = min(remaining)
            word = fmpz_mat([[x] for x in start])
            original = word
            seen = set()
            digits = set()
            for _ in range(2*n):
                seen.add(entries(word))
                assert int((word.transpose() * gram * word)[0, 0]) == minimum
                val, mask = local_unit(entries(chart * word))
                digits.add((val, bit(mask, ref_unit)))
                word = action * word
            assert word == original and len(seen) == 2*n and seen <= remaining
            assert len(digits) == 1
            _, digit = digits.pop()
            counts[digit] += 1
            remaining -= seen
        assert len(shell) == 2*n*sum(counts.values())
        item.update(minimum=minimum, lll_exact=row["lll_energy"] == minimum,
                    minimum_count=len(shell), orbit_counts=[counts[0], counts[1]],
                    hit_orbits=counts[row["prediction"]], baseline_orbits=counts[0])
    return ledger


def summarize(ledger):
    eligible = [r for r in ledger if r["eligible"]]
    groups = {"all": eligible, "nonprincipal": [r for r in eligible if "fresh-free" not in r["id"]],
              "free controls": [r for r in eligible if "fresh-free" in r["id"]],
              "LLL exact": [r for r in eligible if r["lll_exact"]],
              "LLL misses": [r for r in eligible if not r["lll_exact"]]}
    for label, rows in groups.items():
        totals = [sum(r["orbit_counts"]) for r in rows]
        print(label, len(rows), sum(totals), end=" ")
        for key in ("hit_orbits", "baseline_orbits"):
            print((sum(r[key] > 0 for r in rows),
                   sum(r[key] == t for r, t in zip(rows, totals)),
                   sum(r[key] for r in rows)), end=" ")
        print()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["select", "evaluate"])
    args = parser.parse_args()
    assert digest(HERE / "PROTOCOL.md") == "e2e90ea9787e5ebbaecc0eb0c5820be0a8888e28708373d584e8aaf365f08a2c"
    assert digest(PANEL / "inputs.json") == "0c6d644457790dad68c48025b5822617f94ba205332249be3bb830ab2ff169b6"
    cases = read(PANEL / "inputs.json")
    if args.mode == "select":
        save("predictions.json", select(cases))
    else:
        ledger = evaluate(cases, read(HERE / "predictions.json"))
        save("results.json", ledger)
        summarize(ledger)


if __name__ == "__main__":
    main()
