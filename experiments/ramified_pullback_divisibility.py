"""Post-hoc scalar divisibility replay on the recorded physical flag columns.

Reads public matrices and the recorded bases. No reference shell or child solve
enters candidate generation. It compares with the frozen line search afterwards.
"""
import argparse
import json
from pathlib import Path

from flint import fmpz_mat
from lower_field_acquisition import eye, field_degree, vector

HERE = Path(__file__).resolve().parent


def halve_if_integral(col):
    values = [int(x) for x in col.entries()]
    if any(x % 2 for x in values):
        return None
    return fmpz_mat(len(values), 1, [x // 2 for x in values])


def score(case, levels):
    gram, action = fmpz_mat(case["G"]), fmpz_mat(case["J"])
    n, dim = field_degree(action), gram.nrows()
    ident = eye(dim)
    gaussian = ident + action ** (n // 2)
    eta = action ** (n // 4)
    assert (ident - action ** (n // 2)) * gaussian == 2 * ident
    quarter = {}
    for k in (1, 3, 5, 7):
        u = eta ** k
        quarter[k] = ident + u + u ** 2 + u ** 3
        assert (ident - u) * quarter[k] == 2 * ident
    best = {}
    stats = {"physical_columns": 0, "gaussian_integrality_tests": 0,
             "gaussian_divisions": 0, "quartic_integrality_tests": 0,
             "quartic_divisions": 0}
    power = ident
    step = ident - action
    for level in levels:
        if level["status"] == "complete":
            physical = power * fmpz_mat(level["pullback_columns"]).transpose()
            for col, word in enumerate(physical.transpose().tolist()):
                stats["physical_columns"] += 1
                w = fmpz_mat(dim, 1, word)
                depth = 0
                while True:
                    stats["gaussian_integrality_tests"] += 1
                    trial = halve_if_integral(gaussian * w)
                    if trial is None:
                        break
                    depth += 1
                    stats["gaussian_divisions"] += 1
                    w = trial
                if depth > 3:
                    raise ArithmeticError("A primitive flag column has excessive Gaussian valuation")
                candidates = [(0, w)]
                for k, numerator in quarter.items():
                    stats["quartic_integrality_tests"] += 1
                    trial = halve_if_integral(numerator * w)
                    if trial is not None:
                        stats["quartic_divisions"] += 1
                        candidates.append((k, trial))
                for k, candidate in candidates:
                    energy = int((candidate.transpose() * gram * candidate)[0,0])
                    result = {"energy": energy, "level": level["level"], "column": col,
                              "gaussian_divisions": depth, "quartic_exponent": k,
                              "word": vector(candidate)}
                    names = ("gaussian", "with_quartic") if k == 0 else ("with_quartic",)
                    for name in names:
                        if name not in best or energy < best[name]["energy"]:
                            best[name] = result
        power = step * power
    return {"id": case["id"], **best, "work": stats}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    inputs = json.loads((HERE / "ramified_pullback_inputs.json").read_text())
    ledger = json.loads((HERE / "ramified_pullback_selector.json").read_text())
    records = {r["id"]: r for r in ledger["cases"]}
    rows = [score(case, records[case["id"]]["levels"]) for case in inputs]
    reference = json.loads((HERE / "ramified_pullback_evaluation.json").read_text())
    comparison = {r["id"]: r for r in reference["cases"]}
    for row in rows:
        case = comparison[row["id"]]
        row["physical_line_minimum"] = case["branches"]["physical_lines"]["energy"]
        row["ambient_minimum"] = case["minimum"]
        if row["with_quartic"]["energy"] < row["physical_line_minimum"]:
            raise ArithmeticError("An integral quotient escaped its saturated quartic line")
    result = {"study": "post-hoc diagnostic", "frozen_manifest_sha256": ledger["manifest_sha256"], "cases": rows}
    text = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
