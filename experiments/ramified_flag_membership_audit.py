"""Independently check the ten original ramified-layer results by exact algebra.

Uses the saved first-shell and selector outputs. Does not run the layer selector.
"""
import argparse
import json
from pathlib import Path

from flint import fmpq_mat, fmpz_mat

from deterministic_gram_lll import lll_basis


HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_text())


def integer_columns(matrix):
    return sum(all(matrix[i, j].denominator == 1 for i in range(matrix.nrows()))
               for j in range(matrix.ncols()))


def audit():
    cases = {c["id"]: c for c in read("acquisition_inputs.json")}
    shells = {c["id"]: c for c in read("acquisition_truth.json")}
    root = {c["id"]: c for c in read("acquisition_selector.json")["cases"]}
    records = read("ramified_flag_acquisition.json")
    if len(cases) != 10 or {c["id"] for c in records} != set(cases) or len(records) != len(cases):
        raise ValueError("Expected the saved ten-input follow-up")
    results = []
    detail = None
    for out in records:
        name = out["id"]
        case = cases[name]
        g, j = fmpz_mat(case["G"]), fmpz_mat(case["J"])
        n = g.nrows()
        identity = fmpz_mat(n, n, [int(row == col) for row in range(n) for col in range(n)])
        step = identity - j
        w = fmpz_mat(n, 1, out["best"]["word"])
        depth = out["best"]["level"]
        truth = shells[name]
        energy = int((w.transpose() * g * w)[0, 0])
        if energy != out["best"]["energy"] or energy != truth["minimum"]:
            raise ValueError(f"Wrong original energy on {name}")
        if list(w.entries()) not in truth["minima"]:
            raise ValueError(f"Word missing from complete shell on {name}")
        if ((step**depth).inv() * w).numer_denom()[1] != 1:
            raise ValueError(f"Word outside selected layer on {name}")
        rows = fmpz_mat(out["line_basis_rows"])
        for k in range(4):
            power = (j ** (k*n//4)) * w
            if [rows[k, h] for h in range(n)] != power.entries():
                raise ValueError(f"Incorrect quartic power at {k} on {name}")

        # Restriction to four pivot columns is an isomorphism on the row span.
        reduced, rank = fmpq_mat(rows).rref()
        if rank != 4:
            raise ValueError("Unexpected line dimension")
        cols = [next(h for h in range(n) if reduced[k, h]) for k in range(rank)]
        pivot = fmpz_mat([[rows[k, h] for h in cols] for k in range(rank)]).inv()
        words = fmpz_mat(truth["minima"])
        readings = fmpz_mat([[words[k, h] for h in cols] for k in range(words.nrows())])
        residual = fmpq_mat(words) - readings * pivot * rows
        hits = sum(not any(residual[k, h] for h in range(n)) for k in range(words.nrows()))
        smith = rows.snf()
        factors = [int(smith[k, k]) for k in range(rank)]
        if hits != out["comparison"]["shell_vectors_on_selected_line"]:
            raise ValueError(f"Wrong line-shell count on {name}")
        results.append({"id": name, "energy": energy, "selected_layer": depth,
                        "layers_with_optimal_columns": [i for i, value in enumerate(
                            out["layer_minima_among_columns"]) if value == energy],
                        "line_shell_words": hits, "line_smith_factors": factors})

        if name == "fresh-nonfree-2":
            all_lll = fmpq_mat(fmpz_mat(lll_basis(case["G"])))
            eight = fmpq_mat(fmpz_mat([a["vector"] for a in root[name]["anchors"]]).transpose())
            candidates = [fmpq_mat(words.transpose()), eight, all_lll]
            levels = []
            inverse = step.inv()
            for level in range(n+1):
                counts = [integer_columns(vectors) for vectors in candidates]
                levels.append({"j": level, "root_shell_surviving": counts[0],
                               "root_first_eight_surviving": counts[1],
                               "root_all_lll_surviving": counts[2]})
                if counts == [0, 0, 0]:
                    break
                candidates = [inverse * vectors for vectors in candidates]
            if levels[-1]["root_shell_surviving"] != 0:
                raise ValueError("Unexpected survival in twice the lattice")
            detail = levels
    return {"cases": results, "seed_two_nested_membership": detail}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.dumps(audit(), indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")
