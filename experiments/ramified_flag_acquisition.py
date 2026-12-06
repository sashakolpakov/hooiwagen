"""Select field lines from a ramified lattice flag using the input Gram and action."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from flint import fmpz_mat

from lower_field_acquisition import eye, field_degree, int_rows, lll_basis, vector


HERE = Path(__file__).resolve().parent


def select(case):
    gram = fmpz_mat(case["G"])
    action = fmpz_mat(case["J"])
    dim = gram.nrows()
    degree = field_degree(action)
    rank = dim // degree
    identity = eye(dim)
    step = identity - action
    if dim % degree or action.transpose() * gram * action != gram:
        raise ValueError("Incompatible action and metric")
    layer = identity
    energies = []
    best = None
    for j in range(degree):
        if abs(layer.det()) != 2 ** (j * rank):
            raise ArithmeticError("Wrong ramified index")
        restricted = layer.transpose() * gram * layer
        reduced = fmpz_mat(lll_basis(int_rows(restricted)))
        original = layer * reduced
        norms = original.transpose() * gram * original
        energy, col = min((int(norms[k, k]), k) for k in range(dim))
        energies.append(energy)
        if best is None or energy < best["energy"]:
            word = fmpz_mat(dim, 1, [original[i, col] for i in range(dim)])
            best = {"energy": energy, "level": j, "lll_column": col, "word": vector(word)}
        layer = (step * layer).transpose().hnf().transpose()
    if layer != 2 * identity:
        raise ArithmeticError("Ramification flag did not reach twice the lattice")

    # Form the lower-field line before making any comparison with a reference.
    m = min(4, degree)
    generator = action ** (degree // m)
    word = fmpz_mat(dim, 1, best["word"])
    line = []
    for _ in range(m):
        line.append(vector(word))
        word = generator * word
    if fmpz_mat(line).rank() != m:
        raise ArithmeticError("Unexpected rational field-line dimension")
    return {"id": case["id"], "layer_minima_among_columns": energies,
            "best": best, "line_basis_rows": line}


def check_against_reference(record, reference, case):
    gram = fmpz_mat(case["G"])
    word = fmpz_mat(gram.nrows(), 1, record["best"]["word"])
    if int((word.transpose() * gram * word)[0, 0]) != record["best"]["energy"]:
        raise ArithmeticError("Incorrect original energy")
    shell = {tuple(x) for x in reference["minima"]}
    if (vector(word) in shell) != (record["best"]["energy"] == reference["minimum"]):
        raise ArithmeticError("Inconsistent shell and energy comparison")
    rows = fmpz_mat(record["line_basis_rows"])
    kernel, nullity = rows.nullspace()
    if kernel.rank() != nullity or nullity + rows.rank() != gram.nrows():
        raise ArithmeticError("Incomplete rational annihilator")
    values = fmpz_mat(reference["minima"]) * kernel
    return {"independent_minimum": reference["minimum"],
            "shell_vectors_on_selected_line": sum(
                not any(values[i, j] for j in range(nullity)) for i in range(values.nrows()))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", help="Run only the named case")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--compare", action="store_true", help="Compare after all selections finish")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    cases = json.loads((HERE / "acquisition_inputs.json").read_text())
    if args.case:
        cases = [c for c in cases if c["id"] == args.case]
        if not cases:
            parser.error("Unknown case")
    if args.jobs == 1:
        results = list(map(select, cases))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            results = list(pool.map(select, cases))
    if args.compare:
        refs = json.loads((HERE / "acquisition_truth.json").read_text())
        truth = {case["id"]: case for case in refs}
        for rec, case in zip(results, cases):
            rec["comparison"] = check_against_reference(rec, truth[rec["id"]], case)
    document = json.dumps(results, indent=2) + "\n"
    if args.output:
        args.output.write_text(document)
    else:
        print(document, end="")


if __name__ == "__main__":
    main()
