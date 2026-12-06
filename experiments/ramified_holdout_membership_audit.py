"""Audit saved held-out shell energies, line membership and ramified depths.

This checker makes no optimization calls. It reconstructs on each selected
quartic line from four pivot coordinates and tests lattice membership by integer
divisibility derived from (1-J)(1+J+...+J^(n-1))=2I.
"""
import argparse
import hashlib
import json
from pathlib import Path

from flint import fmpq_mat, fmpz_mat


HERE = Path(__file__).resolve().parent
PREFIX = "ramified_flag_holdout_"


def read(name):
    return json.loads((HERE / (PREFIX + name + ".json")).read_text())


def named(items):
    return {item["id"]: item for item in items}


def check_case(case, selection, truth, reported):
    g = fmpz_mat(case["G"])
    j = fmpz_mat(case["J"])
    n = j.nrows()
    words = fmpz_mat(truth["minima"])
    mu = truth["minimum"]
    costs = words * g * words.transpose()
    if any(costs[k, k] != mu for k in range(words.nrows())):
        raise ValueError("A reference word has incorrect energy")

    identity = fmpz_mat(n, n, [int(k == l) for k in range(n) for l in range(n)])
    current = identity
    inverse_numerator = fmpz_mat(n, n)
    for _ in range(n):
        inverse_numerator += current
        current = j * current
    if current != -identity or (identity - j) * inverse_numerator != 2 * identity:
        raise ValueError("Invalid dyadic identity")
    first = fmpz_mat(n, 1, truth["minima"][0])
    orbit = set()
    for _ in range(2*n):
        orbit.add(tuple(int(x) for x in first.entries()))
        first = j * first
    if len(orbit) != 2*n or len(orbit) != words.nrows() or orbit != set(map(tuple, truth["minima"])):
        raise ValueError("The reference is not exactly one full orbit")

    best = selection["best"]
    w = fmpz_mat(n, 1, best["word"])
    if (w.transpose() * g * w)[0, 0] != best["energy"]:
        raise ValueError("Recorded selected word has incorrect energy")
    line = fmpz_mat(selection["line_basis_rows"])
    m = line.nrows()
    v = w
    root = j**(n//m)
    for k in range(m):
        if any(line[k,l] != v[l,0] for l in range(n)):
            raise ValueError("Incorrect field line in selector data")
        v = root * v
    echelon, rank = fmpq_mat(line).rref()
    if rank != m or m != 4:
        raise ValueError("Unexpected field-line dimension")
    pivots = [next(l for l in range(n) if echelon[k,l]) for k in range(m)]
    small = fmpz_mat([[line[k,l] for l in pivots] for k in range(m)])
    readings = fmpz_mat([[words[k,l] for l in pivots] for k in range(words.nrows())])
    error = readings * small.inv() * line - fmpq_mat(words)
    hits = sum(all(error[k,l] == 0 for l in range(n)) for k in range(words.nrows()))

    survivor_counts = []
    numerators = words.transpose()
    modulus = 1
    for _ in range(n):
        count = sum(all(numerators[l,k] % modulus == 0 for l in range(n))
                    for k in range(words.nrows()))
        survivor_counts.append(count)
        if count == 0:
            # Nested layers imply that all the remaining counts vanish.
            survivor_counts.extend([0] * (n - len(survivor_counts)))
            break
        numerators = inverse_numerator * numerators
        modulus *= 2
    if hits != reported["shell_vectors_on_selected_line"] or survivor_counts != reported["global_minima_in_each_flag_lattice"]:
        raise ValueError("Independent reproduction differs from the held-out report")
    is_optimal = tuple(best["word"]) in orbit
    if is_optimal != (best["energy"] == mu):
        raise ValueError("Inconsistent selected-word status")
    return {"id": case["id"], "reference_words_verified": words.nrows(), "minimum": mu,
            "baseline": selection["layer_minima_among_columns"][0],
            "selected_energy": best["energy"], "selected_layer": best["level"],
            "selected_word_in_shell": is_optimal, "shell_members_on_selected_line": hits,
            "one_complete_signed_rotation_orbit": True, "survivors_by_layer": survivor_counts}


def audit():
    cases = read("inputs")
    selections = named(read("selector")["cases"])
    references = named(read("truth"))
    evaluated = named(read("evaluation")["cases"])
    expected = [f"fresh-nonfree-{i}" for i in range(4,12)]
    if [c["id"] for c in cases] != expected:
        raise ValueError("Unexpected holdout")
    rows = [check_case(c, selections[c["id"]], references[c["id"]], evaluated[c["id"]]) for c in cases]
    fingerprints = {name: hashlib.sha256((HERE / (PREFIX+name+".json")).read_bytes()).hexdigest()
                    for name in ("inputs","selector","truth","evaluation")}
    return {"panel": "previously untouched nonprincipal seeds 4 through 11",
            "input_sha256": fingerprints, "cases": rows,
            "verified_reference_words": sum(r["reference_words_verified"] for r in rows),
            "selected_words_attaining_minimum": sum(r["selected_word_in_shell"] for r in rows),
            "lines_containing_a_minimum": sum(r["shell_members_on_selected_line"] > 0 for r in rows),
            "positive_layers_lose_entire_first_shell_on_miss":
                [r["id"] for r in rows if not r["selected_word_in_shell"] and r["survivors_by_layer"][1] == 0]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.dumps(audit(), indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")
