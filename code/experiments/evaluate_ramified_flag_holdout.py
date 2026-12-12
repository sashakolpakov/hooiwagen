"""Compare the frozen ramified-flag holdout with independent exact references."""

import hashlib
import json
from pathlib import Path

from flint import fmpz_mat

from ramified_flag_acquisition import check_against_reference
from run_ramified_flag_holdout import verify_manifest


HERE = Path(__file__).resolve().parent


def main():
    manifest, digest = verify_manifest()
    inputs = {c["id"]: c for c in json.loads((HERE / "ramified_flag_holdout_inputs.json").read_text())}
    refs_path = HERE / "ramified_flag_holdout_truth.json"
    refs = {c["id"]: c for c in json.loads(refs_path.read_text())}
    selected = json.loads((HERE / "ramified_flag_holdout_selector.json").read_text())
    assert selected["manifest_sha256"] == digest
    assert [c["id"] for c in selected["cases"]] == manifest["case_ids"]
    rows = []
    for case in selected["cases"]:
        cid = case["id"]
        ref = refs[cid]
        row = {"id": cid, "selector_status": case["status"], "selector_seconds": case["elapsed_seconds"]}
        if ref.get("censored"):
            row["reference_censored"] = ref["censored"]
        else:
            row.update(minimum=ref["minimum"], minimum_words=len(ref["minima"]),
                       reference_nodes=ref["enumeration_nodes"], reference_seconds=ref["elapsed_seconds"])
        if case["status"] == "complete":
            row.update(selected_energy=case["best"]["energy"],
                       first_best_level=case["best"]["level"],
                       baseline_energy=case["layer_minima_among_columns"][0],
                       lll_calls=case["lll_calls"], candidate_columns_scored=case["candidate_columns_scored"])
        if case["status"] == "complete" and not ref.get("censored"):
            row.update(check_against_reference(case, ref, inputs[cid]))
            row["coverage"] = row["selected_energy"] == row["minimum"]
            row["baseline_coverage"] = row["baseline_energy"] == row["minimum"]
            row["strict_energy_improvement"] = row["selected_energy"] < row["baseline_energy"]
            row["levels_with_nonoptimal_lll_output"] = sum(
                e > row["minimum"] for e in case["layer_minima_among_columns"])
            row["levels_outputting_global_minimum"] = [
                j for j,e in enumerate(case["layer_minima_among_columns"]) if e == row["minimum"]]
            # Exact membership, independent of LLL and of the selected line.
            dim = len(inputs[cid]["G"])
            identity = fmpz_mat([[int(i == j) for j in range(dim)] for i in range(dim)])
            inverse_step = (identity - fmpz_mat(inputs[cid]["J"])).inv()
            coords = fmpz_mat(ref["minima"]).transpose()
            surviving = []
            for _ in range(len(case["layer_minima_among_columns"])):
                surviving.append(sum(
                    all(coords[i,j].denominator == 1 for i in range(dim))
                    for j in range(coords.ncols())))
                coords = inverse_step * coords
            row["global_minima_in_each_flag_lattice"] = surviving
        rows.append(row)
        print(cid, row.get("minimum"), row.get("baseline_energy"), row.get("selected_energy"), flush=True)
    totals = {key: sum(c.get(key,0) for c in rows) for key in (
        "coverage", "baseline_coverage", "strict_energy_improvement", "lll_calls", "candidate_columns_scored",
        "levels_with_nonoptimal_lll_output", "selector_seconds", "reference_nodes", "reference_seconds")}
    report = {"manifest_sha256": digest, "reference_sha256": hashlib.sha256(refs_path.read_bytes()).hexdigest(),
              "cases": rows, "totals": totals}
    (HERE / "ramified_flag_holdout_evaluation.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__ == "__main__":
    main()
