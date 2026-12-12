"""Evaluate frozen acquisition outputs against independently certified shells."""

import hashlib
import json
from collections import Counter
from pathlib import Path

from flint import fmpz_mat


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def frozen_source_path(name):
    """Resolve legacy logical paths without rewriting frozen manifest bytes."""
    if name == "ACQUISITION_EXPERIMENT_PROTOCOL.md":
        return ROOT.parent / "notes" / "frozen-source" / name
    return ROOT / name


def rotated_words(words, action, degree):
    matrix = fmpz_mat(action)
    result = set()
    for word in words:
        key = tuple(word)
        if key in result:
            continue
        column = fmpz_mat(len(word), 1, word)
        for _ in range(2 * degree):
            result.add(tuple(int(column[i, 0]) for i in range(len(word))))
            column = matrix * column
    return result


def energy(gram, word):
    return sum(x * sum(a * y for a, y in zip(row, word))
               for x, row in zip(word, gram))


def main():
    manifest_path = HERE / "acquisition_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    for name, expected in manifest["source_sha256"].items():
        assert hashlib.sha256(frozen_source_path(name).read_bytes()).hexdigest() == expected, name
    inputs = {row["id"]: row for row in json.loads(
        (HERE / "acquisition_inputs.json").read_text())}
    reference = {row["id"]: row for row in json.loads(
        (HERE / "acquisition_truth.json").read_text())}
    selected = json.loads((HERE / "acquisition_selector.json").read_text())
    assert selected["manifest_sha256"] == hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    assert [row["id"] for row in selected["cases"]] == manifest["case_ids"]
    rows = []
    statuses = Counter()
    for result in selected["cases"]:
        case_id = result["id"]
        data = inputs[case_id]
        truth = reference[case_id]
        statuses.update(result["status_counts"])
        if truth.get("censored"):
            rows.append({"id": case_id, "reference_censored": truth["censored"]})
            continue
        gold = {tuple(v) for v in truth["minima"]}
        assert all(energy(data["G"], v) == truth["minimum"] for v in gold)
        assert rotated_words(gold, data["J"], result["n"]) == gold
        stages = {}
        for name, stage in result["stages"].items():
            assert all(energy(data["G"], v) == stage["energy"] for v in stage["vectors"])
            closure = rotated_words(stage["vectors"], data["J"], result["n"])
            captured = closure & gold
            assert len(captured) % (2 * result["n"]) == 0
            stages[name] = {"best_energy": stage["energy"],
                            "minimum_words_recovered": len(captured),
                            "minimum_orbits_recovered": len(captured) // (2 * result["n"])}
        verified_best = min(stage["energy"] for stage in result["stages"].values())
        complete = not any(result["status_counts"].get(key, 0)
                           for key in ("node_cap", "budget_exhausted"))
        failed_children = [child for child in result["children"]
                           if child["status"] == "complete"
                           and child["energy"] > truth["minimum"]]
        row = {"id": case_id, "minimum": truth["minimum"],
               "minimum_words": len(gold),
               "minimum_orbits": len(gold) // (2 * result["n"]),
               "selected_energy": verified_best, "stages": stages,
               "coverage": verified_best == truth["minimum"],
               "selection_complete": complete,
               "strict_pair_improvement": stages["pairs"]["best_energy"]
                   < min(stages["anchors"]["best_energy"], stages["singletons"]["best_energy"]),
               "pair_adds_optimal_orbits": stages["pairs"]["minimum_orbits_recovered"]
                   > max(stages["anchors"]["minimum_orbits_recovered"],
                         stages["singletons"]["minimum_orbits_recovered"]),
               "attempted": result["attempted"],
               "status_counts": result["status_counts"],
               "completed_nonoptimal_children": len(failed_children),
               "nodes_in_nonoptimal_children": sum(
                   child["nodes_charged"] for child in failed_children),
               "selector_nodes": result["nodes_charged"],
               "selector_seconds": result["elapsed_seconds"],
               "truth_certification_nodes": truth["enumeration_nodes"],
               "truth_seconds": truth["elapsed_seconds"],
               "canonical_energy_orbits": truth["q0_orbit_counts"]}
        rows.append(row)
        print(case_id, truth["minimum"], verified_best,
              {name: stage["minimum_orbits_recovered"] for name, stage in stages.items()},
              flush=True)
    report = {"manifest_sha256": selected["manifest_sha256"],
              "reference_sha256": hashlib.sha256(
                  (HERE / "acquisition_truth.json").read_bytes()).hexdigest(),
              "cases": rows, "total_statuses": dict(statuses),
              "covered_cases": sum(row.get("coverage", False) for row in rows),
              "certified_failures": [row["id"] for row in rows
                  if row.get("selection_complete") and not row["coverage"]],
              "selector_nodes": sum(row.get("selector_nodes", 0) for row in rows),
              "completed_nonoptimal_children": sum(
                  row.get("completed_nonoptimal_children", 0) for row in rows),
              "nodes_in_nonoptimal_children": sum(
                  row.get("nodes_in_nonoptimal_children", 0) for row in rows),
              "selector_seconds": sum(row.get("selector_seconds", 0) for row in rows),
              "truth_certification_nodes": sum(row.get("truth_certification_nodes", 0) for row in rows),
              "truth_seconds": sum(row.get("truth_seconds", 0) for row in rows)}
    (HERE / "acquisition_evaluation.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
