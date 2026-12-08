"""Score the locked blind output against the separate signed-shell archive."""

import hashlib
import json
from pathlib import Path

from flint import fmpz_mat


HERE = Path(__file__).resolve().parent
FIXTURE = HERE.parent / "no-descent-64"
EXHAUSTIVE = HERE.parent / "half-class-coupling-replay" / "check.out"
LOCK = "e4e2c7213d05ddc431f6a52e9fe126122bef99ba521db4e77c56804be3c9c3f6"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def compare():
    assert sha(HERE / "results.json") == LOCK
    result = load(HERE / "results.json")
    assert result["status"] == "complete"
    bounds = load(FIXTURE / "manifest.json")
    for path in [FIXTURE / "input.json", FIXTURE / "verification-only.json"]:
        assert sha(path) == bounds["artifact_sha256"][path.name]
    assert sha(EXHAUSTIVE) == next(v for k,v in bounds["frozen_sources"].items()
                                   if k.endswith("/check.out"))
    record = EXHAUSTIVE.read_text().split("FE cutoff 4")[1].splitlines()[1]
    assert record.split() == ["signed", "1", "0", "0", "0", "256"]
    public = load(FIXTURE / "input.json")
    g = fmpz_mat(public["G"])
    words = load(FIXTURE / "verification-only.json")["signed_minima_original_written_coordinates"]
    shell = {tuple(w) for w in words}
    assert len(words) == len(shell) == 256

    def energy(x):
        v = fmpz_mat([x])
        return int((v*g*v.transpose())[0, 0])

    assert {energy(x) for x in shell} == {4}
    run = result["run"]
    for item in [*(run[k] for k in ("columns","pairs","raw","corrected","selected")),
                 *run["anchors"]]:
        w = tuple(item["witness"])
        assert energy(w) == item["minimum"]
        assert (w in shell) == (item["minimum"] == 4)
    events = [json.loads(line) for line in (HERE / "progress.jsonl").read_text().splitlines()]
    raw, = [e["values"] for e in events if e["stage"] == "raw_energies"]
    groups = [e["values"] for e in events if e["stage"] == "corrected_energies"]
    assert len(raw) == 4096 and len(groups) == 8
    assert all(len(row) == 4096 for row in groups)
    assert min(raw) == run["raw"]["minimum"]
    for row, item in zip(groups, run["anchors"]):
        assert min(x for x in row if x) == item["minimum"]
        assert row.count(0) == item["zero"]
        assert sum(0 < y < x for x,y in zip(raw,row)) == item["strictly_lower_than_own_target"]
    report = {"result_sha256": LOCK, "exhaustive_reference_sha256": sha(EXHAUSTIVE),
              "verification_only_sha256": sha(FIXTURE / "verification-only.json"),
              "actual_squared_minimum": 4, "verified_distinct_minimizers": len(shell),
              "minimum_search_rerun": False, "raw_attempts": len(raw),
              "corrected_attempts": sum(map(len, groups)),
              "corrected_zero": sum(row.count(0) for row in groups),
              "nonzero_corrected_cheaper_than_own_target":
                  sum(item["strictly_lower_than_own_target"] for item in run["anchors"]),
              "squared_minima": {k:run[k]["minimum"] for k in
                                 ("columns","pairs","raw","corrected","selected")},
              "total_hits": raw.count(4) + sum(row.count(4) for row in groups),
              "wall_seconds": result["elapsed_wall_seconds"]}
    with (HERE / "comparison.json").open("x") as target:
        json.dump(report, target, indent=2)
        target.write("\n")
    print(json.dumps(report))


if __name__ == "__main__":
    compare()
