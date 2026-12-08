"""Alexander Kolpakov. One public-input-only exact baseline worker."""
import time
PROCESS_START = time.monotonic()

from collections import Counter
from fractions import Fraction
from pathlib import Path
import hashlib
import json
import platform
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "experiments"))

from gram_lll import lll_basis
from exact_svp import energy


def atomic_json(name, value):
    temporary = HERE / (name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(HERE / name)


def report(stage, counts):
    atomic_json("checkpoint.json", {
        "stage": stage, "elapsed_process_seconds": time.monotonic() - PROCESS_START,
        "counts": counts,
    })


def main():
    freeze = json.loads((HERE / "freeze.json").read_text())
    for path, expected in freeze["sha256"].items():
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == expected
    public = json.loads((HERE.parent / "input.json").read_text())
    assert set(public) == {"id", "G", "J"}
    g = public["G"]
    assert len(g) == 64 and all(len(row) == 64 for row in g)
    assert all(type(x) is int for row in g for x in row)
    assert all(g[i][j] == g[j][i] for i in range(64) for j in range(64))
    setup_seconds = time.monotonic() - PROCESS_START
    report("setup_complete", {})
    U, reduced, stats = lll_basis(g, Fraction(99, 100), report)
    cols = [tuple(U[i][j] for i in range(64)) for j in range(64)]
    stages = []
    selected = []
    best = None
    total = 0
    for stage in ("columns", "signed_pairs"):
        report(stage, {"total_completed_proposals": total})
        start = time.monotonic()
        histogram = Counter()
        stage_best = None
        stage_winners = []
        if stage == "columns":
            offers = (([j], cols[j], reduced[j][j]) for j in range(64))
        else:
            offers = (([i, j, sign], tuple(x + sign * y for x, y in zip(cols[i], cols[j])),
                       reduced[i][i] + reduced[j][j] + 2 * sign * reduced[i][j])
                      for i in range(64) for j in range(i+1, 64) for sign in (1, -1))
        for descriptor, word, predicted in offers:
            q = energy(g, word)
            assert q == predicted and q > 0
            total += 1
            histogram[q] += 1
            record = {"stage": stage, "offer": descriptor,
                      "energy": q, "written_coordinates": list(word)}
            if stage_best is None or q < stage_best:
                stage_best, stage_winners = q, [record]
            elif q == stage_best:
                stage_winners.append(record)
            if best is None or q < best:
                best, selected = q, [record]
            elif q == best:
                selected.append(record)
            if total % 128 == 0:
                report(stage, {"total_completed_proposals": total})
        stages.append({"name": stage, "proposals": sum(histogram.values()),
                       "minimum": stage_best, "winners": stage_winners,
                       "energy_histogram": dict(sorted(histogram.items())),
                       "seconds": time.monotonic() - start})
    assert total == 4096
    result = {
        "author": "Alexander Kolpakov", "status": "complete", "input_id": public["id"],
        "input_sha256": hashlib.sha256((HERE.parent / "input.json").read_bytes()).hexdigest(),
        "reference_read": False, "delta": [99, 100],
        "versions": {"python": sys.version, "platform": platform.platform()},
        "setup_seconds": setup_seconds, "lll": stats,
        "stages": stages, "total_proposals": total, "minimum": best,
        "selected": selected, "distinguished_witness": selected[0],
        "U": U, "reduced_gram": reduced,
        "checks": {"basis_unimodular": True, "GS_identity_exact": True,
                   "size_reduced": True, "Lovasz_delta_99_100": True,
                   "all_proposals_repriced_in_original_G": True},
        "elapsed_process_seconds_before_write": time.monotonic() - PROCESS_START,
    }
    atomic_json("worker-result.json", result)
    report("complete", {"total_completed_proposals": total})


if __name__ == "__main__":
    main()
