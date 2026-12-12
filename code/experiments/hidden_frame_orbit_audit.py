"""Post-selection audit of the two rational orbit seeds in the frozen one-cut run."""
import argparse
import json
from pathlib import Path
from flint import fmpz_mat
from hidden_frame_acquisition import HERE, N, D, fixtures, make_case, vector, verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    opts = parser.parse_args()
    _, manifest_hash = verify()
    ledger = json.loads((HERE / "hidden_frame_acquisition_selector.json").read_text())
    assert ledger["manifest_sha256"] == manifest_hash
    saved = {r["id"]: r for r in ledger["cases"]}
    records = []
    for case in fixtures():
        public, chart = make_case(*case)
        record = saved[public["id"]]
        selected = {p["branch"]: p for p in record["proposals"]}
        metrics = {}
        for arm in ("column", "pair"):
            first = selected.get(arm + "0")
            if not first:
                metrics[arm] = {"status": "seed_unavailable"}
                continue
            numerator = vector(chart * fmpz_mat(D, 1, first["word"]))
            nonzero = [any(numerator[:N]), any(numerator[N:])]
            assert any(nonzero)
            kind = "mixed" if all(nonzero) else "first_track" if nonzero[0] else "second_track"
            child = next((t for t in record["tasks"] if t["name"] == "saturated orbit " + arm), {})
            captured = child.get("unsigned_axes_from_all_norm_four")
            available = 0 if kind == "mixed" else N
            if captured is not None:
                assert 0 <= captured <= available
            metrics[arm] = {"seed_grade": first["grade"], "hidden_support": kind,
                            "axes_in_saturation_unsigned": available,
                            "orbit_pricer_status": child.get("lll_status", child.get("status", "unstarted")),
                            "axes_found_by_orbit_pricer_unsigned": captured}
        records.append({"id": public["id"], "seeds": metrics})
    data = {"post_selection_diagnostic": True, "manifest_sha256": manifest_hash, "cases": records}
    result = json.dumps(data, indent=2) + "\n"
    if opts.output:
        opts.output.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
