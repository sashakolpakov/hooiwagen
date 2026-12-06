"""Run the public depth-three checker once per holdout with eight CPU seconds per GP.

Run `python3 experiments/ramified_flag_certificate_holdout.py` on a POSIX host.
Only after all eight attempts does it open the independent reference. The JSON
retains every timeout, its CPU consumption and the last completed progress
checkpoint. No geometric conclusions are drawn from partial searches.
"""

import hashlib
import json
from pathlib import Path
import resource
from time import perf_counter

from ramified_flag_certificate import CpuLimitReached, certify


HERE = Path(__file__).resolve().parent
INPUT = HERE / "ramified_flag_holdout_inputs.json"
TRUTH = HERE / "ramified_flag_holdout_truth.json"
OUTPUT = HERE / "ramified_flag_certificate_holdout.json"
DEPTH = 3
CPU_SECONDS = 8


def digest(data):
    return hashlib.sha256(data).hexdigest()


def words_digest(words):
    return digest(json.dumps(sorted(words), separators=(",", ":")).encode())


def child_cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def save(report):
    OUTPUT.write_text(json.dumps(report, indent=2) + "\n")


def main():
    source = INPUT.read_bytes()
    cases = json.loads(source)
    if [row["id"] for row in cases] != [f"fresh-nonfree-{i}" for i in range(4, 12)]:
        raise ValueError("Unexpected holdout IDs or order")
    data = {
        "public_input_sha256": digest(source),
        "checker_sha256": digest((HERE / "ramified_flag_certificate.py").read_bytes()),
        "harness_sha256": digest(Path(__file__).read_bytes()),
        "depth": DEPTH, "gp_cpu_limit_seconds": CPU_SECONDS, "gp_attempts_per_case": 1,
        "reference_status": "unopened", "cases": [],
    }
    actual = {}
    for case in cases:
        row = {"case": case["id"]}
        start, cpu_start = perf_counter(), child_cpu()
        try:
            cert = certify(case, DEPTH, cpu_limit=CPU_SECONDS, include_minima=True)
            words = cert.pop("minimum_words")
            actual[case["id"]] = words
            cert["certified_minimum_word_sha256"] = words_digest(words)
            row.update(status="certified", certificate=cert)
        except CpuLimitReached as exc:
            row.update(status="cpu_timeout", signal=exc.signum)
            if exc.progress and exc.progress[0][0] == 0:
                _, cap, orbit_idx, glue_idx = exc.progress[0]
                row.update(incumbent=cap, incumbent_orbit_index=orbit_idx, projection_glue_index=glue_idx)
            checkpoints = [p for p in exc.progress if p[0] == 1]
            if checkpoints:
                _, states, short, tail, hits = checkpoints[-1]
                row["last_checkpoint"] = {
                    "affine_calls_completed": states-1, "projected_nodes": short,
                    "affine_nodes": tail, "oriented_nonzero_witnesses": hits,
                }
        except (ArithmeticError, RuntimeError, ValueError) as exc:
            row.update(status="error", error=str(exc))
        row["gp_cpu_seconds"] = round(child_cpu()-cpu_start, 3)
        row["wall_seconds"] = round(perf_counter()-start, 3)
        data["cases"].append(row)
        save(data)
        print(case["id"], row["status"], f"{row['gp_cpu_seconds']:.3f} CPU s", flush=True)

    # Commit the complete blind record above before opening the reference file.
    reference_bytes = TRUTH.read_bytes()
    refs = {r["id"]: r for r in json.loads(reference_bytes)}
    data["reference_sha256"] = digest(reference_bytes)
    for row in data["cases"]:
        ref = refs[row["case"]]
        if ref.get("censored"):
            row["reference"] = {"status": "censored", "reason": ref["censored"]}
            continue
        expected = sorted(tuple(w) for w in ref["minima"])
        check = {"minimum": ref["minimum"], "minimum_word_count": len(expected),
                 "minimum_words_sha256": words_digest(expected)}
        if row["case"] in actual:
            check["minimum_matches"] = ref["minimum"] == row["certificate"]["certified_minimum"]
            check["all_minimum_words_match_exactly"] = actual[row["case"]] == expected
        row["reference"] = check
    data["reference_status"] = "opened_after_all_attempts"
    rows = data["cases"]
    data["totals"] = {
        "certified": sum(r["status"] == "certified" for r in rows),
        "timeouts": sum(r["status"] == "cpu_timeout" for r in rows),
        "errors": sum(r["status"] == "error" for r in rows),
        "certified_shells_verified_exactly": sum(
            r["reference"].get("all_minimum_words_match_exactly", False) for r in rows),
        "gp_cpu_seconds": round(sum(r["gp_cpu_seconds"] for r in rows), 3),
        "wall_seconds": round(sum(r["wall_seconds"] for r in rows), 3),
    }
    save(data)
    print(OUTPUT, data["totals"], flush=True)
    if any(r["reference"].get("all_minimum_words_match_exactly") is False for r in rows):
        raise ArithmeticError("Independent minimum sets differ")


if __name__ == "__main__":
    main()
