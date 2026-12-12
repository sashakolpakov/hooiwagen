"""Replay the separately frozen ramified-flag holdout without reference access.

Run from the repository root. Each worker receives only a public G,J input.
All levels are attempted; timeouts remain in the saved record.
"""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def frozen_source_path(name):
    """Resolve legacy logical paths without rewriting frozen manifest bytes."""
    if name == "ACQUISITION_EXPERIMENT_PROTOCOL.md":
        return ROOT.parent / "notes" / "frozen-source" / name
    return ROOT / name


def verify_manifest():
    path = HERE / "ramified_flag_holdout_manifest.json"
    manifest = json.loads(path.read_text())
    for name, expected in manifest["source_sha256"].items():
        if hashlib.sha256(frozen_source_path(name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Frozen source changed: {name}")
    return manifest, hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    args = parser.parse_args()
    manifest, digest = verify_manifest()
    cases = json.loads((HERE / "ramified_flag_holdout_inputs.json").read_text())
    if args.worker:
        from ramified_flag_acquisition import select
        case = next(c for c in cases if c["id"] == args.worker)
        print(json.dumps(select(case)))
        return
    report = {"manifest_sha256": digest, "cases": []}
    destination = HERE / "ramified_flag_holdout_selector.json"
    for case in cases:
        started = perf_counter()
        try:
            proc = subprocess.run(
                [sys.executable, "-B", str(Path(__file__).resolve()), "--worker", case["id"]],
                capture_output=True, text=True,
                timeout=manifest["selector_timeout_seconds_per_case"], check=True,
            )
            result = json.loads(proc.stdout)
            result["status"] = "complete"
            result["lll_calls"] = len(result["layer_minima_among_columns"])
            result["candidate_columns_scored"] = result["lll_calls"] * len(case["G"])
        except subprocess.TimeoutExpired:
            result = {"id": case["id"], "status": "timeout"}
        except subprocess.CalledProcessError as exc:
            result = {"id": case["id"], "status": "error", "detail": exc.stderr[-2000:]}
        result["elapsed_seconds"] = perf_counter() - started
        report["cases"].append(result)
        destination.write_text(json.dumps(report, indent=2) + "\n")
        print(case["id"], result["status"], result.get("best", {}).get("energy"),
              result.get("best", {}).get("level"), round(result["elapsed_seconds"], 3), flush=True)


if __name__ == "__main__":
    main()
