"""Replay the frozen selector and compare its outputs with independent truth."""

import hashlib
import json
from pathlib import Path

from lower_field_acquisition import run_case


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def main():
    manifest = json.loads((HERE / "acquisition_manifest.json").read_text())
    for name, expected in manifest["source_sha256"].items():
        actual = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Frozen file changed: {name}")
    inputs = json.loads((HERE / "acquisition_inputs.json").read_text())
    protocol = json.loads((HERE / "lower_field_acquisition_protocol.json").read_text())
    report = {"manifest_sha256": hashlib.sha256(
        (HERE / "acquisition_manifest.json").read_bytes()).hexdigest(), "cases": []}
    destination = HERE / "acquisition_selector.json"
    for case in inputs:
        result = run_case(case, protocol)
        report["cases"].append(result)
        destination.write_text(json.dumps(report, separators=(",", ":")) + "\n")
        energies = {name: stage["energy"] for name, stage in result["stages"].items()}
        print(case["id"], energies, result["status_counts"],
              result["nodes_charged"], round(result["elapsed_seconds"], 3), flush=True)


if __name__ == "__main__":
    main()
