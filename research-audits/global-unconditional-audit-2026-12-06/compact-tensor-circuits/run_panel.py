"""Single fixed construction panel, with incremental result checkpoints."""
import hashlib
import json
import time
from pathlib import Path

from build_cardinality import build
from check_cardinality import CheckError, check, expand_check


HERE = Path(__file__).resolve().parent


def save(report):
    temporary = HERE / "results.partial.json"
    temporary.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    temporary.replace(HERE / "results.json")


def main():
    started = time.perf_counter()
    report = {"status": "running", "fixed_sizes": [3, 15, 63, 127],
              "cases": [], "expanded_controls": [], "corruption_rejected": False}
    save(report)
    for m in report["fixed_sizes"]:
        begin = time.perf_counter()
        certificate = build(m)
        built = time.perf_counter()
        blob = json.dumps(certificate, separators=(",", ":")).encode()
        path = HERE / f"cardinality-{m}.json"
        path.write_bytes(blob)
        restored = json.loads(path.read_bytes())
        serialized = time.perf_counter()
        metrics = check(restored)
        finished = time.perf_counter()
        assert metrics["formal_degree_zero_simplified"] == m + 1
        metrics.update({"construction_seconds": built - begin,
                        "serialization_roundtrip_seconds": serialized - built,
                        "verification_seconds": finished - serialized,
                        "case_seconds": finished - begin,
                        "serialized_bytes": len(blob),
                        "certificate_sha256": hashlib.sha256(blob).hexdigest(),
                        "certificate_file": path.name})
        report["cases"].append(metrics)
        if m == 3:
            report["expanded_controls"].append(expand_check(restored))
            broken = json.loads(blob)
            broken["stages"][1]["steps"][0][3] = broken["zero"]
            try:
                check(broken)
            except CheckError as exc:
                report["corruption_rejected"] = True
                report["corruption_reason"] = str(exc)
            else:
                raise AssertionError("corrupted derivation accepted")
        report["wall_seconds_so_far"] = time.perf_counter() - started
        save(report)
    report["expanded_controls"].append(expand_check(build(5)))
    report["status"] = "PASS"
    report["wall_seconds"] = time.perf_counter() - started
    save(report)
    print(json.dumps({"status": report["status"], "cases": len(report["cases"]),
                      "wall_seconds": report["wall_seconds"]}))


if __name__ == "__main__":
    main()
