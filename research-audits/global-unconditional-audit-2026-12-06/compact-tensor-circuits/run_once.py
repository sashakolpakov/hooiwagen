"""Freeze sources, then run the fixed panel once with an aggregate deadline."""
import datetime
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCES = ["PROTOCOL.md", "build_cardinality.py", "check_cardinality.py",
           "run_panel.py", "run_once.py"]


def main():
    for name in ("freeze.json", "results.json", "process.json"):
        if (HERE / name).exists():
            raise SystemExit(f"Refusing to replace existing {name}")
    frozen = {"frozen_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
              "before_any_construction_run": True,
              "aggregate_cap_seconds": 30,
              "sha256": {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()
                         for name in SOURCES}}
    (HERE / "freeze.json").write_text(json.dumps(frozen, indent=2, sort_keys=True) + "\n")
    begin = time.perf_counter()
    result = {"aggregate_cap_seconds": 30}
    with (HERE / "process.stdout").open("wb") as out, (HERE / "process.stderr").open("wb") as err:
        try:
            process = subprocess.run([sys.executable, "-B", str(HERE / "run_panel.py")],
                                     cwd=HERE, stdout=out, stderr=err, timeout=30)
            result.update(status="PASS" if process.returncode == 0 else "FAILED",
                          returncode=process.returncode)
        except subprocess.TimeoutExpired:
            result.update(status="TIMEOUT", returncode=None)
    result["wall_seconds"] = time.perf_counter() - begin
    (HERE / "process.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result))
    raise SystemExit(0 if result["status"] == "PASS" else 1)


if __name__ == "__main__":
    main()
