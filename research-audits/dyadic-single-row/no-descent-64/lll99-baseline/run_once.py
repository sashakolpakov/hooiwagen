"""Alexander Kolpakov. Enforce one attempt and a 60-second worker deadline."""
from pathlib import Path
import datetime
import hashlib
import json
import platform
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent


def write(name, value):
    (HERE / name).write_text(json.dumps(value, indent=2) + "\n")


def main():
    ledger = HERE / "attempt.json"
    with ledger.open("x") as output:
        json.dump({"author": "Alexander Kolpakov", "attempt": 1, "deadline_seconds": 60,
                   "started_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                   "python": sys.version, "platform": platform.platform()}, output, indent=2)
        output.write("\n")
    start = time.monotonic()
    process = subprocess.Popen([sys.executable, "-B", str(HERE / "worker.py")],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    timed_out = False
    try:
        stdout, stderr = process.communicate(timeout=max(0.001, 60 - (time.monotonic() - start)))
    except subprocess.TimeoutExpired:
        timed_out = True
        process.kill()
        stdout, stderr = process.communicate()
    elapsed = time.monotonic() - start
    (HERE / "worker.stdout").write_bytes(stdout)
    (HERE / "worker.stderr").write_bytes(stderr)
    checkpoint = json.loads((HERE / "checkpoint.json").read_text()) if (HERE / "checkpoint.json").exists() else None
    result = {"author": "Alexander Kolpakov", "attempt": 1,
              "status": "timeout" if timed_out else "error" if process.returncode else "complete",
              "deadline_seconds": 60, "elapsed_launch_to_reap_seconds": elapsed,
              "return_code": process.returncode, "reference_read": False,
              "checkpoint": checkpoint}
    if not timed_out and process.returncode == 0:
        result["worker_result"] = json.loads((HERE / "worker-result.json").read_text())
        result["worker_result_sha256"] = hashlib.sha256((HERE / "worker-result.json").read_bytes()).hexdigest()
    else:
        result["winner"] = None
        result["note"] = "No completed baseline winner; no retry."
    write("result.json", result)
    print(json.dumps({key: result[key] for key in ["status", "elapsed_launch_to_reap_seconds", "reference_read"]}, indent=2))


if __name__ == "__main__":
    main()
