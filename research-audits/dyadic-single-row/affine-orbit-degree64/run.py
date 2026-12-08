"""One blind invocation of the frozen pilot, adapted to its degree-64 control."""

import hashlib
from importlib import metadata, util
import inspect
import json
from pathlib import Path
import platform
import signal
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PILOT = HERE.parent / "affine-orbit-pilot"
CASE = "degree64-canonical-half-class-product"
VERSION = "6413cd6561a871d8101385ec836daed2548311fd2a0fe4db8a6cb165a7296fdb"
DEPS = ["deterministic_gram_lll.py", "exact_svp.py", "scalar_schur.py", "sunit_probe.py"]


def hash_bytes(data):
    return hashlib.sha256(data).hexdigest()


def save(path, record):
    with path.open("x") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")


def manifest():
    files = [Path(__file__).resolve(), HERE / "protocol.md", PILOT / "run.py",
             PILOT / "protocol.md", PILOT / "frozen.json",
             *(ROOT / "experiments" / filename for filename in DEPS)]
    digests = {str(path.relative_to(ROOT)): hash_bytes(path.read_bytes()) for path in files}
    old = json.loads((PILOT / "frozen.json").read_text())
    for path in [PILOT / "run.py", PILOT / "protocol.md",
                 *(ROOT / "experiments" / filename for filename in DEPS)]:
        key = str(path.relative_to(ROOT))
        assert digests[key] == old["sha256"][key]
    assert hash_bytes((PILOT / "run.py").read_bytes()) == VERSION
    return {"sha256": digests, "python": platform.python_version(),
            "python_flint": metadata.version("python-flint"), "deadline_seconds": 60}


def matrices(path):
    obj = json.loads(path.read_text())
    if isinstance(obj, list):
        assert len(obj) == 1
        obj = obj[0]
    g, j = obj["G"], obj["J"]
    assert all(len(a) == 64 and all(len(row) == 64 and
               all(type(v) is int for v in row) for row in a) for a in (g, j))
    return {"id": CASE, "G": g, "J": j}


def bind(path):
    pair = matrices(path)
    return {"public_path": str(path), "public_file_sha256": hash_bytes(path.read_bytes()),
            "ordered_G_J_sha256": hash_bytes(json.dumps([pair["G"], pair["J"]],
                separators=(",", ":")).encode()), "id": CASE}


def instrument(p):
    # Each edit below either adapts input/dimension or records a completed stage.
    source = inspect.getsource(p.select_case)
    changes = [
        ('case = next(c for c in read(INPUT) if c["id"] == name)', 'case = public_case'),
        ('and d == 32', 'and d == 64'),
        ('    u = gram_lll(g)', '    event("validated")\n    u = gram_lll(g)\n    event("source_lll")'),
        ('    anchors, seen = [], set()', '    event("column_energies", values=values)\n    anchors, seen = [], set()'),
        ('    menu = source.copy()', '    event("anchor_menu", columns=[i+1 for i,_ in anchors])\n    menu = source.copy()'),
        ('    data = {"id": name', '    event("raw_energies", values=raw)\n    data = {"id": name'),
        ('    for i, o in anchors:', '    event("raw_summaries", columns=data["columns"], pairs=data["pairs"], raw=data["raw"])\n    for i, o in anchors:'),
        ('        assert det', '        assert det\n        event("anchor_started", source_column=i+1, orbit_index=det)'),
        ('        b = c * v', '        event("anchor_lll", source_column=i+1)\n        b = c * v'),
        ('        e = energies(g, z)', '        event("residuals_verified", source_column=i+1, count=len(menu))\n        e = energies(g, z)\n        event("corrected_energies", source_column=i+1, values=e)'),
        ('        data["anchors"].append(result)', '        data["anchors"].append(result)\n        event("anchor_complete", **result)'),
    ]
    for old, new in changes:
        assert source.count(old) == 1, old
        source = source.replace(old, new)
    return source


def worker(path):
    start = time.monotonic()
    with (HERE / "progress.jsonl").open("x", buffering=1) as progress:
        def event(stage, **values):
            record = {"stage": stage, "worker_seconds": round(time.monotonic()-start, 4), **values}
            progress.write(json.dumps(record, separators=(",", ":")) + "\n")

        def heartbeat(signum, frame):
            trace = []
            while frame is not None:
                if frame.f_code.co_name == "event":
                    return
                if frame.f_code.co_name in ("select_case", "lll_basis", "ldl", "babai", "energies",
                                             "summary", "determinant", "congruence"):
                    trace.append({"routine": frame.f_code.co_name, "line": frame.f_lineno,
                                  "indices": {key: val for key, val in frame.f_locals.items()
                                              if key in ("i","j","k","n","d") and type(val) is int}})
                frame = frame.f_back
            if trace:
                event("heartbeat", stack=trace)

        event("worker_started")
        signal.signal(signal.SIGALRM, heartbeat)
        signal.setitimer(signal.ITIMER_REAL, 5, 5)
        spec = util.spec_from_file_location("pinned_affine_orbit_pilot", PILOT / "run.py")
        p = util.module_from_spec(spec)
        spec.loader.exec_module(p)
        namespace = {**vars(p), "public_case": matrices(path), "event": event}
        exec(compile(instrument(p), "<pinned degree64 selector>", "exec"), namespace)
        result = namespace["select_case"](CASE)
        signal.setitimer(signal.ITIMER_REAL, 0)
        print(json.dumps(result))


def select(path):
    assert json.loads((HERE / "frozen.json").read_text()) == manifest()
    receipt = bind(path)
    save(HERE / "public-receipt.json", receipt)
    start = time.monotonic()
    try:
        proc = subprocess.run([sys.executable, "-B", __file__, "worker", str(path)],
                              capture_output=True, text=True, timeout=60)
        if proc.returncode:
            result = {"status": "failed", "stderr": proc.stderr[-4000:]}
        else:
            result = {"status": "complete", "run": json.loads(proc.stdout)}
    except subprocess.TimeoutExpired:
        result = {"status": "timeout"}
    result["elapsed_wall_seconds"] = round(time.monotonic()-start, 4)
    result["public"] = receipt
    progress = HERE / "progress.jsonl"
    events = [json.loads(line) for line in progress.read_text().splitlines()
              if line.endswith("}")] if progress.exists() else []
    result["completed_anchors"] = sum(row["stage"] == "anchor_complete" for row in events)
    result["scored_raw"] = sum(len(row["values"]) for row in events if row["stage"] == "raw_energies")
    result["scored_corrected"] = sum(len(row["values"]) for row in events if row["stage"] == "corrected_energies")
    save(HERE / "results.json", result)
    print(result["status"], result["elapsed_wall_seconds"], result["completed_anchors"],
          result["scored_raw"], result["scored_corrected"])


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "freeze":
        save(HERE / "frozen.json", manifest())
    elif mode == "select":
        select(Path(sys.argv[2]).resolve())
    elif mode == "worker":
        worker(Path(sys.argv[2]))
    else:
        raise ValueError(mode)
