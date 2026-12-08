"""Freeze and price all PARI qflllgram columns on the critical-band panel."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import signal
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from time import perf_counter


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GEN = ROOT / "experiments/acoustic_first_shell.py"
GP = "/opt/homebrew/bin/gp"
CAP = 15
ALPHAS = ("1/5", "1/4", "1/2", "1")
DEGREES = (32, 64, 128, 256)


def dump(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def freeze():
    from importlib.util import module_from_spec, spec_from_file_location

    spec = spec_from_file_location("rail", GEN)
    rail = module_from_spec(spec)
    spec.loader.exec_module(rail)
    paths = [HERE / "cases.json", HERE / "protocol.json", HERE / "manifest.json"]
    if any(p.exists() for p in paths):
        raise FileExistsError("Existing freeze")
    cases = []
    for n in DEGREES:
        for label in ALPHAS:
            alpha = Fraction(label)
            exponent = n * alpha.numerator // alpha.denominator
            B = 1 << exponent
            A = rail.rail_diagonal(n, B)
            # Full length n incurs a signed wrap; the best over all n lengths
            # also equals the best over lengths 1 through n-1.
            interval_energies = [A * k - 2 * B * (k - 1) for k in range(1, n)]
            interval_energies.append(A * n - 2 * B * (n - 2))
            best = min(interval_energies)
            assert best == (A if A >= 2 * B else 2 * B + (A - 2 * B) * (n - 1))
            cases.append({"id": f"n{n}-b{exponent}", "n": n, "alpha": label,
                          "exponent": exponent, "A": A, "B": B, "interval_min": best,
                          "best_interval_lengths": [i for i, q in enumerate(interval_energies, 1) if q == best]})
    dump(paths[0], cases)
    dump(paths[1], {
        "purpose": "Supplied-chart deterministic exploration on all 16 specified pairs. Existing alpha=1 controls overlap prior work. No coverage inference.",
        "matrix": "A*I-B*(J+transpose(J)); J sends e_i to e_(i+1), signed wrap.",
        "rail": "B=2^floor(alpha*n), A least odd >=1+2B*cos(pi/n); exact radical enclosure in hashed generator.",
        "order": "Increasing degree; alpha=1/5,1/4,1/2,1. At most two concurrent cases.",
        "algorithm": "Vanilla PARI qflllgram(G,0), process EVERY column in returned order, including sign/rotation-related proposals. /opt/homebrew/bin/gp -fq -s 256M; no enumeration or additional rounding/reduction.",
        "validation": "Compare exact GP v^t G v with Python signed-adjacency formula; assert dimension, gcd=1, strictly positive energy. Record all completed column energy, peak, l2-squared and hash; retain first best full vector and count all ties, all strict improvements. Signed-interval comparator includes all lengths 1..n and wrap.",
        "time_limit": "Hard 15 wall seconds from worker launch inclusive of GP launch, LLL, pricing, validation and output. Kill process group on timeout; count every previously flushed validated column. GP LLL termination timestamp is receipt of ready marker, wall rather than CPU time. No retries.",
        "scope": "An improvement proves a strict upper bound on SVP and excludes interval optimality. Equal or worse and timeouts give no general lower bound. No hidden acquisition or quantum computation.",
    })
    dump(paths[2], {
        "sources_sha256": {p.name: sha(p) for p in [Path(__file__), GEN, *paths[:2]]},
        "gp_binary_sha256": sha(Path(GP)),
        "gp_version": subprocess.run([GP, "--version"], text=True, capture_output=True, check=True).stderr.strip(),
        "python": platform.python_version(), "platform": platform.platform(),
    })


def emit(item):
    print(json.dumps(item, separators=(",", ":")), flush=True)


def worker(case):
    n, A, B = case["n"], case["A"], case["B"]
    program = f"""
n={n};a={A};b={B};
J=matid(n);J=matconcat([J[,2..n],-J[,1]]);G=a*matid(n)-b*(J+J~);
U=qflllgram(G,0);if(matsize(U)!=[n,n],error("shape"));
print("ready");
for(j=1,n,v=U[,j];print([v~*(G*v),Vec(v)]));
quit;
"""
    with tempfile.TemporaryFile(mode="w+") as errors:
        start = perf_counter()
        gp = subprocess.Popen([GP, "-fq", "-s", "256M"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                              stderr=errors, text=True)
        gp.stdin.write(program)
        gp.stdin.close()
        ready = False
        count = 0
        for line in gp.stdout:
            if line.strip() == "ready":
                assert not ready
                ready = True
                emit({"type": "ready", "seconds": perf_counter() - start})
                continue
            assert ready and count < n
            gp_energy, v = json.loads(line)
            assert len(v) == n and math.gcd(*v) == 1
            squared = sum(x * x for x in v)
            cross = sum(a * b for a, b in zip(v, v[1:])) - v[-1] * v[0]
            energy = A * squared - 2 * B * cross
            assert gp_energy == energy and energy > 0
            count += 1
            emit({"type": "column", "j": count, "energy": energy, "peak": max(map(abs, v)),
                  "squared_coefficient_norm": squared, "v": v})
        ret = gp.wait()
        errors.seek(0)
        stderr = errors.read().strip()
        if ret or stderr or not ready or count != n:
            raise RuntimeError(f"GP return={ret}; columns={count}/{n}; stderr={stderr}")
        emit({"type": "done"})


def one(case):
    start = perf_counter()
    proc = subprocess.Popen([sys.executable, str(Path(__file__)), "--worker", case["id"]],
                            start_new_session=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    status = "completed"
    try:
        out, err = proc.communicate(timeout=max(0.001, CAP - (perf_counter() - start)))
        if proc.returncode:
            status = "error"
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        out, err = proc.communicate()
        status = "timeout"
    elapsed = perf_counter() - start
    columns = []
    ready = None
    best = None
    best_vector = None
    complete = False
    # A killed writer can leave a partial last record. Only full records count.
    for line in out.splitlines(keepends=True):
        if not line.endswith(b"\n"):
            assert status != "completed"
            continue
        item = json.loads(line)
        event = item.pop("type")
        if event == "ready":
            ready = item["seconds"]
        elif event == "column":
            v = item.pop("v")
            digest = hashlib.sha256(json.dumps(v, separators=(",", ":")).encode()).hexdigest()
            item["v_sha256"] = digest
            columns.append(item)
            if best is None or item["energy"] < best:
                best = item["energy"]
                best_vector = v
        elif event == "done":
            complete = True
        else:
            raise ValueError(event)
    if status == "completed":
        assert complete and len(columns) == case["n"]
    base = case["interval_min"]
    return {**case, "status": status, "elapsed_seconds": elapsed, "lll_ready_seconds": ready,
            "proposals_checked": len(columns), "uninspected_columns": case["n"] - len(columns),
            "best_lll_energy": best, "min_with_interval_incumbent": min(base, best) if best is not None else base,
            "columns_strictly_below_interval": sum(c["energy"] < base for c in columns),
            "columns_equal_to_interval": sum(c["energy"] == base for c in columns),
            "best_column_indices": [c["j"] for c in columns if c["energy"] == best],
            "peak_of_first_best": max(map(abs, best_vector)) if best_vector is not None else None,
            "peak_across_all_checked": max((c["peak"] for c in columns), default=None),
            "first_best_vector": best_vector, "columns": columns, "diagnostics": err.decode(errors="replace").strip()}


def run(cases):
    target = HERE / "results.json"
    if target.exists():
        raise FileExistsError("Existing ledger")
    manifest = HERE / "manifest.json"
    info = json.loads(manifest.read_text())
    for path in (Path(__file__), GEN, HERE / "cases.json", HERE / "protocol.json"):
        assert sha(path) == info["sources_sha256"][path.name]
    assert sha(Path(GP)) == info["gp_binary_sha256"]
    all_cases = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        for case in pool.map(one, cases):
            all_cases.append(case)
            dump(target, {"manifest_sha256": sha(manifest), "cases": all_cases})
            print(case["id"], case["status"], case["proposals_checked"], case["columns_strictly_below_interval"],
                  round(case["elapsed_seconds"], 3), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--freeze", action="store_true")
    group.add_argument("--run", action="store_true")
    group.add_argument("--worker")
    args = parser.parse_args()
    if args.freeze:
        freeze()
    else:
        cases = json.loads((HERE / "cases.json").read_text())
        if args.worker:
            worker(next(c for c in cases if c["id"] == args.worker))
        else:
            run(cases)
