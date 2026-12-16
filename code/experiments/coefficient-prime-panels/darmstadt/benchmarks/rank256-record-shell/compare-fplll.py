"""Compare stock fplll and the two-order exact certificate on identical signed inputs.

Requires the dependencies of verify-two-shells.py, pkg-config, a C++17 compiler,
and fplll (tested with 5.5.0). Each arm runs by itself, starting with two-shells.json.
Run python3 -B compare-fplll.py. The stock reader fixes the last coefficient,
uses sign symmetry, and passes each remaining 255-dimensional search to fplll.
The squared radius includes a small floating-point margin. Exact original HNF
and signed-set checks authenticate the numerical output against the complete
two-shell certificate. Input acquisition and single-use compilation are separate.
"""
import time
import resource

def clock():
    use = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.perf_counter(), time.process_time() + use.ru_utime + use.ru_stime

def elapsed(start):
    wall, cpu = clock()
    return {"wall_s": wall-start[0], "cpu_s": cpu-start[1]}

import_start = clock()
import argparse
import contextlib
import io
import json
import os
from pathlib import Path
import platform
import runpy
import shlex
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
certificate = runpy.run_path(str(HERE/"verify-two-shells.py"))
require = certificate["require"]
digest = certificate["digest"]
import_cost = elapsed(import_start)


def authenticated_input(label):
    raw = (HERE/"two-shells.json").read_bytes()
    require(digest(raw) == certificate["FIXTURE_SHA"], "Changed signed inputs")
    fixture = json.loads(raw)
    modulus, powers = certificate["check_organizer"](fixture)
    case = next(c for c in fixture["cases"] if c["label"] == label)
    return case, modulus, powers


def compile_exe(source, exe, flags):
    subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17", str(source),
                    "-o", str(exe), *flags], check=True)


def guard():
    resource.setrlimit(resource.RLIMIT_CPU, (45, 47))


def measured_stock(exe, label, reduce):
    start = clock()
    case, modulus, powers = authenticated_input(label)
    rows = certificate["rotations"](case["word"])
    require(all(sum(v*a for v,a in zip(w,powers)) % modulus == 0 for w in rows),
            "Rotation outside original ideal")
    # These 256 literal rows are a Z-basis of xR because 1,X,...,X^255 are a Z-basis of R.
    raw = ("["+"".join("["+" ".join(map(str,w))+"]\n" for w in rows)+"]\n").encode()
    formation = elapsed(start)
    lll = None
    if reduce:
        tick = clock()
        raw = subprocess.run(["fplll", "-a", "lll", "-m", "proved"], input=raw, check=True,
                             stdout=subprocess.PIPE, preexec_fn=guard).stdout
        lll = elapsed(tick)
    tick = clock()
    job = subprocess.run([str(exe), str(case["cap"])], input=raw, capture_output=True, preexec_fn=guard)
    if job.returncode:
        raise RuntimeError(f"stock solver exited {job.returncode}: {job.stderr.decode(errors='replace')}")
    solver = elapsed(tick)
    tick = clock()
    lines = job.stdout.splitlines()
    details = json.loads(lines.pop())
    groups = {}
    for line in lines:
        word = tuple(map(int,line.split()))
        require(len(word) == 256 and sum(v*a for v,a in zip(word,powers)) % modulus == 0,
                "Returned vector fails original HNF")
        q = certificate["grade"](word)
        require(0 < q <= case["cap"], "Returned vector exceeds the inclusive cap")
        groups.setdefault(str(q), []).append(word)
    hashes = {}
    for q, group in groups.items():
        require(len(set(group)) == len(group) == 512, "Wrong signed shell count")
        hashes[q] = digest(json.dumps(sorted(group), separators=(",",":")).encode())
    require(hashes == case["signed_hashes"] and len(lines) == details["signed_count"] == 1024,
            "Signed physical outputs differ from exact two-shell certificate")
    return {"arm":"stock-proved-lll" if reduce else "stock", "generator":certificate["grade"](case["word"]),
            "inclusive_cap":case["cap"], "input_basis_sha256":digest(raw), "formation":formation,
            "lll":lll, "solver":solver, "readout_and_hnf":elapsed(tick), "total":elapsed(start),
            "signed_shell_hashes":hashes, **details}


def measured_certificate(exe, label):
    start = clock()
    case, modulus, powers = authenticated_input(label)
    with contextlib.redirect_stdout(io.StringIO()):
        certificate["verify_case"](case, modulus, powers, exe)
    return {"arm":"exact-both-orders", "generator":certificate["grade"](case["word"]),
            "inclusive_cap":case["cap"], "orders_nodes":case["orders"],
            "signed_shell_hashes":case["signed_hashes"], "total":elapsed(start)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="also save the timing and hash receipt")
    args = parser.parse_args()
    runs = []
    with tempfile.TemporaryDirectory() as tmp, certificate["threadpool_limits"](1):
        stock, exact = Path(tmp)/"stock", Path(tmp)/"exact"
        tick = clock()
        version = subprocess.check_output(["pkg-config","--modversion","fplll"],text=True).strip()
        flags = shlex.split(subprocess.check_output(
            ["pkg-config","--cflags","--libs","fplll","gmpxx","mpfr"],text=True))
        compile_exe(HERE/"fplll-split.cpp", stock, flags)
        stock_build = elapsed(tick)
        tick = clock()
        compile_exe(HERE/"two-shells.cpp", exact, [])
        exact_build = elapsed(tick)
        for label in ("new","prior"):
            runs.append(measured_stock(stock, label, False))
            runs.append(measured_stock(stock, label, True))
            runs.append(measured_certificate(exact, label))
    result = {"fplll_version":version, "platform":platform.platform(), "python":platform.python_version(),
              "imports":import_cost, "stock_compilation":stock_build, "exact_compilation":exact_build,
              "cpu_definition":"Driver plus child user and system time. Imports are timed after loading time/resource.",
              "stock_cpu_guard_seconds":45, "runs":runs}
    encoded = json.dumps(result, indent=2)+"\n"
    if args.output:
        args.output.write_text(encoded)
    print(encoded,end="")


if __name__ == "__main__":
    main()
