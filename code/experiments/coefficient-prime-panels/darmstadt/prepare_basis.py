"""Prepare and verify a basis for the public rank-64 complete-shell comparison."""
from pathlib import Path
from hashlib import sha256
from math import exp, lgamma, log, pi
import json
import os
import re
import shutil
import subprocess
import time
import argparse
import sys

# Start charging before importing numerical packages.
START = time.perf_counter()
for variable in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"
from flint import fmpz_mat
import numpy as np

HERE = Path(__file__).resolve().parent
OFFICIAL_HASH = "d21f6ff96cfcc14326d50c2d468d2998f74b81620ed4b181b80a261c2ed33826"
BUDGET = 120
STAGES = [(32, 4, 10), (40, 4, 25), (45, 2, 30), (50, 1, 45)]


def encode(rows):
    return ("[" + "\n".join("[" + " ".join(map(str, r)) + "]" for r in rows) + "]\n").encode()


def numbers(line):
    return list(map(int, re.findall(rb"-?\d+", line)))


def orbit_prefix(basis, word, maximum):
    """Insert rotations only via unit-coordinate replacements and row swaps."""
    rotations = [word]
    for i in range(1, len(word)):
        prev = rotations[-1]
        rotations.append([-prev[-1], *prev[:-1]])
    rational = fmpz_mat(rotations) * fmpz_mat(basis).inv()
    if any(q.denominator != 1 for q in rational.entries()):
        raise ValueError("Public orbit is outside basis lattice")
    coords = [[int(v) for v in row] for row in rational.tolist()]
    output = [r.copy() for r in basis]
    used = []
    for i, vector in enumerate(rotations):
        pos = len(used)
        if pos == maximum:
            break
        old = coords[i].copy()
        pivots = [j for j in range(pos, len(word)) if abs(old[j]) == 1]
        if not pivots:
            continue
        pivot = pivots[-1]
        for row in coords:
            multiple = row[pivot] * old[pivot]
            for j, c in enumerate(old):
                row[j] -= multiple*c
            row[pivot] = multiple
            row[pivot], row[pos] = row[pos], row[pivot]
        output[pivot] = vector
        output[pos], output[pivot] = output[pivot], output[pos]
        used.append(i)
    assert output[:len(used)] == [rotations[i] for i in used]
    return output, used


def volume_score(rows, cap):
    # The relative ordering alone uses floating point. For suffix dimension k
    # the ball volume is divided by the product of the last k GS lengths.
    _, triangular = np.linalg.qr(np.array(rows, dtype=float).T)
    log_lengths = np.log(np.abs(triangular.diagonal()))[::-1].cumsum()
    terms = [k/2*log(pi*cap) - lgamma(k/2+1) - log_lengths[k-1]
             for k in range(1, len(rows)+1)]
    largest = max(terms)
    return float(largest + log(sum(exp(t-largest) for t in terms)))


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path, help="Extracted official rank-64 seed-zero HNF")
    parser.add_argument("out_dir", type=Path, help="Directory for all generated bases and preparation.json")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if any(args.out_dir.iterdir()):
        parser.error("Use an empty destination directory")
    original = args.instance.read_bytes()
    assert sha256(original).hexdigest() == OFFICIAL_HASH
    n = 64
    hnf = [numbers(line) for line in original.splitlines()[:n]]
    index = hnf[0][0]
    cert = json.loads((HERE / "rank64.json").read_text())
    normal, word = cert["basis"], cert["public_word"]
    cap = sum(v*v for v in word)
    assert cap == 4906283
    powers = [pow(-hnf[1][0],j,index) for j in range(n)]
    def contains(row):
        if len(row) != n:
            return False
        hnf_residue = row[0] - sum(hnf[i][0] * row[i] for i in range(1, n))
        evaluation = sum(a*b for a, b in zip(row, powers))
        return hnf_residue % index == 0 and evaluation % index == 0
    def verify(rows):
        assert len(rows)==n and all(contains(r) for r in rows) and abs(fmpz_mat(rows).det())==index
    assert contains(word)
    verify(normal)
    executable = shutil.which("fplll")
    if executable is None:
        raise RuntimeError("The fplll executable must be on PATH")
    exe = Path(executable).resolve()
    strategy = os.environ.get("FPLLL_STRATEGY")
    if strategy is None:
        candidates = [exe.parents[1] / "share/fplll/strategies/default.json",
                      Path(sys.prefix) / "share/fplll/strategies/default.json",
                      Path("/usr/share/fplll/strategies/default.json")]
        strategy = next((path for path in candidates if path.is_file()), None)
    if strategy is None or not Path(strategy).is_file():
        raise ValueError("Set FPLLL_STRATEGY to fplll's installed default.json")
    strategy = Path(strategy)
    report = dict(input_sha256=OFFICIAL_HASH, cap=cap, seed_sha256=sha256(encode(normal)).hexdigest(),
                  script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  fplll=subprocess.check_output([str(exe),"--version"],text=True).splitlines()[0],
                  strategy_sha256=sha256(strategy.read_bytes()).hexdigest(), budget_seconds=BUDGET,
                  stages=STAGES, reductions=[], candidates=[])
    candidates = {}
    def admit(name, rows):
        verify(rows)
        score=volume_score(rows,cap)
        assert np.isfinite(score)
        raw=encode(rows)
        (args.out_dir/f"{name}.basis").write_bytes(raw)
        candidates[name]=(score,rows)
        report["candidates"].append(dict(name=name,score=score,sha256=sha256(raw).hexdigest(),
                                         shortest_row_squared=min(sum(v*v for v in row) for row in rows)))
    def reduce(name, parent, rows, options, limit):
        remaining=min(limit,BUDGET-(time.perf_counter()-START))
        if remaining<=0:
            report["reductions"].append(dict(name=name,parent=parent,status="budget exhausted"))
            return
        cmd=[str(exe),*options,"-of","b"]
        t=time.perf_counter()
        try:
            out=subprocess.run(cmd,input=encode(rows),capture_output=True,timeout=remaining)
        except subprocess.TimeoutExpired:
            report["reductions"].append(dict(name=name, parent=parent, command=cmd, status="timeout",
                                             seconds=time.perf_counter()-t))
            return
        assert out.returncode in (0,8), out.stderr.decode()
        got=[numbers(s) for s in out.stdout.splitlines() if numbers(s)]
        admit(name,got)
        report["reductions"].append(dict(name=name, parent=parent, command=cmd, status="verified",
                                         returncode=out.returncode, seconds=time.perf_counter()-t))
    def winner():
        return min(candidates,key=lambda k:(candidates[k][0],k))
    admit("original",normal)
    report["seed_rotations"]={}
    for limit,seed in [(1,"one"),(64,"orbit")]:
        raised,used=orbit_prefix(normal,word,limit)
        verify(raised)
        report["seed_rotations"][seed]=used
        reduce(seed+"-lll",seed,raised,["-a","lll"],5)
    for block,loops,limit in STAGES:
        parent=winner()
        reduce(f"bkz{block}",parent,candidates[parent][1],
               ["-a","bkz","-b",str(block),"-bkzmaxloops",str(loops),"-s",str(strategy)],limit)
    chosen=winner()
    winner_file=args.out_dir/"selected.basis"
    winner_file.write_bytes(encode(candidates[chosen][1]))
    report.update(selected=chosen, selected_sha256=sha256(winner_file.read_bytes()).hexdigest(),
                  total_seconds=time.perf_counter()-START)
    (args.out_dir/"preparation.json").write_text(json.dumps(report,indent=2)+"\n")
    print(chosen,report["total_seconds"],report["selected_sha256"])

if __name__ == "__main__":
    main()
