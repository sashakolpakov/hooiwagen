#!/usr/bin/env python3
"""ILS de-plateau driver: perturb warm frame with unimodular kicks, short bench rounds, elitist keep-best."""
import json, random, subprocess, sys
from pathlib import Path

import os
STOCK = os.environ.get("STOCK_DIR", "/Users/sasha/morerumor/hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-17/stock-free-hall")
FIX = sys.argv[1]; FRAME = Path(sys.argv[2]); SECONDS = int(sys.argv[3]); ROUNDS = int(sys.argv[4])
OUT = Path(sys.argv[5]); OUT.mkdir(parents=True, exist_ok=True)
LOG = OUT / "ils.log"

def read_rows(p): return [[int(x) for x in l.split()] for l in open(p) if l.split()]
def write_rows(p, rows): Path(p).write_text("\n".join(" ".join(map(str,r)) for r in rows)+"\n")
def best_q_of(result):
    h = result.get("halls", {}).get("approx", {})
    for k in ("qualifier", "best_native", "best_phase"):
        v = (h.get(k) or {}).get("q")
        if v: return int(v)
    return None

best_rows = read_rows(FRAME)
best_q = min(sum(x*x for x in r) for r in best_rows)  # elitist floor: never lose the starting frame's best row
_env_best = os.environ.get("ILS_INIT_BEST")
if _env_best and int(_env_best) < best_q:
    best_q = int(_env_best)  # carry known-best combo q from prior campaigns (not a frame row)
rng = random.Random(20261227)
for rnd in range(ROUNDS):
    cur = [r[:] for r in best_rows]
    n = len(cur)
    argmin = min(range(n), key=lambda i: sum(x*x for x in cur[i]))
    kicks = 4 + 4 * rnd  # escalate perturbation on stagnation rounds (elitist resets each round)
    for _ in range(kicks):
        i = rng.randrange(n); j = rng.randrange(n)
        if i == j or i == argmin: continue  # protect the incumbent best row from kicks
        c = rng.choice([-2,-1,1,2])
        cur[i] = [a + c*b for a, b in zip(cur[i], cur[j])]
    pert = OUT / f"perturbed_r{rnd}.basis"; write_rows(pert, cur)
    outdir = OUT / f"round{rnd}"
    cmd = [sys.executable,"-B",f"{STOCK}/benchmark.py",FIX,str(outdir),
           "--hall","both","--shared-search","--support",str(n),
           "--gmp-rows","--wide-search","--widths","64","80","--tours","4",
           "--nodes","2500000","--seconds",str(SECONDS),
           "--window-order", rng.choice(["bitrev","spread"]),
           "--basis",str(pert),"--delta-ramp","999,999","--progress"]
    if best_q: cmd += ["--svp-q-max",str(best_q-1),"--approx-q-max",str(best_q-1)]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=STOCK)
    res = json.loads((outdir/"result.json").read_text()) if (outdir/"result.json").exists() else {}
    q = best_q_of(res) or best_q_of({"halls":{"approx":res.get("shared_search",{})}}) if False else None
    # shared-search bests live under halls after finish(); fall back to trace scan
    h = res.get("halls", {}).get("approx", {})
    q = None
    for k in ("qualifier","best_native","best_phase"):
        v = (h.get(k) or {}).get("q")
        if v: q = int(v); break
    improved = q is not None and (best_q is None or q < best_q)
    with open(LOG, "a") as f:
        f.write(f"round {rnd}: kicks={kicks} best_q={q} improved={improved} (prev best={best_q})\n")
    print(f"round {rnd}: kicks={kicks} best_q={q} improved={improved}", flush=True)
    if improved:
        best_q = q
        # elitist frame: latest terminal/best frame of this round
        import glob
        cands = sorted(glob.glob(str(outdir/"shared"/"width-80"/"*.basis")) + glob.glob(str(outdir/"shared"/"width-64"/"*.basis")))
        term = [c for c in cands if "terminal" in c or "best-phase" in c or "best-approx" in c]
        if term:
            best_rows = read_rows(term[-1])
            write_rows(OUT/"best_frame.basis", best_rows)
print("ILS_DONE best_q=", best_q, flush=True)
with open(LOG, "a") as f: f.write(f"ILS_DONE best_q={best_q}\n")
