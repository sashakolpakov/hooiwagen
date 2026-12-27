#!/usr/bin/env python3
"""Remote seed screener: mint (idx,seed) fixtures, FLINT-LLL, emit hits with LLL q < (thresh-5)^2."""
import json, re, subprocess, sys
from pathlib import Path
from flint import fmpz_mat

GEN = "/home/ubuntu/hwx/generate_ideal_compat"
IDX = int(sys.argv[1]); THRESH = int(sys.argv[2]); LO = int(sys.argv[3]); HI = int(sys.argv[4])
OUT = Path(f"/home/ubuntu/hwx/screen_{IDX}_{LO}.jsonl")
cap = (THRESH - 5) ** 2

def lll(idx, seed):
    out = subprocess.run([GEN,"--index",str(idx),"--seed",str(seed)],capture_output=True,text=True,timeout=180)
    if out.returncode != 0: return None, None
    lines = out.stdout.splitlines(); n = int(lines[-2].split()[0])
    rows = [[int(x) for x in re.findall(r"-?\d+", l)] for l in lines[:n]]
    R = fmpz_mat(rows).lll()
    best = None; brow = None
    for r in range(n):
        row = [int(R[r,c]) for c in range(n)]; q = sum(x*x for x in row)
        if best is None or q < best: best = q; brow = row
    return best, brow

with open(OUT, "a") as fh:
    for seed in range(LO, HI):
        q, row = lll(IDX, seed)
        if q is not None and q < cap:
            rec = dict(idx=IDX, seed=seed, lll_q=q, lll_norm=int(q**0.5),
                       vec="[" + " ".join(map(str,row)) + "]")
            fh.write(json.dumps(rec) + "\n"); fh.flush()
            print("CANDIDATE", IDX, seed, rec["lll_norm"], flush=True)
        if seed % 500 == 499:
            print(f"progress idx{IDX} seed{seed+1}", flush=True)
print("SCREEN_DONE", IDX, LO, HI, flush=True)
