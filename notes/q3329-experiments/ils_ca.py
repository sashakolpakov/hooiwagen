#!/usr/bin/env python3
"""ILS for q=3329 Construction-A: unimodular kicks + pruned-enum rounds (ca_enum_custom)."""
import random, subprocess, sys
from pathlib import Path

BASIS = Path(sys.argv[1]); RADIUS = sys.argv[2]; F = sys.argv[3]
ENUM = sys.argv[4] if len(sys.argv) > 4 else "/tmp/salvage/ca_enum_custom4"
ROUNDS = int(sys.argv[5]) if len(sys.argv) > 5 else 4
ROUND_TIMEOUT = int(sys.argv[6]) if len(sys.argv) > 6 else 240
OUT = Path(sys.argv[7] if len(sys.argv) > 7 else "/tmp/ils_ca_out"); OUT.mkdir(parents=True, exist_ok=True)
LOG = OUT / "ils_ca.log"

def read_rows(p): return [[int(x) for x in l.split()] for l in open(p) if l.split()]
def write_rows(p, rows): Path(p).write_text("\n".join(" ".join(map(str, r)) for r in rows) + "\n")

def min_row_q(rows): return min(sum(x*x for x in r) for r in rows)

best_rows = read_rows(BASIS)
best_metric = min_row_q(best_rows)
best_found_q = None
rng = random.Random(3329)
for rnd in range(ROUNDS):
    cur = [r[:] for r in best_rows]
    n = len(cur)
    argmin = min(range(n), key=lambda i: sum(x*x for x in cur[i]))
    kicks = 4 + 4 * rnd
    for _ in range(kicks):
        i = rng.randrange(n); j = rng.randrange(n)
        if i == j or i == argmin: continue
        c = rng.choice([-2,-1,1,2])
        cur[i] = [a + c*b for a, b in zip(cur[i], cur[j])]
    pert = OUT / f"perturbed_r{rnd}.basis"; write_rows(pert, cur)
    found_path = OUT / f"found_r{rnd}.txt"
    if found_path.exists(): found_path.unlink()
    timed_out = False
    try:
        subprocess.run([ENUM, str(pert), RADIUS, "40000000000", str(found_path), F],
                       capture_output=True, text=True, timeout=ROUND_TIMEOUT)
    except subprocess.TimeoutExpired:
        timed_out = True
    found_q = None
    if found_path.exists() and found_path.read_text().strip():
        vec = [int(x) for x in found_path.read_text().split()]
        if len(vec) == n and any(vec):
            found_q = sum(x*x for x in vec)
    metric = found_q if found_q is not None else min_row_q(cur)
    improved = (found_q is not None and (best_found_q is None or found_q < best_found_q)) or \
               (found_q is None and best_found_q is None and metric < best_metric)
    line = f"round {rnd}: kicks={kicks} found_q={found_q} timeout={timed_out} metric={metric} improved={improved}"
    print(line, flush=True)
    with open(LOG, "a") as f: f.write(line + "\n")
    if found_q is not None and (best_found_q is None or found_q < best_found_q):
        best_found_q = found_q
        (OUT / "best_found.txt").write_text(found_path.read_text())
    if improved:
        best_rows = cur; best_metric = metric
        write_rows(OUT / "best_basis.basis", best_rows)
print("ILS_CA_DONE best_found_q=", best_found_q, flush=True)
with open(LOG, "a") as f: f.write(f"ILS_CA_DONE best_found_q={best_found_q}\n")
