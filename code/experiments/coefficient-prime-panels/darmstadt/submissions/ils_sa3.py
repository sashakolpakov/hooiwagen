#!/usr/bin/env python3
"""SA on frame potential E = sum log||row_i||^2 (moves with every kick). Metropolis on E,
geometric cooling T0->Tend. Full bench rounds harvest combos only when E improves (or every N steps)."""
import glob, json, math, os, random, re, subprocess, sys
from pathlib import Path

STOCK = os.environ.get("STOCK_DIR", "/Users/sasha/morerumor/hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-17/stock-free-hall")
FIX = sys.argv[1]; FRAME = Path(sys.argv[2]); BENCH_SECONDS = int(sys.argv[3]); STEPS = int(sys.argv[4])
OUT = Path(sys.argv[5]); OUT.mkdir(parents=True, exist_ok=True)
LOG = OUT / "ils.log"
BENCH_EVERY = int(os.environ.get("SA_BENCH_EVERY", "200"))
T0_FRAC = float(os.environ.get("SA_T0_FRAC", "0.02"))
TEND_FRAC = float(os.environ.get("SA_TEND_FRAC", "0.0002"))
WIDTHS = os.environ.get("ILS_WIDTHS", "64 80").split()

def read_rows(p): return [[int(x) for x in l.split()] for l in open(p) if l.split()]
def write_rows(p, rows): Path(p).write_text("\n".join(" ".join(map(str, r)) for r in rows) + "\n")
def energy(rows): return sum(math.log(max(sum(x * x for x in r), 1)) for r in rows)
GRAM = os.environ.get("GRAM_BIN", "/tmp/gram_gmp_rows")
POLISH_BUDGET = os.environ.get("SA_POLISH_BUDGET", "20000")
def polish(rows):
    n = len(rows)
    header = f"{n} 3 4 0 0 {POLISH_BUDGET}\n".encode()
    payload = "".join(" ".join(map(str, r)) + "\n" for r in rows).encode()
    try:
        r = subprocess.run([GRAM], input=header + payload, capture_output=True, timeout=60)
    except Exception:
        return None
    if r.returncode != 0: return None
    try:
        out = [[int(x) for x in l.split()] for l in r.stdout.decode().splitlines() if l.split()]
    except Exception:
        return None
    return out if len(out) == n and all(len(r_) == n for r_ in out) else None
def min_row_q(rows): return min(sum(x * x for x in r) for r in rows)
def best_q_of(result):
    qs = []
    srcs = [result] + (list(result.get("halls", {}).values()) if isinstance(result.get("halls"), dict) else [])
    for src in srcs:
        if isinstance(src, dict):
            for k in ("qualifier", "best_native", "best_phase"):
                v = src.get(k)
                if isinstance(v, dict) and v.get("q"): qs.append(int(v["q"]))
    return min(qs) if qs else None
def widest_frame(outdir):
    cands = []
    for p in glob.glob(str(outdir / "**" / "width-*" / "*.basis"), recursive=True):
        m = re.search(r"width-(\d+)", p)
        if m and ("terminal" in p or "best-phase" in p or "best-approx" in p):
            cands.append((int(m.group(1)), p))
    return sorted(cands)[-1][1] if cands else None

cur_rows = read_rows(FRAME)
curE = energy(cur_rows)
bestE = curE
best_q = min_row_q(cur_rows)
_env_best = os.environ.get("ILS_INIT_BEST")
if _env_best and int(_env_best) < best_q: best_q = int(_env_best)
rng = random.Random(int(os.environ.get("ILS_SEED", "20261227")))
T0 = T0_FRAC * curE; Tend = TEND_FRAC * curE
print(f"SA3 start E0={curE:.1f} best_q={best_q} T0={T0:.2f} Tend={Tend:.3f} steps={STEPS}", flush=True)

def bench_harvest(step, rows):
    global best_q
    pert = OUT / f"harvest_s{step}.basis"; write_rows(pert, rows)
    outdir = OUT / f"harvest{step}"
    cmd = [sys.executable, "-B", f"{STOCK}/benchmark.py", FIX, str(outdir),
           "--hall", "both", "--shared-search", "--support", str(len(rows)),
           "--gmp-rows", "--wide-search", "--widths", *WIDTHS, "--tours", "4",
           "--nodes", "2500000", "--seconds", str(BENCH_SECONDS),
           "--window-order", rng.choice(["bitrev", "spread"]),
           "--basis", str(pert), "--delta-ramp", "999,999", "--progress",
           "--svp-q-max", str(best_q - 1), "--approx-q-max", str(best_q - 1)]
    subprocess.run(cmd, capture_output=True, text=True, cwd=STOCK)
    res = json.loads((outdir / "result.json").read_text()) if (outdir / "result.json").exists() else {}
    q = best_q_of(res)
    improved = q is not None and q < best_q
    line = f"  harvest@{step}: q={q} improved={improved} (best_q={best_q})"
    with open(LOG, "a") as f: f.write(line + "\n")
    print(line, flush=True)
    if improved:
        best_q = q
        term = widest_frame(outdir)
        if term: write_rows(OUT / "best_frame.basis", read_rows(term))
    return improved

for step in range(STEPS):
    frac = step / max(1, STEPS - 1)
    T = T0 * ((Tend / T0) ** frac) if T0 > 0 else 0.0
    n = len(cur_rows)
    kicked = [r[:] for r in cur_rows]
    for _ in range(rng.choice([1, 2, 2, 3])):
        i = rng.randrange(n); j = rng.randrange(n)
        if i == j: continue
        c = rng.choice([-2, -1, 1, 2])
        kicked[i] = [a + c * b for a, b in zip(kicked[i], kicked[j])]
    pol = polish(kicked)
    if pol is None: continue
    kicked = pol
    E = energy(kicked)
    dE = E - curE
    accept = dE <= 0 or (T > 0 and rng.random() < math.exp(-dE / T))
    if accept:
        cur_rows = kicked; curE = E
    if step % 20 == 0 or accept and dE < 0:
        line = f"step {step}: E={E:.2f}-curE={curE:.2f} dE={dE:.2f} accept={accept} bestE={bestE:.2f} best_q={best_q} T={T:.2f}"
        with open(LOG, "a") as f: f.write(line + "\n")
        print(line, flush=True)
    if E < bestE:
        thresh = bestE * (1 - float(os.environ.get("SA_HARVEST_FRAC", "0.002")))
        bestE = E
        if E < thresh:
            bench_harvest(step, kicked)
    elif BENCH_EVERY and (step + 1) % BENCH_EVERY == 0:
        bench_harvest(step, cur_rows)
    if step % 50 == 0:
        write_rows(OUT / "cur_frame.basis", cur_rows)
write_rows(OUT / "cur_frame.basis", cur_rows)
print("ILS_SA3_DONE best_q=", best_q, flush=True)
with open(LOG, "a") as f: f.write(f"ILS_SA3_DONE best_q={best_q}\n")
