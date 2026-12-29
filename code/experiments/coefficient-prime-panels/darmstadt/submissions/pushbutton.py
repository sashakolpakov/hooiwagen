#!/usr/bin/env python3
"""pushbutton.py -- finite-automaton suite encoding every successful submission history.

States: INIT -> FIXTURE -> [SCREEN | MEASURE -> TIGHTEN] -> DESCEND -> HARVEST -> SUBMIT -> REGISTER -> DONE
Strategies (transition tables over the same states):
  lottery:    scan seeds (mint+LLL); sub-beat hit -> HARVEST
  seq-ils:    uncapped tower bench (measure) -> warm tighten -> elitist ILS descent (rank220 recipe)
  seeded-ils: download leader vector -> FLINT-seed frame -> elitist ILS descent at cap leader_q-1
  enum:       exhaustive enum_fast on (seeded) frame at crossing cap
Any DESCEND improvement to q <= cross_q transitions to HARVEST (verify vs fixture, then submit).
State persists in <out>/state.json; rerun with --resume to continue. Without --submit the machine
stops at HARVEST_READY (dry-run safe). With --submit + crossing it curls the server and, on
Congratulations, registers (registry add + record-status) automatically.

Examples:
  # lottery replay of the rank64 win (stops at HARVEST_READY without --submit):
  python3 pushbutton.py --strategy lottery --index 128 --seeds 800930:800940 --leader-norm 1950
  # seq-ils on a fresh lattice (rank220 recipe):
  python3 pushbutton.py --strategy seq-ils --index 253 --seed 0 --leader-norm 17748 --submit
  # seeded descent on a leader lattice (rank180 shape):
  python3 pushbutton.py --strategy seeded-ils --index 362 --seed 0 --leader-norm 3546 \
      --solution-id 401 --submit
"""
import argparse, glob, json, os, re, subprocess, sys, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verification import Basis, parse_vector  # noqa: E402

GEN = HERE / "organizer-generator" / "generate_ideal_compat"
SEED_FINISH = HERE / "seed_finish.py"
ILS_BENCH = HERE / "ils_bench.py"


def log(state, msg):
    print(f"[{state}] {msg}", flush=True)


def mint(idx, seed, workdir):
    fix = workdir / f"idx{idx}_seed{seed}.hnf"
    if not fix.exists():
        out = subprocess.run([str(GEN), "--index", str(idx), "--seed", str(seed)],
                             capture_output=True, text=True, timeout=600)
        if out.returncode != 0:
            raise RuntimeError(f"generator failed: {out.stderr.strip()[:200]}")
        fix.write_text(out.stdout)
    lines = fix.read_text().splitlines()
    n = int(lines[-2].split()[0])
    rows = [[int(x) for x in re.findall(r"-?\d+", l)] for l in lines[:n]]
    return fix, rows, n


def lll_best(rows):
    from flint import fmpz_mat
    R = fmpz_mat(rows).lll()
    red = [[int(R[r, c]) for c in range(len(rows))] for r in range(len(rows))]
    return red, min(sum(x * x for x in r) for r in red)


def verify_vec(basis, v):
    q, _t0 = basis.verify(v)
    return q


def find_best_vector(basis, roots):
    """Scan benchmark output dirs for vector.txt files; return (q, vec) min verified."""
    best = None
    for root in roots:
        for vp in glob.glob(str(root / "**" / "vector.txt"), recursive=True):
            try:
                v = parse_vector(open(vp).read())
                q = verify_vec(basis, v)
            except Exception:
                continue
            if best is None or q < best[0]:
                best = (q, v, vp)
    return best


def best_q_of_result(path):
    try:
        r = json.loads(Path(path).read_text())
    except Exception:
        return None
    qs = []
    srcs = [r] + (list(r.get("halls", {}).values()) if isinstance(r.get("halls"), dict) else [])
    for src in srcs:
        if isinstance(src, dict):
            for k in ("qualifier", "best_native", "best_phase"):
                v = src.get(k)
                if isinstance(v, dict) and v.get("q"):
                    qs.append(int(v["q"]))
    return min(qs) if qs else None


def run_bench(stock, fixture, outdir, support, cap, basis=None, tower=False, seconds=1200, widths="52 64 80"):
    cmd = [sys.executable, "-B", str(Path(stock) / "benchmark.py"), str(fixture), str(outdir),
           "--hall", "both", "--shared-search", "--support", str(support),
           "--gmp-rows", "--wide-search", "--widths", *widths.split(),
           "--tours", "4", "--nodes", "2500000", "--seconds", str(seconds),
           "--progress", "--window-order", "bitrev", "--delta-ramp", "990,995,999"]
    if tower:
        cmd.append("--tower-order")
    if cap:
        cmd += ["--svp-q-max", str(cap), "--approx-q-max", str(cap)]
    if basis:
        cmd += ["--basis", str(basis)]
    pp = [str(HERE), str(stock)]
    for cand in (Path(stock).resolve().parent / "stockfree",
                 HERE / "benchmark-runs" / "2026-12-17" / "stockfree",
                 Path("/home/ubuntu/hwx/stockfree")):
        if cand.is_dir() and str(cand) not in pp:
            pp.append(str(cand))
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONPATH=":".join(pp),
               BENCH_PREP_STEP=os.environ.get("BENCH_PREP_STEP", "200" if support >= 440 else "25"),
               BENCH_PREP_STEP_MAX=os.environ.get("BENCH_PREP_STEP_MAX", "500" if support >= 440 else "25"))
    r = subprocess.run(cmd, cwd=str(stock), env=env, capture_output=True, text=True, timeout=seconds + 1800)
    bq = best_q_of_result(Path(outdir) / "result.json")
    if bq is None:
        print(f"[BENCH] rc={r.returncode} no-result stderr_tail={r.stderr.strip()[-400:]!r}", flush=True)
    return bq


def widest_frame(outdir):
    cands = []
    for p in glob.glob(str(Path(outdir) / "**" / "width-*" / "*.basis"), recursive=True):
        m = re.search(r"width-(\d+)", p)
        if m and ("terminal" in p or "best-phase" in p or "best-approx" in p):
            cands.append((int(m.group(1)), p))
    return sorted(cands)[-1][1] if cands else None


def download_leader(sol_id, dest):
    url = f"https://www.latticechallenge.org/ideallattice-challenge/solution.php?id={sol_id}&filename=alphasvphalloffame.txt"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0",
        "Referer": "https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php"})
    data = urllib.request.urlopen(req, timeout=60).read().decode()
    if not data.startswith("["):
        raise RuntimeError(f"leader download failed: {data[:80]!r}")
    Path(dest).write_text(data)
    return dest


def submit_server(hall_dim_idx, seed, vec, q, rank, notes_extra=""):
    vec_text = "[" + " ".join(str(x) for x in vec) + "]"
    r = subprocess.run(["curl", "-s", "--max-time", "55",
        "-F", f"vector={vec_text}", "-F", f"dimension={hall_dim_idx}", "-F", f"seed={seed}",
        "-F", "name=Hooiwagen", "-F", "email=kolpakov.alexander@gmail.com", "-F", "algorithm1=on",
        "-F", f"notes=Built upon Hooiwagen (https://github.com/sashakolpakov/hooiwagen). {notes_extra} verified q={q}.",
        "-F", "sent=true", "https://www.latticechallenge.org/ideallattice-challenge/submission.php"],
        capture_output=True, text=True, timeout=70)
    t = re.sub(r"<[^>]+>", " ", r.stdout); t = re.sub(r"\s+", " ", t)
    m = re.search(r"Norm to beat in dimension \d+ is (\d+)", t)
    mm = re.search(r"Euclidean norm of submitted vector is (\d+)", t)
    cong = "Congratulations" in t
    return cong, (mm.group(1) if mm else None), (m.group(1) if m else None), r.stdout, vec_text


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--strategy", choices=["lottery", "seq-ils", "seeded-ils", "enum"], required=True)
    ap.add_argument("--index", type=int, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--seeds", help="lottery scan range LO:HI")
    ap.add_argument("--leader-norm", type=int, required=True, help="rank leader norm (beat)")
    ap.add_argument("--cross-q", type=int, help="explicit crossing cap (default (leader-1)^2)")
    ap.add_argument("--solution-id", type=int, help="seeded-ils: hall solution id of leader vector")
    ap.add_argument("--stock", default=str(HERE / "benchmark-runs" / "2026-12-17" / "stock-free-hall"))
    ap.add_argument("--enum-bin", default=os.environ.get("ENUM_FAST5", "enum_fast5"))
    ap.add_argument("--nodes", type=int, default=60_000_000_000)
    ap.add_argument("--seconds", type=int, default=1200, help="bench stage budget")
    ap.add_argument("--ils-rounds", type=int, default=12)
    ap.add_argument("--hall", choices=["Approx-SVP", "SVP"], default="Approx-SVP")
    ap.add_argument("--submit", action="store_true", help="actually submit on crossing (default: stop at HARVEST_READY)")
    ap.add_argument("--register", action="store_true", help="with --submit: registry add + record-status on Congratulations")
    ap.add_argument("--dry-run", action="store_true", help="plan only: run FIXTURE (+SCREEN for lottery), print bench commands")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    cross_q = args.cross_q or (args.leader_norm - 1) ** 2
    workdir = args.out or Path(f"/tmp/pushbutton/{args.strategy}_{args.index}_{args.seed}")
    workdir.mkdir(parents=True, exist_ok=True)
    state_path = workdir / "state.json"
    state = {"strategy": args.strategy, "index": args.index, "seed": args.seed,
             "leader_norm": args.leader_norm, "cross_q": cross_q, "history": []}
    if args.resume and state_path.exists():
        state = json.loads(state_path.read_text())

    def save(st):
        state["state"] = st
        state["history"].append(st)
        state_path.write_text(json.dumps(state, indent=1))

    # FIXTURE
    save("FIXTURE")
    fix, rows, n = mint(args.index, args.seed, workdir)
    basis = Basis.read(fix.read_bytes())
    assert basis.rank == n
    log("FIXTURE", f"rank={n} idx={args.index} seed={args.seed} cross_q<={cross_q}")
    found = None  # (q, vec, source)

    if args.strategy == "lottery":
        save("SCREEN")
        lo, hi = (map(int, args.seeds.split(":")) if args.seeds else (args.seed, args.seed + 1))
        for seed in range(lo, hi):
            sfix, srows, _ = mint(args.index, seed, workdir)
            red, bq = lll_best(srows)
            log("SCREEN", f"seed={seed} lll_q={bq} norm~{int(bq**0.5)} beat={args.leader_norm}")
            if bq <= cross_q:
                sb = Basis.read(sfix.read_bytes())
                v = min(red, key=lambda r: sum(x * x for x in r))
                q = verify_vec(sb, v)
                found = (q, v, f"lottery seed={seed}")
                fix = sfix
                break
    elif args.strategy == "seq-ils":
        save("MEASURE")
        if args.dry_run:
            log("MEASURE", f"[dry-run] tower uncapped bench on {fix} -> would measure best, then TIGHTEN+ILS descend to <={cross_q}")
        else:
            best = run_bench(args.stock, fix, workdir / "measure", n, cap=None, tower=True, seconds=args.seconds)
            log("MEASURE", f"stage1_best={best}")
            if best and best > cross_q:
                save("TIGHTEN")
                frame = widest_frame(workdir / "measure")
                best2 = run_bench(args.stock, fix, workdir / "tighten", n, cap=best - 1, basis=frame,
                                  seconds=args.seconds, widths="64 80 92")
                log("TIGHTEN", f"tighten_best={best2}")
                best = min(x for x in (best, best2) if x) if best2 else best
            if best and best <= cross_q:
                fb = find_best_vector(basis, [workdir / "measure", workdir / "tighten"])
                if fb: found = (fb[0], fb[1], fb[2])
            else:
                save("DESCEND")
                frame = widest_frame(workdir / "tighten") or widest_frame(workdir / "measure")
                env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                           ILS_INIT_BEST=str(best) if best else "", STOCK_DIR=args.stock,
                           PYTHONPATH=f"{HERE}:{args.stock}")
                subprocess.run([sys.executable, str(ILS_BENCH), str(fix), str(frame), str(args.seconds),
                                str(args.ils_rounds), str(workdir / "ils")],
                               env=env, capture_output=True, text=True, timeout=args.ils_rounds * (args.seconds + 1800))
                fb = find_best_vector(basis, [workdir / "ils"])
                if fb and fb[0] <= cross_q:
                    found = (fb[0], fb[1], fb[2])
                elif fb:
                    log("DESCEND", f"ILS best {fb[0]} still above cross {cross_q} (no submit)")
    elif args.strategy == "seeded-ils":
        save("SEED")
        vec_path = workdir / "leader.vec"
        download_leader(args.solution_id, vec_path)
        lv = parse_vector(vec_path.read_text())
        lq = verify_vec(basis, lv)
        log("SEED", f"leader verified q={lq}")
        synth = workdir / "seedframe" / "width-80"
        synth.mkdir(parents=True, exist_ok=True)
        red, _ = lll_best(rows)
        (synth / "terminal.basis").write_text("".join(" ".join(map(str, r)) + "\n" for r in red))
        if args.dry_run:
            log("SEED", "[dry-run] would FLINT-seed frame then ILS descend")
        else:
            out = subprocess.run([sys.executable, str(SEED_FINISH), str(n), str(workdir / "seedframe"), str(vec_path)],
                                 capture_output=True, text=True, timeout=1800)
            seeded = Path(f"/tmp/seed{n}u.basis")
            log("SEED", out.stdout.strip().splitlines()[-1] if out.stdout.strip() else out.stderr[:200])
            save("DESCEND")
            env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                       ILS_INIT_BEST=str(lq), STOCK_DIR=args.stock, PYTHONPATH=f"{HERE}:{args.stock}")
            subprocess.run([sys.executable, str(ILS_BENCH), str(fix), str(seeded), str(args.seconds),
                            str(args.ils_rounds), str(workdir / "ils")],
                           env=env, capture_output=True, text=True, timeout=args.ils_rounds * (args.seconds + 1800))
            fb = find_best_vector(basis, [workdir / "ils"])
            if fb and fb[0] <= cross_q:
                found = (fb[0], fb[1], fb[2])
            elif fb:
                log("DESCEND", f"best {fb[0]} above cross {cross_q} (no submit)")
    elif args.strategy == "enum":
        save("DESCEND")
        red, bq = lll_best(rows)
        bpath = workdir / "lll.basis"
        bpath.write_text("".join(" ".join(map(str, r)) + "\n" for r in red))
        outp = workdir / "enum_found.txt"
        log("DESCEND", f"enum_fast cap={cross_q} nodes={args.nodes} on LLL frame (min_row_q={bq})")
        if not args.dry_run:
            subprocess.run([str(args.enum_bin), str(bpath), str(cross_q), str(args.nodes), str(outp)],
                           capture_output=True, text=True, timeout=None)
            if outp.exists() and outp.read_text().strip():
                v = parse_vector(outp.read_text())
                q = verify_vec(basis, v)
                found = (q, v, "enum")

    if not found:
        save("FAILED_ESCALATE")
        log("FAILED_ESCALATE", "no sub-threshold combo found this pass; rerun with --resume / wider budgets")
        return 1

    q, vec, src = found
    save("HARVEST")
    log("HARVEST", f"verified crossing q={q} from {src}")
    (workdir / "candidate_vec.txt").write_text("[" + " ".join(str(x) for x in vec) + "]\n")
    if not args.submit:
        save("HARVEST_READY")
        log("HARVEST_READY", "rerun with --submit to submit + (optionally --register)")
        return 0

    save("SUBMIT")
    cong, snorm, beat, html, vec_text = submit_server(
        args.index, args.seed, vec, q, basis.rank,
        f"Rank{basis.rank} idx{args.index} seed{args.seed} pushbutton {args.strategy}")
    (workdir / "submit.html").write_text(html)
    log("SUBMIT", f"server_norm={snorm} beat={beat} congrats={cong}")
    if not cong:
        save("FAILED_ESCALATE")
        return 2
    if args.register:
        save("REGISTER")
        evdir = HERE / "evidence" / "2026-12-29-pushbutton"
        evdir.mkdir(parents=True, exist_ok=True)
        (evdir / f"idx{args.index}_seed{args.seed}.html").write_text(html)
        add = subprocess.run([sys.executable, str(HERE / "registry.py"), "add", str(workdir / "candidate_vec.txt"),
                              "--index", str(args.index), "--seed", str(args.seed), "--hnf", str(fix),
                              "--method", f"pushbutton {args.strategy} descent (verified q={q})",
                              "--attribution", "Built upon Hooiwagen https://github.com/sashakolpakov/hooiwagen",
                              "--disposition", "research", "--ideal-use", "yes",
                              "--note", f"{args.hall} rank{basis.rank} pushbutton win norm {snorm}"],
                             capture_output=True, text=True, cwd=str(HERE), timeout=1800)
        log("REGISTER", (add.stdout + add.stderr).strip().splitlines()[-1] if (add.stdout + add.stderr).strip() else "add done")
        # entry id lookup + record-status
        lst = subprocess.run([sys.executable, str(HERE / "registry.py"), "list", "--index", str(args.index),
                              "--seed", str(args.seed)], capture_output=True, text=True, cwd=str(HERE), timeout=300)
        eid = None
        for line in lst.stdout.splitlines():
            if str(q) in line:
                eid = line.split()[-1]
        if eid:
            subprocess.run([sys.executable, str(HERE / "registry.py"), "record-status", eid, args.hall, "accepted",
                            "--date", "2026-12-29",
                            "--receipt", f"server Congratulations norm {snorm} (evidence/2026-12-29-pushbutton/)"],
                           capture_output=True, text=True, cwd=str(HERE), timeout=600)
            log("REGISTER", f"recorded {eid}")
    save("DONE")
    log("DONE", f"submitted q={q} server_norm={snorm}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
