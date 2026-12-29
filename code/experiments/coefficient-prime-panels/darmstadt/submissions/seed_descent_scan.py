#!/usr/bin/env python3
"""seed_descent_scan.py -- multi-seed SVP harvest: LLL-rank seeds, bench-descend top-K.

SVP beat is rank-wide (any seed/lattice wins). A lattice whose raw LLL row is weak
can still descend below the leader (Smith's rank64 seed23559: LLL norm 3092 -> 1848),
so LLL-only screening misses winners. Phase 1 ranks every seed in [LO,HI) by LLL
min-row q; phase 2 bench-descends the top-K (uncapped pushbutton MEASURE) and
records any combo q <= CROSS_Q. Never submits; writes CROSSING.json on a hit.

Examples:
  python3 seed_descent_scan.py --index 128 --lo 20000 --hi 30000 --topk 12 \
      --cross-q 3411409 --stock /path/to/stock-free-hall --work /tmp/dscan128a
"""
import argparse, json, os, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pushbutton as pb  # noqa: E402
from verification import Basis  # noqa: E402


def deepen_and_record(args, seed, fix, n, outdir, best):
    """Crossing found: record it immediately (submit promptly in the loop), then
    deepen on the same seed (warm tighten + ILS) so the posted record is not
    left shallow for a rival's same-lattice descent. Updates CROSSING.json."""
    basis = Basis.read(fix.read_bytes())
    fb = pb.find_best_vector(basis, [outdir])
    if not fb:
        return
    q, vec, src = fb
    (args.work / "CROSSING.json").write_text(json.dumps(
        {"idx": args.index, "seed": seed, "q": q, "vec": vec, "source": src}))
    print(f"[HARVEST] idx{args.index} seed{seed} q={q} -> CROSSING.json (submit promptly, then deepen)", flush=True)
    cur = q
    dirs = [outdir]
    frame = pb.widest_frame(outdir)
    if frame:
        tout = args.work / f"deepen{seed}_tighten"
        tb = pb.run_bench(args.stock, fix, tout, n, cap=cur - 1, basis=frame,
                          seconds=args.seconds, widths="64 80 92")
        dirs.append(tout)
        if tb and tb < cur:
            cur = tb
    frame2 = pb.widest_frame(dirs[-1]) or pb.widest_frame(outdir)
    if frame2:
        pp = [str(HERE), str(args.stock)]
        for cand in (Path(args.stock).resolve().parent / "stockfree",
                     HERE / "benchmark-runs" / "2026-12-17" / "stockfree",
                     Path("/home/ubuntu/hwx/stockfree")):
            if cand.is_dir() and str(cand) not in pp:
                pp.append(str(cand))
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   ILS_INIT_BEST=str(cur), STOCK_DIR=str(args.stock),
                   PYTHONPATH=":".join(pp))
        iout = args.work / f"deepen{seed}_ils"
        subprocess.run([sys.executable, str(pb.ILS_BENCH), str(fix), str(frame2),
                        str(args.seconds), "6", str(iout)], env=env,
                       capture_output=True, text=True, timeout=args.seconds * 8)
        dirs.append(iout)
    fb2 = pb.find_best_vector(basis, dirs)
    if fb2 and fb2[0] < q:
        q2, vec2, src2 = fb2
        (args.work / "CROSSING.json").write_text(json.dumps(
            {"idx": args.index, "seed": seed, "q": q2, "vec": vec2, "source": src2}))
        with open(args.work / "results.jsonl", "a") as fh:
            fh.write(json.dumps({"idx": args.index, "seed": seed, "bench_best_q": q2, "deepened": True}) + "\n")
        print(f"[DEEPEN] seed={seed} improved q {q} -> {q2} (CROSSING.json updated)", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--index", type=int, required=True)
    ap.add_argument("--lo", type=int, required=True)
    ap.add_argument("--hi", type=int, required=True)
    ap.add_argument("--topk", type=int, default=12)
    ap.add_argument("--mode", choices=["topk","benchall"], default="topk")
    ap.add_argument("--widths", default="52 64 80")
    ap.add_argument("--cross-q", type=int, required=True)
    ap.add_argument("--stock", default=str(HERE / "benchmark-runs" / "2026-12-17" / "stock-free-hall"))
    ap.add_argument("--seconds", type=int, default=600, help="bench budget per candidate")
    ap.add_argument("--work", type=Path, required=True)
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)

    if args.mode == "benchall":
        res_path = args.work / "results.jsonl"
        for seed in range(args.lo, args.hi):
            fix, _rows, n = pb.mint(args.index, seed, args.work)
            outdir = args.work / f"bench_seed{seed}"
            best = pb.run_bench(args.stock, fix, outdir, n, cap=None, tower=False,
                                seconds=args.seconds, widths=args.widths)
            rec = {"idx": args.index, "seed": seed, "bench_best_q": best}
            with open(res_path, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            print(f"[BENCHALL] seed={seed} bench_best_q={best} cross<={args.cross_q}", flush=True)
            if best is not None and best <= args.cross_q:
                deepen_and_record(args, seed, fix, n, outdir, best)
        print("[DONE] benchall complete", flush=True)
        return 0
    scored = []
    for seed in range(args.lo, args.hi):
        _fix, rows, _n = pb.mint(args.index, seed, args.work)
        _red, bq = pb.lll_best(rows)
        scored.append((bq, seed))
        if seed % 500 == 499:
            print(f"[LLL] idx{args.index} seed={seed + 1} best_sofar={min(scored)}", flush=True)
    scored.sort()
    print(f"[LLL] done {len(scored)} seeds; top{args.topk}: {scored[:args.topk]}", flush=True)
    (args.work / "lll_ranking.json").write_text(json.dumps(scored[:50]))

    res_path = args.work / "results.jsonl"
    for bq, seed in scored[:args.topk]:
        fix, _rows, n = pb.mint(args.index, seed, args.work)
        outdir = args.work / f"bench_seed{seed}"
        best = pb.run_bench(args.stock, fix, outdir, n, cap=None, tower=False,
                            seconds=args.seconds, widths="52 64 80")
        rec = {"idx": args.index, "seed": seed, "lll_q": bq, "bench_best_q": best}
        with open(res_path, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        print(f"[BENCH] seed={seed} lll_q={bq} bench_best_q={best} cross<={args.cross_q}", flush=True)
        if best is not None and best <= args.cross_q:
            deepen_and_record(args, seed, fix, n, outdir, best)
    print("[DONE] scan complete", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
