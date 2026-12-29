#!/usr/bin/env python3
"""rotate_descent.py -- huge-rotation basin-escape trials for plateaued frames.

When bench/ILS plateaus at an incumbent combo, apply a LARGE random unimodular
rotation (hundreds of random transvections, all rows free -- no argmin-row
protection) to the frame, then bench-measure the rotated frame. Different
basins can surface independent short vectors (near-orthogonal successive-minima
directions) that window-local search anchored on the incumbent never reaches.
Determinant is preserved by construction (elementary row operations).
Records any q <= CROSS_Q to CROSSING.json (submit promptly, then deepen there).

Examples:
  python3 rotate_descent.py --hnf fixture.hnf --frame frame.basis --cross-q 2439844 \
      --trials 12 --seconds 300 --work /tmp/rot54a --stock /path/to/stock-free-hall
"""
import argparse, json, random, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pushbutton as pb  # noqa: E402
from verification import Basis  # noqa: E402


def load_frame(path):
    return [[int(x) for x in ln.split()] for ln in open(path) if ln.strip()]


def rotate(rows, rng, nops):
    n = len(rows)
    B = [r[:] for r in rows]
    for _ in range(nops):
        i, j = rng.randrange(n), rng.randrange(n)
        if i == j:
            continue
        c = rng.choice([-3, -2, -1, 1, 2, 3])
        Bi, Bj = B[i], B[j]
        B[i] = [a + c * b for a, b in zip(Bi, Bj)]
    return B


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--hnf", type=Path, required=True)
    ap.add_argument("--frame", type=Path, required=True)
    ap.add_argument("--cross-q", type=int, required=True)
    ap.add_argument("--trials", type=int, default=12)
    ap.add_argument("--seconds", type=int, default=300, help="bench budget per trial")
    ap.add_argument("--nops", type=int, default=400, help="transvections per rotation")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--stock", default=str(HERE / "benchmark-runs" / "2026-12-17" / "stock-free-hall"))
    ap.add_argument("--work", type=Path, required=True)
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    base = load_frame(args.frame)
    n = len(base)
    basis = Basis.read(args.hnf.read_bytes())
    best_overall = None
    for t in range(args.trials):
        B = rotate(base, rng, args.nops)
        fpath = args.work / f"rot{t}.basis"
        fpath.write_text("".join(" ".join(map(str, r)) + "\n" for r in B))
        outdir = args.work / f"trial{t}"
        bq = pb.run_bench(args.stock, args.hnf, outdir, n, cap=None, basis=fpath,
                          tower=False, seconds=args.seconds, widths="52 64 80")
        print(f"[ROT] trial={t} bench_best_q={bq} cross<={args.cross_q}", flush=True)
        with open(args.work / "results.jsonl", "a") as fh:
            fh.write(json.dumps({"trial": t, "bench_best_q": bq}) + "\n")
        if bq is not None and (best_overall is None or bq < best_overall):
            best_overall = bq
        if bq is not None and bq <= args.cross_q:
            fb = pb.find_best_vector(basis, [outdir])
            if fb:
                q, vec, src = fb
                (args.work / "CROSSING.json").write_text(json.dumps(
                    {"idx": None, "trial": t, "q": q, "vec": vec, "source": src}))
                print(f"[HARVEST] trial={t} q={q} <= cross {args.cross_q} -> CROSSING.json", flush=True)
    print(f"[DONE] trials={args.trials} best_overall={best_overall} cross<={args.cross_q}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
