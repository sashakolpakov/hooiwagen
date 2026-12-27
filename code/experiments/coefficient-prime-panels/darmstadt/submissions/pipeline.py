#!/usr/bin/env python3
"""pipeline.py -- push-button lottery arm: mint -> LLL -> enumerate -> verify.

Mints organizer-identical fixtures for arbitrary (index, seed) pairs with
organizer-generator/generate_ideal_compat (server generates the same
lattices on-the-fly at rank >= 52), reduces with FLINT LLL, exhaustively
enumerates with enum_fast4 at a tightened cap, reconstructs the physical
vector, and verifies it with Basis.verify against the minted HNF.
Never submits; writes candidate JSON + vector files for the registry flow
(see PIPELINE.md section 6). For bench-ladder lattices use auto_hunt.py.

Examples:
  # scan seeds cheaply (LLL norms only):
  python3 pipeline.py --index 53 --seeds 0:500 --lll-only
  # full hunt on one seed, cap = (leader-1)^2:
  python3 pipeline.py --index 53 --seed 999 --leader-norm 1727 --enum-bin /path/to/enum_fast4
"""
import argparse, json, os, re, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verification import Basis, vector_text, wire_bytes  # noqa: E402

GEN = HERE / "organizer-generator" / "generate_ideal_compat"


def mint(idx, seed):
    out = subprocess.run([str(GEN), "--index", str(idx), "--seed", str(seed)],
                         capture_output=True, text=True, timeout=300)
    if out.returncode != 0:
        raise RuntimeError(f"generator failed idx={idx} seed={seed}: {out.stderr.strip()[:200]}")
    lines = out.stdout.splitlines()
    n = int(lines[-2].split()[0])
    rows = [[int(x) for x in re.findall(r"-?\d+", l)] for l in lines[:n]]
    if len(rows) != n or any(len(r) != n for r in rows):
        raise RuntimeError("bad generated matrix")
    return out.stdout, rows, n


def lll_reduce(rows):
    from flint import fmpz_mat
    n = len(rows)
    R = fmpz_mat(rows).lll()
    red = [[int(R[r, c]) for c in range(n)] for r in range(n)]
    best_q = min(sum(x * x for x in row) for row in red)
    return red, best_q


def run_enum(enum_bin, basis_path, cap, budget, found_path, crack):
    env = dict(os.environ)
    if crack:
        env["ENUM_CRACK"] = "1"
    r = subprocess.run([str(enum_bin), str(basis_path), str(cap), str(budget), str(found_path)],
                       capture_output=True, text=True, env=env, timeout=None)
    m = re.search(r"BEST q=(\d+)", r.stderr)
    done = re.search(r"ENUM DONE .*found=(\d)", r.stderr)
    return (int(m.group(1)) if m else None,
            bool(done and done.group(1) == "1"),
            r.stderr.strip().splitlines()[-1] if r.stderr.strip() else "")


def hunt_one(idx, seed, args):
    text, rows, n = mint(idx, seed)
    fixture = args.out / f"idx{idx}_seed{seed}.hnf"
    fixture.write_text(text)
    red, lll_q = lll_reduce(rows)
    rec = dict(idx=idx, seed=seed, rank=n, lll_q=lll_q)
    print(f"[idx{idx} seed{seed}] rank={n} LLL q={lll_q} norm~{int(lll_q ** 0.5)}", flush=True)
    if args.lll_only:
        return rec
    cap = args.r2
    if cap is None and args.leader_norm is not None:
        cap = (args.leader_norm - 1) ** 2
    if cap is None or cap > lll_q:
        cap = lll_q
    basis_path = args.out / f"idx{idx}_seed{seed}.basis"
    basis_path.write_text("\n".join(" ".join(map(str, row)) for row in red) + "\n")
    found_path = args.out / f"idx{idx}_seed{seed}_found.txt"
    best_q, found, last = run_enum(args.enum_bin, basis_path, cap, args.nodes, found_path, args.crack)
    rec.update(dict(cap=cap, enum_found=found, enum_best_q=best_q))
    print(f"  enum cap={cap}: found={found} best_q={best_q} ({last})", flush=True)
    if not found:
        rec["verdict"] = "exhausted-no-vector-below-cap" if best_q is None else "?"
        return rec
    toks = found_path.read_text().split()
    combo = [int(t) for t in toks[:-1]]
    phys = [sum(combo[i] * red[i][j] for i in range(n)) for j in range(n)]
    basis = Basis.read(wire_bytes(fixture))
    qv, _ = basis.verify(phys)
    rec.update(dict(q=int(qv), verified=True))
    if int(qv) != best_q:
        rec["verdict"] = f"VERIFY-MISMATCH enum={best_q} verify={qv}"
        return rec
    vf = args.out / f"idx{idx}_seed{seed}_q{qv}.txt"
    vf.write_text(vector_text(phys))
    rec.update(dict(vector_file=str(vf), verdict="VERIFIED-CANDIDATE"))
    print(f"  VERIFIED q={qv} norm~{int(qv ** 0.5)} -> {vf}", flush=True)
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--index", type=int, required=True)
    ap.add_argument("--seed", type=int)
    ap.add_argument("--seeds", help="range LO:HI (exclusive) for scan/hunt")
    ap.add_argument("--leader-norm", type=int, help="rank-wide leader norm; cap=(leader-1)^2")
    ap.add_argument("--r2", type=int, help="explicit squared-norm cap override")
    ap.add_argument("--nodes", type=int, default=40_000_000_000)
    ap.add_argument("--enum-bin", default=os.environ.get("ENUM_FAST4", "enum_fast4"))
    ap.add_argument("--lll-only", action="store_true", help="skip enumeration (fast seed scan)")
    ap.add_argument("--crack", action="store_true", help="enum_fast4 crack mode (leaf margin; not a proof)")
    ap.add_argument("--out", type=Path, default=Path("/tmp/pipeline_out"))
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    if args.seeds:
        lo, hi = map(int, args.seeds.split(":"))
        seeds = list(range(lo, hi))
    elif args.seed is not None:
        seeds = [args.seed]
    else:
        ap.error("--seed or --seeds required")

    if args.dry_run:
        print(f"would mint idx={args.index} seeds={seeds[0]}..{seeds[-1]} ({len(seeds)}), "
              f"lll_only={args.lll_only}, cap={'lll_q' if args.r2 is None and args.leader_norm is None else (args.r2 or (args.leader_norm-1)**2)}, "
              f"enum={args.enum_bin}, out={args.out}")
        return 0

    if not GEN.exists():
        print(f"generator binary missing: {GEN} (build: make -C {GEN.parent})", file=sys.stderr)
        return 2
    if not args.lll_only and not Path(args.enum_bin).exists() and args.enum_bin != "enum_fast4":
        print(f"enum binary missing: {args.enum_bin}", file=sys.stderr)
        return 2

    args.out.mkdir(parents=True, exist_ok=True)
    results = []
    for seed in seeds:
        try:
            results.append(hunt_one(args.index, seed, args))
        except Exception as e:
            print(f"[idx{args.index} seed{seed}] ERROR {e}", flush=True)
            results.append(dict(idx=args.index, seed=seed, verdict=f"error: {e}"))
    summary = args.out / f"pipeline_summary_idx{args.index}.json"
    summary.write_text(json.dumps(results, indent=1))
    hits = [r for r in results if r.get("verdict") == "VERIFIED-CANDIDATE"]
    print(f"done: {len(results)} seeds, {len(hits)} verified candidates -> {summary}")
    return 0 if hits or args.lll_only else 1


if __name__ == "__main__":
    raise SystemExit(main())
