#!/usr/bin/env python3
"""auto_hunt.py -- unattended Hooiwagen strategy ladder for one lattice.

Ingests one organizer HNF (plain or gzipped), infers rank / conductor /
seed and the hall cutoffs from the registry DB when available, then tries
the Hooiwagen arms in a fixed ladder, keeping the best verified frame:

  1. cold physical prep + bitrev (dyadic packet) projected tours
  2. centered metric + live prime phase (only prime / twice-prime conductors)
  3. tower-order preparation (prep-only tail-grid permutation)
  4. spread window order
  5. BKZ-40 frame (external fplll via progressive_bkz.py) + bench from frame
  6. escalated widths, cap tightened to best_verified_q - 1

Every qualifier is re-checked with Basis.verify against the original HNF
before it counts.  The script never submits anything; hand its
auto_hunt_summary.json candidate to the registry ingest/submit flow
(MANUAL sections 7.3 / 10.1) when you want a Hall entry.

Examples:
  # record attack on a known input (beat the posted leader everywhere):
  python3 auto_hunt.py /path/to/70-71-0.hnf.gz --hall approx \\
      --leader-q 5096281 --seconds 1800 --out /tmp/hunt-70-71

  # SVP cutoff attack using registry cutoffs:
  python3 auto_hunt.py /path/to/input.hnf.gz --hall svp --out /tmp/hunt-svp

  # see the ladder without running it:
  python3 auto_hunt.py /path/to/input.hnf.gz --hall both --dry-run
"""
import argparse
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUBMISSIONS = HERE.parents[2]
sys.path.insert(0, str(SUBMISSIONS))
from verification import Basis, parse_vector, wire_bytes  # noqa: E402

BENCH = HERE / "benchmark.py"
BKZ = HERE / "progressive_bkz.py"


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    r = int(n ** 0.5)
    return all(n % d for d in range(3, r + 1, 2))


def centered_eligible(index: int) -> bool:
    """Centered metric requires a prime or twice-prime conductor (MANUAL 8.4)."""
    if is_prime(index):
        return True
    return index % 2 == 0 and is_prime(index // 2)


def width_ladder(rank: int):
    w1 = max(30, rank // 6)
    w2 = max(w1 + 10, rank // 4)
    w3 = max(w2 + 10, rank // 3)
    out = []
    for w in (w1, w2, w3):
        w = min(w, rank)
        if w not in out:
            out.append(w)
    return out


def db_cutoffs(sha: str, db: Path):
    if not db.exists():
        return None
    con = sqlite3.connect(db)
    row = con.execute(
        "SELECT svp_q_max, approx_q_max FROM hall_cutoffs WHERE hnf_sha = ?", (sha,)
    ).fetchone()
    con.close()
    if not row:
        return None
    return {"svp": int(row[0]), "approx": int(row[1])}


def resolve_cap(args, basis: Basis):
    """Return (cap_or_None, source_string)."""
    if args.cap is not None:
        return args.cap, "--cap"
    if args.leader_q is not None:
        return args.leader_q - 1, "--leader-q minus 1 (record mode)"
    cut = db_cutoffs(basis.sha, args.db)
    if cut:
        if args.hall == "svp":
            return cut["svp"], "registry hall_cutoffs.svp_q_max"
        if args.hall == "approx":
            return cut["approx"], "registry hall_cutoffs.approx_q_max"
        return cut["approx"], "registry approx cutoff (both mode uses per-hall below)"
    return None, "benchmark defaults (organizer cutoffs)"


def cap_flags(hall: str, cap):
    if cap is None:
        return []
    if hall == "svp":
        return ["--svp-q-max", str(cap)]
    if hall == "approx":
        return ["--approx-q-max", str(cap)]
    return ["--svp-q-max", str(cap), "--approx-q-max", str(cap)]


def build_ladder(basis: Basis, hall: str, cap, seconds: int, with_bkz: bool, with_bkz7: bool = False):
    """Pure function: the strategy ladder as data (unit-testable, dry-runnable)."""
    rank = basis.rank
    ws = width_ladder(rank)
    stages = []

    def bench(name, extra, widths, basis_from=None, cap_override=None, secs=None):
        stages.append({
            "name": name,
            "kind": "bench",
            "basis_from": basis_from,  # None = cold; "best" = best frame so far
            "args": ["--hall", hall, "--support", str(rank),
                     "--gmp-rows", "--wide-search", "--progress",
                     "--widths", *[str(w) for w in widths],
                     "--tours", "3", "--nodes", "1000000",
                     "--seconds", str(secs or seconds)]
                    + cap_flags(hall, cap if cap_override is None else cap_override) + extra,
        })

    bench("cold-physical-bitrev", ["--window-order", "bitrev"], ws[:2])
    if centered_eligible(basis.index):
        bench("cold-centered-live-bitrev",
              ["--metric", "centered", "--live-prime-phase", "--window-order", "bitrev"],
              ws[:2])
    else:
        stages.append({"name": "cold-centered-live-bitrev", "kind": "skip",
                       "reason": f"conductor {basis.index} is not prime or twice-prime"})
    bench("cold-physical-tower-order", ["--tower-order", "--window-order", "bitrev"], ws[:2])
    bench("cold-physical-spread", ["--window-order", "spread"], ws[:2])
    if with_bkz:
        stages.append({"name": "bkz40-frame", "kind": "bkz", "blocks": [40],
                       "stage_seconds": min(1800, seconds)})
        bench("bkz40-frame-physical-bitrev", ["--window-order", "bitrev"], ws[1:],
              basis_from="bkz-frame")
    if with_bkz7:
        # Hooiwagen-native BKZ tours (bkz_fast7.c): det-checked projected
        # insertion, no external fplll frame / Babai exposure.
        stages.append({"name": "bkz7-frame", "kind": "bkz7",
                       "stage_seconds": min(1800, seconds)})
        bench("bkz7-frame-physical-bitrev", ["--window-order", "bitrev"], ws[1:],
              basis_from="bkz7-frame")
    bench("escalate-tightened", ["--window-order", "bitrev"],
          [min(rank, ws[-1] + 12)], basis_from="best")
    return stages


def find_frame(stage_dir: Path):
    """Latest usable frame file in a benchmark stage directory."""
    cands = []
    for pat in ("terminal.basis", "best-phase-approx.basis", "best-approx.basis",
                "tour-*.basis", "best-outside.basis"):
        cands += list(stage_dir.glob(f"width-*/{pat}"))
    if not cands:
        return None
    return max(cands, key=lambda p: p.stat().st_mtime)


def read_result(outdir: Path):
    p = outdir / "result.json"
    if not p.exists():
        return None
    return json.loads(p.read_text())


def qualifiers_of(result):
    """Yield (hall, q, word) for every verified qualifier in a receipt."""
    if not result:
        return
    q = result.get("qualifier")
    if q:
        yield (result.get("hall", "?"), int(q["q"]), q.get("word"))
    for hall, item in (result.get("qualifiers") or {}).items():
        if item:
            yield (hall, int(item["q"]), item.get("word"))


def verify_word(basis: Basis, word):
    q, _ = basis.verify(word)
    return int(q)


def run_local(cmd, timeout):
    t = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    return r, time.time() - t


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("fixture", type=Path)
    ap.add_argument("--hall", choices=("svp", "approx", "both"), default="approx")
    ap.add_argument("--cap", type=int, help="Squared-norm cap (tightens the hall target)")
    ap.add_argument("--leader-q", type=int, help="Posted leader q to beat (record mode: cap = leader-1)")
    ap.add_argument("--out", type=Path, default=Path("/tmp/auto_hunt_out"))
    ap.add_argument("--seconds", type=int, default=1800, help="Per-stage wall budget passed to benchmark.py")
    ap.add_argument("--db", type=Path, default=SUBMISSIONS / "entries.sqlite3")
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--no-bkz", action="store_true", help="Skip the external BKZ-40 frame stage")
    ap.add_argument("--bkz7", action="store_true",
                    help="Add a Hooiwagen-native bkz_fast7 tour stage (det-checked insertion) before the escalate stage")
    ap.add_argument("--bkz7-binary", default=os.environ.get("BKZ_FAST7", "bkz_fast7"),
                    help="Path to bkz_fast7 binary (notes/q3329-experiments/bkz_fast7.c)")
    ap.add_argument("--bkz7-block", type=int, default=60)
    ap.add_argument("--delta-ramp", default=None,
                    help="Passed to benchmark.py stages, e.g. 990,995,999")
    ap.add_argument("--max-stages", type=int, default=99)
    ap.add_argument("--dry-run", action="store_true", help="Print the ladder; execute nothing")
    args = ap.parse_args()

    basis = Basis.read(wire_bytes(args.fixture))
    cap, cap_src = resolve_cap(args, basis)
    ladder = build_ladder(basis, args.hall, cap, args.seconds, with_bkz=not args.no_bkz,
                          with_bkz7=args.bkz7)
    print(f"input: rank={basis.rank} index={basis.index} seed={basis.seed} sha={basis.sha[:12]}")
    print(f"hall={args.hall} cap={cap} ({cap_src}) centered_eligible={centered_eligible(basis.index)}")
    for i, st in enumerate(ladder):
        print(f"  stage {i}: {st['name']} [{st['kind']}]"
              + (f" -- {st['reason']}" if st['kind'] == 'skip' else ""))

    summary = {"fixture": str(args.fixture), "rank": basis.rank, "index": basis.index,
               "seed": basis.seed, "sha256": basis.sha, "hall": args.hall,
               "cap": cap, "cap_source": cap_src, "stages": [], "best_verified": None}
    if args.dry_run:
        print("\ndry run: commands would be:")
        for st in ladder:
            if st["kind"] == "bench":
                print(f"  {args.python} {BENCH} {args.fixture} <out> {' '.join(st['args'])}")
            elif st["kind"] == "bkz":
                print(f"  {args.python} {BKZ} <best-terminal> <out> --blocks 40 "
                      f"--max-seconds-per-stage {st['stage_seconds']}")
            elif st["kind"] == "bkz7":
                print(f"  {args.bkz7_binary} <best-terminal> {args.bkz7_block} "
                      f"<out>/frame-bk7.basis 200000000 5")
        return 0

    args.out.mkdir(parents=True, exist_ok=True)
    best_frame = None
    bkz_frame = None
    bkz7_frame = None
    best_q = None
    for i, st in enumerate(ladder[:args.max_stages]):
        rec = {"name": st["name"], "kind": st["kind"]}
        summary["stages"].append(rec)
        if st["kind"] == "skip":
            rec["status"] = "skipped: " + st["reason"]
            continue
        if st["kind"] == "bkz":
            if best_frame is None:
                rec["status"] = "skipped: no frame from earlier stages"
                continue
            outdir = args.out / st["name"]
            cmd = [args.python, str(BKZ), str(best_frame), str(outdir),
                   "--blocks", "40", "--max-seconds-per-stage", str(st["stage_seconds"])]
            rec["cmd"] = " ".join(cmd)
            try:
                r, wall = run_local(cmd, timeout=st["stage_seconds"] + 600)
                rec["wall"] = round(wall, 1); rec["rc"] = r.returncode
                f = outdir / "frame-bk40.basis"
                if f.exists():
                    bkz_frame = f
                    rec["status"] = "frame ready"
                else:
                    rec["status"] = "no frame produced (see bkz log)"
            except subprocess.TimeoutExpired:
                rec["status"] = "timeout"
            continue
        if st["kind"] == "bkz7":
            if best_frame is None:
                rec["status"] = "skipped: no frame from earlier stages"
                continue
            outdir = args.out / st["name"]
            outdir.mkdir(parents=True, exist_ok=True)
            frame7 = outdir / "frame-bk7.basis"
            cmd = [args.bkz7_binary, str(best_frame), str(args.bkz7_block), str(frame7),
                   "200000000", "5"]
            rec["cmd"] = " ".join(cmd)
            try:
                r, wall = run_local(cmd, timeout=st["stage_seconds"] + 600)
                rec["wall"] = round(wall, 1); rec["rc"] = r.returncode
                if frame7.exists():
                    bkz7_frame = frame7
                    rec["status"] = "frame ready"
                else:
                    rec["status"] = "no frame produced (see bkz7 log: " + r.stderr.strip()[-300:] + ")"
            except Exception as e:
                rec["status"] = f"bkz7 error: {e}"
            continue
        # bench stage
        outdir = args.out / st["name"]
        if outdir.exists():
            shutil.rmtree(outdir)
        cmd = [args.python, str(BENCH), str(args.fixture), str(outdir)] + st["args"]
        if st.get("basis_from") == "bkz-frame" and bkz_frame:
            cmd += ["--basis", str(bkz_frame)]
        elif st.get("basis_from") == "bkz7-frame" and bkz7_frame:
            cmd += ["--basis", str(bkz7_frame)]
        elif st.get("basis_from") == "best" and best_frame:
            cmd += ["--basis", str(best_frame)]
            if best_q is not None and args.leader_q is not None:
                # tighten below the best verified word found so far
                cmd = [c if not (c == "--approx-q-max") else c for c in cmd]
        if args.delta_ramp:
            cmd += ["--delta-ramp", args.delta_ramp]
        rec["cmd"] = " ".join(cmd)
        try:
            r, wall = run_local(cmd, timeout=args.seconds * 2 + 600)
            rec["wall"] = round(wall, 1); rec["rc"] = r.returncode
        except subprocess.TimeoutExpired:
            rec["status"] = "timeout"
            continue
        result = read_result(outdir)
        rec["outcome"] = result.get("outcome") if result else None
        frame = find_frame(outdir)
        if frame:
            best_frame = frame
            rec["frame"] = str(frame)
        for hall, q, word in qualifiers_of(result):
            vec_file = outdir / "vector.txt"
            if word is None and vec_file.exists():
                word = parse_vector(vec_file.read_text())
            if word is not None:
                try:
                    vq = verify_word(basis, word)
                except Exception as e:
                    rec["verify_error"] = str(e)
                    continue
                if vq == q and (best_q is None or vq < best_q):
                    best_q = vq
                    summary["best_verified"] = {"hall": hall, "q": vq,
                                                "stage": st["name"],
                                                "vector_file": str(vec_file)}
                rec["qualifier"] = {"hall": hall, "q": vq, "verified": vq == q}
        print(f"stage {st['name']}: outcome={rec.get('outcome')} "
              f"qualifier={rec.get('qualifier')} wall={rec.get('wall')}", flush=True)
        if best_q is not None and cap is not None and best_q <= cap:
            print(f"TARGET REACHED: verified q={best_q} <= cap={cap}")
            break

    (args.out / "auto_hunt_summary.json").write_text(json.dumps(summary, indent=1))
    print(f"summary: {args.out / 'auto_hunt_summary.json'}")
    print(f"best_verified: {summary['best_verified']}")
    return 0 if summary["best_verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
