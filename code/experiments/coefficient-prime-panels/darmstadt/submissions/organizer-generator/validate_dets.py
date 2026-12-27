#!/usr/bin/env python3
"""Validate generate_ideal_compat determinants against organizer ZIP fixtures.

Reads ../entries.sqlite3 (inputs + hall fixtures in ../inputs/*.hnf.gz),
runs the built generator for a sample of (index, seed) pairs, and compares
the generated determinant (first matrix entry) with the fixture determinant
(first HNF column head). Exit 0 iff all sampled determinants match.

Usage: python3 validate_dets.py [--max-rank 64] [--stride 1] [--binary ./generate_ideal_compat]
"""
import argparse, sqlite3, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUB = HERE.parent
sys.path.insert(0, str(SUB))
from verification import Basis, wire_bytes  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-rank", type=int, default=64)
    ap.add_argument("--stride", type=int, default=1, help="sample every Nth fixture above max-rank sample")
    ap.add_argument("--binary", default=str(HERE / "generate_ideal_compat"))
    args = ap.parse_args()

    con = sqlite3.connect(str(SUB / "entries.sqlite3"))
    rows = list(con.execute("SELECT rank,idx,seed,hnf_sha FROM inputs ORDER BY rank,idx,seed"))
    sel = [r for i, r in enumerate(rows)
           if r[0] <= args.max_rank or (args.stride > 1 and i % args.stride == 0)]
    ok = bad = 0
    for rank, idx, seed, sha in sel:
        basis = Basis.read(wire_bytes(SUB / "inputs" / f"{sha}.hnf.gz"))
        out = subprocess.run([args.binary, "--index", str(idx), "--seed", str(seed)],
                             capture_output=True, text=True, timeout=600)
        if out.returncode != 0:
            print("GENFAIL", rank, idx, seed, out.stderr.strip()[:200]); bad += 1; continue
        first = out.stdout.split("[[", 1)[1].split()[0].strip("[] ,")
        if int(first) == basis.column[0]:
            ok += 1
        else:
            bad += 1
            print("MISMATCH", rank, idx, seed)
    print(f"OK {ok} BAD {bad} of {len(sel)}")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
