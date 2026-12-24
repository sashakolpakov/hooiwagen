"""Progressive BKZ on a saved frame: increasing block sizes, frame per stage.

Replaces ad-hoc time-capped `fplll -a bkz` CLI runs with one driver that
escalates block sizes, writes the frame after every stage, and reports
row-norm statistics plus whether each stage was capped. fpylll's
BKZ.reduction MAX_TIME path aborts via cysignals in fpylll 0.6.4, so
stages shell out to the fplll CLI (mpfr), whose internal cap flushes a
partial basis reliably.

Usage:
  python3 progressive_bkz.py FRAME.basis OUT_DIR [--blocks 30 40 50]
      [--max-seconds-per-stage 1200]

Input/output frames: plain whitespace rows. fplll bracket format is
converted internally. Output: OUT_DIR/frame-<beta>.basis + report.json.
"""
import argparse
import json
import subprocess
import time
from pathlib import Path


def read_frame(path):
    return [list(map(int, line.split()))
            for line in Path(path).read_text().splitlines() if line.strip()]


def write_frame(rows, path):
    Path(path).write_text("".join(" ".join(map(str, r)) + "\n" for r in rows))


def write_bracket(rows, path):
    with Path(path).open("w") as fh:
        fh.write("[[ " + " ".join(map(str, rows[0])) + " ]\n")
        for r in rows[1:-1]:
            fh.write("[ " + " ".join(map(str, r)) + " ]\n")
        fh.write("[ " + " ".join(map(str, rows[-1])) + " ]]\n")


def read_bracket(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        s = line.strip().strip("[]")
        if s.split():
            rows.append(list(map(int, s.split())))
    return rows


def shortest_rows(rows, k=5):
    return sorted(sum(x * x for x in r) for r in rows)[:k]


def fiber_row_order(rows, e):
    """Order basis rows by dominant tower fiber.

    Fiber u = {u, u+e, u+2e, ...} is one subfield coefficient block for
    E = Q(zeta^e). A row's fiber is the u maximising its squared mass on
    that fiber; rows sort by (fiber, norm). NOTE: permuting *coordinates*
    would be an ambient isometry (Gram unchanged) and cannot affect BKZ;
    only basis-row order can. Returns (ordered_rows, row_perm) with
    ordered[j] = rows[row_perm[j]].
    """
    def key(item):
        idx, row = item
        mass = [0] * e
        for i, x in enumerate(row):
            mass[i % e] += x * x
        u = max(range(e), key=lambda uu: mass[uu])
        return (u, -mass[u], idx)
    ordered = sorted(enumerate(rows), key=key)
    return [r for _, r in ordered], [i for i, _ in ordered]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frame", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--blocks", type=int, nargs="+", default=[30, 40])
    parser.add_argument("--max-seconds-per-stage", type=float, default=1800.0)
    parser.add_argument("--fiber-e", type=int, default=0,
                        help="tower fiber grouping index e (0 = natural order)")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rows = read_frame(args.frame)
    report = {"input": str(args.frame), "rank": len(rows), "fiber_e": args.fiber_e,
              "initial_shortest_rows": shortest_rows(rows), "stages": []}
    if args.fiber_e:
        rows, _row_perm = fiber_row_order(rows, args.fiber_e)
    write_frame(rows, args.out / "frame-input.basis")
    for beta in args.blocks:
        bracket_in = args.out / f"in-bk{beta}.txt"
        bracket_out = args.out / f"out-bk{beta}.txt"
        write_bracket(rows, bracket_in)
        cap = int(args.max_seconds_per_stage)
        start = time.monotonic()
        with bracket_out.open("wb") as sink:
            proc = subprocess.run(
                ["nice", "-n", "19", "timeout", str(cap + 300), "fplll",
                 "-a", "bkz", "-b", str(beta), "-bkzmaxtime", str(cap),
                 "-f", "mpfr", "-p", "256", str(bracket_in)],
                stdout=sink, stderr=subprocess.PIPE, timeout=cap + 360)
        wall = time.monotonic() - start
        err = proc.stderr.decode(errors="replace").strip()
        capped = "time limit" in err
        if bracket_out.stat().st_size == 0:
            report["stages"].append({"block_size": beta, "status": "failed",
                                     "wall_seconds": round(wall, 1), "diagnostic": err[:200]})
            print(json.dumps(report["stages"][-1]))
            break
        rows = read_bracket(bracket_out)
        fname = f"frame-bk{beta}.basis"
        write_frame(rows, args.out / fname)
        stage = {"block_size": beta, "capped": capped, "wall_seconds": round(wall, 1),
                 "file": fname, "shortest_rows": shortest_rows(rows), "diagnostic": err[:200]}
        report["stages"].append(stage)
        print(json.dumps(stage))
    (args.out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"outcome": "done", "stages": len(report["stages"])}))


if __name__ == "__main__":
    main()
