#!/usr/bin/env python3
"""hall_monitor.py -- live hall leader monitor with automatic counter-hunts.

Polls svphalloffame.php (SVP) or alphasvphalloffame.php (Approx-SVP), parses
pos/rank/idx/seed/norm/entrant/date rows, keeps per-rank leaders, diffs vs the
on-disk snapshot, and logs every change. If a Hooiwagen-held rank (or a
contested rank) is overtaken, it immediately launches counter-hunts on
DIFFERENT seeds (SVP beat is rank-wide): a remote pushbutton seq-ils unit and
a local pushbutton seq-ils chunk, hourly-deduped per rank. Never submits.

Usage:
  python3 hall_monitor.py --hall Approx-SVP          # loop, 10-min polls
  SVP_MONITOR_ONCE=1 python3 hall_monitor.py --hall SVP   # single pass, no firing
"""
import argparse, json, os, re, shlex, subprocess, sys, time, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
HALLS = {
    "SVP": ("svphalloffame.php", "/tmp/svp_leaders_snapshot.json", {52, 54, 56, 58, 60, 64, 66, 70, 72}),
    "Approx-SVP": ("alphasvphalloffame.php", "/tmp/approx_leaders_snapshot.json",
                   {160, 180, 200, 210, 220, 228, 250, 270, 306, 310, 320}),
}
last_counter = {}


def is_own(e):
    return ("Hooiwagen" in e) or ("Kolpakov" in e)

def fetch_lead(url):
    req = urllib.request.Request(
        f"https://www.latticechallenge.org/ideallattice-challenge/{url}",
        headers={"User-Agent": "Mozilla/5.0"})
    t = urllib.request.urlopen(req, timeout=60).read().decode(errors="ignore")
    s = re.sub(r"<[^>]+>", " ", t)
    s = re.sub(r"[ \t]+", " ", s)
    rows = re.findall(r"(\d+) (\d+) (\d+) (\d+) (\d+) (.+?) vec (yes|no) (\d{4}-\d{1,2}-\d{1,2})", s)
    lead = {}
    for _pos, rank, idx, seed, norm, entrant, _yn, date in rows:
        r = int(rank)
        if r not in lead:
            lead[r] = [int(norm), int(idx), int(seed), entrant.strip(), date]
    return lead, len(rows)


def launch_counter(hall, rank, idx, norm, entrant):
    key = (hall, rank)
    now = int(time.time())
    if key in last_counter and now - last_counter[key] < 3600:
        print(f"[{hall}] counter rank{rank} skipped (hourly dedupe)", flush=True)
        return
    last_counter[key] = now
    seed = 3000000 + rank * 1000 + (now % 400000)
    logf = f"/tmp/{hall}_monitor.log"
    # remote pushbutton seq-ils on a fresh seed of the same idx
    inner = (f"/home/ubuntu/venv/bin/python /home/ubuntu/hwx/pb/pushbutton.py --strategy seq-ils "
             f"--index {idx} --seed {seed} --leader-norm {norm} --seconds 2700 --ils-rounds 12 "
             f"--out /home/ubuntu/hwx/pbout/auto_{rank}_{seed} > /home/ubuntu/hwx/pbout/auto_{rank}_{seed}.log 2>&1")
    unit = f"hwxauto{rank}s{seed}"
    remote = (f"sudo systemd-run --unit={unit} --property=CPUWeight=800 --property=Nice=-5 "
              f"--setenv=OMP_NUM_THREADS=1 --setenv=OPENBLAS_NUM_THREADS=1 --setenv=MKL_NUM_THREADS=1 "
              f"/bin/bash -c {shlex.quote(inner)}")
    try:
        r = subprocess.run(["ssh", "-o", "ConnectTimeout=15", "-o", "StrictHostKeyChecking=no",
                            "ubuntu@68.209.105.208", remote], capture_output=True, text=True, timeout=180)
        print(f"[{hall}] COUNTER remote rank{rank} idx{idx} seed{seed} rc={r.returncode}", flush=True)
    except Exception as e:
        print(f"[{hall}] COUNTER remote rank{rank} failed: {e}", flush=True)
    # local pushbutton seq-ils chunk
    try:
        lf = open(f"/tmp/pb_auto_{rank}_{seed}.log", "a")
        subprocess.Popen([sys.executable, "pushbutton.py", "--strategy", "seq-ils",
                          "--index", str(idx), "--seed", str(seed + 50000),
                          "--leader-norm", str(norm), "--seconds", "2700", "--ils-rounds", "12",
                          "--out", f"/tmp/pb_auto_{rank}_{seed}"],
                         cwd=str(HERE), stdout=lf, stderr=lf, start_new_session=True,
                         env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"))
        print(f"[{hall}] COUNTER local rank{rank} idx{idx} seed{seed + 50000} launched", flush=True)
    except Exception as e:
        print(f"[{hall}] COUNTER local rank{rank} failed: {e}", flush=True)
    with open(logf, "a") as f:
        f.write(f"COUNTER {hall} rank{rank} idx{idx} seed{seed} norm{norm} entrant={entrant}\n")


def one_pass(hall, prev, fire=True):
    url, snap_path, contested = HALLS[hall]
    lead, nrows = fetch_lead(url)
    initializing = not prev
    changes = []
    for r in sorted(set(lead) | set(prev)):
        if lead.get(r) != prev.get(r):
            changes.append(r)
            if initializing:
                continue
            msg = (f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} [{hall}] rank{r}: "
                   f"{prev.get(r)} -> {lead.get(r)}")
            print(msg, flush=True)
            with open(f"/tmp/{hall}_monitor.log", "a") as f:
                f.write(msg + "\n")
            nl, pl = lead.get(r), prev.get(r)
            if fire and nl and not is_own(nl[3]):
                if (pl and is_own(pl[3])) or r in contested or pl is None:
                    print(f"[{hall}] OVERTAKEN rank{r} by {nl[3]} norm{nl[0]} -> counter-hunt", flush=True)
                    launch_counter(hall, r, nl[1], nl[0], nl[3])
    if lead:
        json.dump({str(k): v for k, v in lead.items()}, open(snap_path, "w"), indent=1)
    print(f"[{hall}] pass rows={nrows} ranks={len(lead)} initializing={initializing} changes={changes}", flush=True)
    return lead


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--hall", choices=sorted(HALLS), required=True)
    args = ap.parse_args()
    snap_path = HALLS[args.hall][1]
    prev = {}
    try:
        prev = {int(k): v for k, v in json.load(open(snap_path)).items()}
    except Exception:
        pass
    if os.environ.get("SVP_MONITOR_ONCE"):
        one_pass(args.hall, prev, fire=False)
        return 0
    while True:
        try:
            prev = one_pass(args.hall, prev, fire=True)
        except Exception as e:
            print(f"[{args.hall}] monitor error: {e}", flush=True)
        time.sleep(600)


if __name__ == "__main__":
    raise SystemExit(main())
