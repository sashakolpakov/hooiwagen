#!/usr/bin/env python3
"""self_improve.py -- SEPARATE automation stream: improve Hooiwagen over Hooiwagen.

Distinct from hall_monitor.py (which only counter-attacks rival gains): this
daemon watches the leader snapshots for ranks WE hold and launches same-seed
deepening strikes (BKZ + enum at cap (norm-1)^2) so fresh wins are widened
before a rival can descend the same lattice deeper. Rate-limited (max units
concurrent), deduped by (hall, rank, idx, seed, norm), persisted in
/tmp/self_improve_state.json. Never submits (crossings surface via scans/monitors).

Usage: python3 self_improve.py [--once]
"""
import json, os, shlex, subprocess, sys, time
from pathlib import Path

SNAPS = {"SVP": "/tmp/svp_leaders_snapshot.json", "Approx-SVP": "/tmp/approx_leaders_snapshot.json"}
STATE = Path("/tmp/self_improve_state.json")
MAX_CONCURRENT = 6


def is_own(e):
    return ("Hooiwagen" in e) or ("Kolpakov" in e)


def remote(cmd):
    r = subprocess.run(["ssh", "-o", "ConnectTimeout=15", "-o", "StrictHostKeyChecking=no",
                        "ubuntu@68.209.105.208", cmd], capture_output=True, text=True, timeout=180)
    return r


def active_self_units():
    r = remote("systemctl list-units 'hwxself*' --no-legend --state=active 2>/dev/null | wc -l")
    try:
        return int(r.stdout.strip().splitlines()[-1])
    except Exception:
        return 0


def launch_deepen(hall, rank, idx, seed, norm):
    cap = (norm - 1) ** 2
    unit = f"hwxself{rank}_{seed}"
    work = f"/home/ubuntu/hwx/self{rank}_{seed}"
    inner = (f"mkdir -p {work} && cd {work} && "
             f"/home/ubuntu/venv/bin/python /home/ubuntu/hwx/mkstrike.py {idx} {seed} >> strike.log 2>&1 && "
             f"/home/ubuntu/hwx/bkz_fast7 lll.basis 48 bkz.basis 5000000 3 >> strike.log 2>&1 && "
             f"/home/ubuntu/hwx/enum_fast5 bkz.basis {cap} 60000000000 enum_found.txt > enum.log 2>&1")
    cmd = (f"sudo systemd-run --unit={unit} --property=CPUWeight=1000 --property=Nice=-10 "
           f"/bin/bash -c {shlex.quote(inner)}")
    r = remote(cmd)
    print(f"[SELF] deepen {hall} rank{rank} idx{idx} seed{seed} norm{norm} unit={unit} rc={r.returncode}", flush=True)
    with open("/tmp/self_improve.log", "a") as f:
        f.write(f"LAUNCH {hall} rank{rank} idx{idx} seed{seed} norm{norm} unit={unit}\n")
    return r.returncode == 0


def cycle(state):
    launched_keys = set(state.get("launched", []))
    queue = []
    for hall, snap in SNAPS.items():
        try:
            lead = {int(k): v for k, v in json.load(open(snap)).items()}
        except Exception:
            continue
        for rank, (norm, idx, seed, entrant, _date) in sorted(lead.items()):
            if not is_own(entrant):
                continue
            if hall == "Approx-SVP" and rank > 200:
                continue  # deepening strikes bounded to feasible ranks; SVP is <=180 anyway
            key = f"{hall}|{rank}|{idx}|{seed}|{norm}"
            if key not in launched_keys:
                queue.append((0 if hall == "SVP" else 1, rank, hall, idx, seed, norm, key))
    queue.sort()
    room = MAX_CONCURRENT - active_self_units()
    for _prio, rank, hall, idx, seed, norm, key in queue[:max(0, room)]:
        if launch_deepen(hall, rank, idx, seed, norm):
            launched_keys.add(key)
            state["launched"] = sorted(launched_keys)
            STATE.write_text(json.dumps(state, indent=1))
    print(f"[SELF] cycle queue={len(queue)} room={room} launched_total={len(launched_keys)}", flush=True)
    return state


def main():
    state = {}
    if STATE.exists():
        try:
            state = json.loads(STATE.read_text())
        except Exception:
            state = {}
    if "--once" in sys.argv:
        cycle(state)
        return 0
    while True:
        try:
            state = cycle(state)
        except Exception as e:
            print(f"[SELF] error: {e}", flush=True)
        time.sleep(600)


if __name__ == "__main__":
    raise SystemExit(main())
