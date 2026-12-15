"""Replay or rerun checkpointed BKZ on a frozen native Gaussian section."""
import argparse
import base64
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

from flint import fmpz_mat, nmod_mat

from block_sections import checked_input
from dyadic_tower import pack

HERE = Path(__file__).resolve().parent
INPUT_HASHES = {
    (512, 384): "89197d131d6fe058536336f9f06c5b99977a9fa262306b0aa31e2fe02acb5133",
    (1024, 256): "39e82cd62583d125672b0b2c14102b1079b4a6317e7c8944505e7bf7494e2a95",
    (512, 256): "89ec725bbf3103bda2e065e477b4dd6b66cce0a38644a6b87b225da4750a2688",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def unpack(raw):
    matches = re.findall(rb"\[([^\[\]]+)\]", raw)
    return fmpz_mat([list(map(int, row.split())) for row in matches])


def section(n, rank):
    path = HERE / f"native-bkz-{n}-r{rank}.json.gz"
    data = path.read_bytes()
    assert sha(data) == INPUT_HASHES[n, rank]
    source = json.loads(gzip.decompress(data))
    physical = []
    for a, b in zip(source["real"], source["imag"], strict=True):
        assert len(a) == len(b) == n // 2
        physical.extend((a + b, [-x for x in b] + a))
    assert len(physical) == rank
    columns = [j for j in range(n) if any(row[j] for row in physical)]
    rows = [[row[j] for j in columns] for row in physical]
    assert nmod_mat(rows, 65521).rank() == rank
    return rows, columns


def best_row(rows, powers, modulus):
    def grade(row):
        assert len(row) == len(powers)
        assert sum(int(v) * p for v, p in zip(row, powers)) % modulus == 0
        squared = sum(int(v)**2 for v in row)
        assert squared > 0
        return squared
    grades = [grade(row) for row in rows]
    q = min(grades)
    return q, list(map(int, rows[grades.index(q)]))


def apply(rows, transform, lo, hi):
    assert transform.nrows() == transform.ncols() == hi - lo
    assert abs(transform.det()) == 1
    new = (transform * fmpz_mat(rows[lo:hi])).tolist()
    rows[lo:hi] = new
    return new


def solver(cmd, input_bytes, timeout):
    # Bound elapsed time and poll resident memory. wait4 reports CPU for the
    # solver PID independently of the watchdog. On macOS ru_maxrss is bytes.
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
           "VECLIB_MAXIMUM_THREADS": "1"}
    with tempfile.TemporaryFile() as src, tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        src.write(input_bytes)
        src.seek(0)
        proc = subprocess.Popen(cmd, stdin=src, stdout=out, stderr=err, env=env)
        deadline = time.monotonic() + timeout
        reason = None
        while True:
            pid, status, use = os.wait4(proc.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic() >= deadline:
                reason = "timeout"
            else:
                rss = subprocess.run(["ps", "-o", "rss=", "-p", str(proc.pid)],
                                     capture_output=True).stdout.strip()
                if rss and int(rss) > 2 * 1024 * 1024:
                    reason = "rss-limit"
            if reason:
                proc.kill()
                _, status, use = os.wait4(proc.pid, 0)
                break
            time.sleep(min(0.5, max(0.01, deadline - time.monotonic())))
        proc.returncode = os.waitstatus_to_exitcode(status)
        out.seek(0)
        return out.read(), proc.returncode, use.ru_utime + use.ru_stime, reason


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rank", type=int, choices=(512, 1024))
    parser.add_argument("--section", type=int, choices=(256, 384),
                        help="real section rank; defaults to 384 / 256 respectively")
    parser.add_argument("--cache", type=Path, help="directory for the official input")
    parser.add_argument("--run", type=Path, help="run fplll and save live checkpoints to a new folder")
    parser.add_argument("--seconds", type=int, help="fresh total wall budget; defaults to the measured limit")
    args = parser.parse_args()
    if not __debug__:
        parser.error("verification requires Python assertions")
    n = args.rank
    rank = args.section or {512: 384, 1024: 256}[n]
    key = f"{n}-r{rank}"
    measured = json.loads((HERE / "native-bkz-results.json").read_text())["cases"][key]
    start = time.monotonic()
    P, all_powers, cap, _, hnf_hash = checked_input(n, args.cache)
    assert hnf_hash == measured["hnf_sha256"]
    rows, columns = section(n, rank)
    powers = [all_powers[j] for j in columns]
    best, word = best_row(rows, powers, P)
    assert best == measured["input_best_squared"]

    def expand(compressed):
        physical = [0] * n
        for j, value in zip(columns, compressed):
            physical[j] = int(value)
        return physical

    if args.run is None:
        transforms = json.loads(gzip.decompress((HERE / "native-bkz-transforms.json.gz").read_bytes()))[key]
        for i, stage in enumerate(measured["stages"]):
            if stage["status"] != "verified":
                continue
            raw = base64.b64decode(transforms[str(i)], validate=True)
            assert sha(raw) == stage["transform_sha256"]
            transform = unpack(gzip.decompress(raw))
            new = apply(rows, transform, *stage["bounds"])
            q, candidate = best_row(new, powers, P)
            assert q == stage["smallest_squared"]
            if q < best:
                best, word = q, candidate
        assert best == measured["best_squared"] and expand(word) == measured["best_word"]
        assert sha(pack(fmpz_mat(rows))) == measured["final_basis_sha256"]
        print(json.dumps(dict(rank=n, section=rank, verified_squared=best, qualifies=best <= cap,
                              replay_wall_seconds=time.monotonic()-start)))
        return

    binary = shutil.which("fplll")
    if binary is None:
        parser.error("fresh search requires fplll on PATH")
    args.run.mkdir(parents=True, exist_ok=False)
    stages = []
    budget_seconds = args.seconds if args.seconds is not None else measured["wall_budget_seconds"]
    # Follow the measured section windows, including the wider 1024 continuation.
    # A faster machine can finish a formerly timed-out window and change later rows.
    for i, planned in enumerate(measured["stages"]):
        if planned["status"].startswith("stopped-to-"):
            continue
        lo, hi = planned["bounds"]
        block = planned["block"]
        budget = budget_seconds - (time.monotonic()-start) - 4
        if budget <= 1:
            break
        timeout = min(budget, planned["wall_limit"])
        cmd = [binary, "-a", "bkz", "-b", str(block), "-bkzmaxloops", "1", "-of", "u"]
        stage_start = time.monotonic()
        raw, rc, cpu, reason = solver(cmd, pack(fmpz_mat(rows[lo:hi])), timeout)
        rec = dict(bounds=[lo, hi], block=block, wall_seconds=time.monotonic()-stage_start,
                   cpu_seconds=cpu, returncode=rc, status=reason or "backend-failure")
        if reason is None and rc in (0, 8):
            transform = unpack(raw)
            new = apply(rows, transform, lo, hi)
            q, candidate = best_row(new, powers, P)
            rec.update(status="verified", smallest_squared=q)
            (args.run / f"transform-{i:02d}.gz").write_bytes(gzip.compress(pack(transform), mtime=0))
            if q < best:
                best, word = q, candidate
        stages.append(rec)
        (args.run / "result.json").write_text(json.dumps(dict(
            rank=n, section=rank, best_squared=best, best_word=expand(word), stages=stages))+"\n")
    print(json.dumps(dict(rank=n, section=rank, best_squared=best, qualifies=best <= cap,
                          wall_seconds=time.monotonic()-start)))


if __name__ == "__main__":
    main()
