"""Run a resumable Hooiwagen sweep over a JSON manifest of organizer HNFs."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from fcntl import LOCK_EX, LOCK_NB, flock
from hashlib import sha256
import gzip
import json
from pathlib import Path
import subprocess
import sys
import time
from zipfile import ZipFile

from benchmark import HERE, cpu_time, sources


def write_json(path, record):
    scratch = path.with_suffix(".tmp")
    scratch.write_text(json.dumps(record, indent=2) + "\n")
    scratch.replace(path)


def file_sha(path):
    return sha256(path.read_bytes()).hexdigest()


def materialize(rows, archive_dir, output):
    output.mkdir(exist_ok=True)
    archives = {}
    for row in rows:
        archive = archive_dir / Path(row["archive"]).name
        if archive not in archives:
            archives[archive] = file_sha(archive)
        if archives[archive] != row["archive_sha256"]:
            raise ValueError(f"Archive SHA mismatch: {archive.name}")
        fixture = output / f'{row["sha256"]}.hnf.gz'
        if not fixture.exists():
            with ZipFile(archive) as source:
                raw = source.read(row["member"])
            if sha256(raw).hexdigest() != row["sha256"]:
                raise ValueError(f"HNF SHA mismatch: {row['member']}")
            staging = fixture.with_suffix(".tmp")
            staging.write_bytes(gzip.compress(raw, compresslevel=5, mtime=0))
            staging.replace(fixture)
        row["fixture"] = str(fixture)


def build_workers(out, compiler, wide_rows=False, wide_search=False, gmp_rows=False):
    programs, source_hashes = sources(wide_rows, wide_search, gmp_rows)
    out.mkdir(exist_ok=True)
    receipt = out / "build.json"
    if receipt.exists():
        saved = json.loads(receipt.read_bytes())
        if saved["source_sha256"] != source_hashes:
            raise ValueError("Sources differ from saved build receipt")
        if saved["binary_sha256"] != {name: file_sha(out / name) for name in programs}:
            raise ValueError("Workers differ from saved build receipt")
        return
    cpu, wall = cpu_time(), time.monotonic()
    for name, source in programs.items():
        command = [compiler, "-O3", "-std=c++17"]
        import sys as _sys
        if _sys.platform == "darwin":
            command += ["-I/opt/homebrew/include", "-L/opt/homebrew/lib"]
        command += [str(source), "-o", str(out / name), "-lgmpxx", "-lgmp"]
        subprocess.run(command, check=True)
    write_json(receipt, dict(source_sha256=source_hashes,
                             binary_sha256={name: file_sha(out / name) for name in programs},
                             cpu=cpu_time()-cpu, wall=time.monotonic()-wall))


def run_fixture(row, args):
    rank, index, seed = (row[field] for field in ("rank", "index", "seed"))
    key = f"{rank}-{index}-{seed}"
    support = row.get("support", rank if rank <= 320 else max(280, 2 * (7 * rank // 20)))
    if type(support) is not int or not 2 <= support <= rank:
        raise ValueError(f"Invalid physical support for {key}")
    out = args.output / key
    result = out / "result.json"
    if not result.exists():
        if out.exists():
            out.rename(args.output / f"{key}-interrupted-{time.time_ns()}")
        fixture = args.manifest.parent / row["fixture"]
        command = [sys.executable, "-B", str(HERE / "benchmark.py"),
                   str(fixture), str(out), "--hall", "both", "--expect-sha256", row["sha256"],
                   "--workers", str(args.output / "workers"), "--support", str(support),
                   "--seconds", str(args.seconds), "--nodes", str(args.nodes), "--tours", str(args.tours),
                   "--widths", *map(str, args.widths)]
        if args.wide_rows:
            command.append("--wide-rows")
        if args.gmp_rows:
            command.append("--gmp-rows")
        if args.wide_search:
            command.append("--wide-search")
        if args.shared_search:
            command.append("--shared-search")
        if args.live_prime_phase:
            command.append("--live-prime-phase")
        if args.window_order == "spread":
            command.extend(("--window-order", "spread"))
        flags = {"svp_cap": "--svp-q-max", "approx_cap": "--approx-q-max", "metric": "--metric"}
        for field, flag in flags.items():
            if field in row:
                command.extend((flag, str(row[field])))
        if args.progress:
            command.append("--progress")
        with (args.output / f"{key}.log").open("a") as log:
            process = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        if not result.exists():
            return dict(key=key, input_sha256=row["sha256"], support=support,
                        outcome="worker exited without a receipt", exit_code=process.returncode)
    receipt = json.loads(result.read_bytes())
    if receipt["input_sha256"] != row["sha256"] or receipt["support"] != support:
        raise ValueError(f"Saved receipt does not match manifest: {key}")
    halls = {}
    for label, arm in receipt.get("halls", {}).items():
        word = arm["qualifier"]
        halls[label] = dict(outcome=arm["outcome"], stages=len(arm["stages"]),
                            q=word["q"] if word else None, cpu=arm["total_cpu"], wall=arm["total_wall"])
    record = dict(key=key, input_sha256=row["sha256"], support=support, outcome=receipt["outcome"],
                  preparation_stages=len(receipt["preparation"]), preparation_cpu=receipt.get("preparation_cpu"),
                  result_sha256=file_sha(result), halls=halls, cpu=receipt["total_cpu"], wall=receipt["total_wall"])
    if "shared_search" in receipt:
        shared = receipt["shared_search"]
        record["shared_search"] = dict(stages=len(shared["stages"]),
                                       cpu=shared["total_cpu"], wall=shared["total_wall"])
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--archive-dir", type=Path, help="Read verified listed HNFs from original ZIPs")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--seconds", type=float, default=360)
    parser.add_argument("--nodes", type=int, default=800000)
    parser.add_argument("--tours", type=int, default=2)
    parser.add_argument("--widths", type=int, nargs="+", default=[30, 42, 54, 66, 78])
    parser.add_argument("--compiler", default="c++")
    parser.add_argument("--wide-rows", action="store_true", help="Use the signed 128-bit preparer")
    parser.add_argument("--wide-search", action="store_true", help="Use the signed 128-bit observer")
    parser.add_argument("--gmp-rows", action="store_true", help="Use GMP arbitrary-precision integers in preparation")
    parser.add_argument("--shared-search", action="store_true", help="Observe both halls in one wide search")
    parser.add_argument("--live-prime-phase", action="store_true",
                        help="Grade observed phases on conductors with exactly one odd prime factor")
    parser.add_argument("--window-order", choices=("ascending", "spread"), default="ascending",
                        help="Search the head and tail before bisecting gaps between windows")
    parser.add_argument("--progress", action="store_true", help="Report completed stages in each fixture log")
    args = parser.parse_args()
    if min(args.jobs, args.nodes, args.tours, args.seconds, min(args.widths)-1) <= 0:
        parser.error("Use positive limits and widths of at least two")
    if args.limit is not None and args.limit < 1:
        parser.error("Select at least one fixture")
    if args.shared_search and not args.wide_search:
        parser.error("Shared search requires --wide-search")
    if args.live_prime_phase and not args.wide_search:
        parser.error("Live prime phase pricing requires --wide-search")
    if args.window_order == "spread" and not args.wide_search:
        parser.error("Spread window order requires --wide-search")
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    lock = (args.output / "campaign.lock").open("a")
    flock(lock, LOCK_EX | LOCK_NB)
    manifest = json.loads(args.manifest.read_bytes())
    keys = {(row["rank"], row["index"], row["seed"]) for row in manifest}
    if len(keys) != len(manifest):
        raise ValueError("Manifest contains a duplicate fixture")
    configuration = dict(manifest_sha256=file_sha(args.manifest), seconds=args.seconds, nodes=args.nodes,
                         tours=args.tours, widths=args.widths, compiler=args.compiler,
                         script_sha256=file_sha(HERE / "benchmark.py"))
    if args.wide_rows:
        configuration["wide_rows"] = True
    if args.gmp_rows:
        configuration["gmp_rows"] = True
    if args.wide_search:
        configuration["wide_search"] = True
    if args.shared_search:
        configuration["shared_search"] = True
    if args.live_prime_phase:
        configuration["live_prime_phase"] = True
    if args.window_order == "spread":
        configuration["window_order"] = "spread"
    path = args.output / "configuration.json"
    if path.exists() and json.loads(path.read_bytes()) != configuration:
        raise ValueError("A changed configuration requires a separate output directory")
    write_json(path, configuration)
    build_workers(args.output / "workers", args.compiler, args.wide_rows, args.wide_search, args.gmp_rows)
    selected = manifest[:args.limit]
    if args.archive_dir is not None:
        materialize(selected, args.archive_dir, args.output / "inputs")
    print(json.dumps(dict(queued=len(selected), manifest=len(manifest), jobs=args.jobs)), flush=True)
    summary = args.output / "summary.json"
    saved = {row["key"]: row for row in json.loads(summary.read_bytes())} if summary.exists() else {}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [pool.submit(run_fixture, row, args) for row in selected]
        for task in as_completed(tasks):
            record = task.result()
            saved[record["key"]] = record
            write_json(summary, [saved[key] for key in sorted(saved)])
            print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main()
