#!/usr/bin/env python3
"""Compare two trusted registry reporting checkouts against one read-only store."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import sqlite3
from statistics import median
import subprocess
import sys
import tempfile
import time


HERE = Path(__file__).resolve().parent
DATABASES = ('entries.sqlite3', 'certified-minima.sqlite3')
METRICS = ('cpu_s', 'elapsed_s', 'peak_rss_bytes', 'minor_faults', 'major_faults')


def hashes(folder, names):
    result = {}
    for name in names:
        digest = hashlib.sha256()
        with (folder / name).open('rb') as source:
            for block in iter(lambda: source.read(1024 * 1024), b''):
                digest.update(block)
        result[name] = digest.hexdigest()
    return result


def run_once(folder, store, flags):
    args = [sys.executable, '-B', str(folder / 'registry.py'), '--store', str(store), 'summary', *flags]
    # wait4 gives per-child peak RSS. RUSAGE_CHILDREN would carry previous peaks forward.
    with tempfile.TemporaryFile() as output:
        actions = [(os.POSIX_SPAWN_DUP2, output.fileno(), 1)]
        start = time.perf_counter()
        pid = os.posix_spawn(sys.executable, args, os.environ, file_actions=actions)
        _, status, usage = os.wait4(pid, 0)
        elapsed = time.perf_counter() - start
        if status:
            raise SystemExit(f'{folder}/registry.py exited with {os.waitstatus_to_exitcode(status)}')
        output.seek(0)
        report = output.read()
    return report, dict(cpu_s=usage.ru_utime + usage.ru_stime, elapsed_s=elapsed,
                        minor_faults=usage.ru_minflt, major_faults=usage.ru_majflt,
                        peak_rss_bytes=usage.ru_maxrss * (1 if sys.platform == 'darwin' else 1024))


def compare(baseline, candidate, store, pairs, flags, *, compare_mmap=False):
    folders = {'baseline': baseline, 'candidate': candidate}
    commands = {'baseline': flags, 'candidate': flags + (['--mmap'] if compare_mmap else [])}
    files = ['registry.py', 'registry_summary.py']
    if '--gains' in flags:
        files.append('benchmark_gains.py')
    if '--theory' in flags:
        files.append('registry_theory.py')
    sources = {name: hashes(folder, files) for name, folder in folders.items()}
    inputs = hashes(store, DATABASES)
    started = datetime.now(timezone.utc).isoformat()
    samples = []
    expected = None
    for i in range(pairs):
        order = list(folders) if i % 2 == 0 else list(reversed(folders))
        for name in order:
            report, usage = run_once(folders[name], store, commands[name])
            if expected is None:
                expected = report
            if not report or report != expected:
                raise ValueError(f'Empty or different report in pair {i + 1} ({name})')
            samples.append(dict(pair=i + 1, version=name, **usage))
    if inputs != hashes(store, DATABASES):
        raise ValueError('The database snapshot changed during measurement')
    for name, folder in folders.items():
        if sources[name] != hashes(folder, files):
            raise ValueError(f'Report code changed during measurement ({name})')
    medians = {name: {key: median(s[key] for s in samples if s['version'] == name)
                      for key in METRICS} for name in folders}
    return dict(start_utc=started, commands={k: ['summary', *v] for k, v in commands.items()}, samples=samples,
                medians=medians, identical_report_sha256=hashlib.sha256(expected).hexdigest(),
                databases=inputs, source_sha256=sources, parallel_processes=1, energy_j=None)


def cpu_name():
    if sys.platform == 'darwin':
        return subprocess.check_output(['sysctl', '-n', 'machdep.cpu.brand_string'], text=True).strip()
    info = Path('/proc/cpuinfo')
    if info.exists():
        for line in info.read_text().splitlines():
            if line.startswith('model name'):
                return line.partition(':')[2].strip()
    return platform.machine()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--baseline', type=Path, help='trusted prior submissions directory')
    mode.add_argument('--compare-mmap', action='store_true', help='compare this version with and without --mmap')
    parser.add_argument('--store', type=Path, default=HERE, help='one fixed registry snapshot')
    parser.add_argument('--pairs', type=int, default=4, help='positive even number of paired runs')
    parser.add_argument('--gains', action='store_true')
    parser.add_argument('--theory', action='store_true')
    args = parser.parse_args()
    if sys.platform not in ('darwin', 'linux') or not hasattr(os, 'posix_spawn'):
        parser.error('per-process measurements require macOS or Linux with posix_spawn')
    if args.pairs < 2 or args.pairs % 2:
        parser.error('use an even number of pairs so each version goes first equally often')
    flags = [flag for flag in ('--gains', '--theory') if getattr(args, flag[2:])]
    baseline = HERE if args.compare_mmap else args.baseline.resolve()
    result = compare(baseline, HERE, args.store.resolve(), args.pairs, flags, compare_mmap=args.compare_mmap)
    result['machine'] = dict(os=platform.platform(), cpu=cpu_name(), python=platform.python_version(),
                             sqlite=sqlite3.sqlite_version, architecture=platform.machine())
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
