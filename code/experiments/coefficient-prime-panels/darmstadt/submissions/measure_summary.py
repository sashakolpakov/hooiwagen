#!/usr/bin/env python3
"""Compare registry reporting costs against one read-only store."""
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
    return run_child(folder / 'registry.py', ['--store', str(store), 'summary', *flags])


def run_child(script, arguments):
    args = [sys.executable, '-B', str(script), *arguments]
    # wait4 gives per-child peak RSS. RUSAGE_CHILDREN would carry previous peaks forward.
    with tempfile.TemporaryFile() as output:
        actions = [(os.POSIX_SPAWN_DUP2, output.fileno(), 1)]
        start = time.perf_counter()
        pid = os.posix_spawn(sys.executable, args, os.environ, file_actions=actions)
        _, status, usage = os.wait4(pid, 0)
        elapsed = time.perf_counter() - start
        if status:
            raise SystemExit(f'{script} exited with {os.waitstatus_to_exitcode(status)}')
        output.seek(0)
        report = output.read()
    return report, dict(cpu_s=usage.ru_utime + usage.ru_stime, elapsed_s=elapsed,
                        minor_faults=usage.ru_minflt, major_faults=usage.ru_majflt,
                        peak_rss_bytes=usage.ru_maxrss * (1 if sys.platform == 'darwin' else 1024))


def run_batch(folder, store, flags, count, reuse):
    if reuse:
        output, usage = run_child(folder / '_summary_batch.py', [str(count), str(store), *flags])
        data, separator, metadata = output.rpartition(b'\0')
        requests = json.loads(metadata) if separator else []
        if len(requests) != count or requests[-1]['end_byte'] != len(data):
            raise ValueError('Incomplete batch output')
        reports = []
        offset = 0
        for request in requests:
            end = request.pop('end_byte')
            reports.append(data[offset:end])
            offset = end
        children = [dict(**usage, requests=requests)]
    else:
        reports, children = zip(*(run_once(folder, store, flags) for _ in range(count)))

    # Normalize additive costs per report. A group's peak is the largest child peak.
    costs = {key: max(child[key] for child in children) if key == 'peak_rss_bytes'
             else sum(child[key] for child in children) / count for key in METRICS}
    return reports, dict(**costs, children=children)


def compare(baseline, candidate, store, pairs, flags, *, compare_mmap=False, batch_size=None):
    folders = {'baseline': baseline, 'candidate': candidate}
    commands = {'baseline': flags, 'candidate': flags + (['--mmap'] if compare_mmap else [])}
    files = ['registry.py', 'registry_summary.py']
    if batch_size is not None:
        if batch_size < 2 or baseline != candidate or compare_mmap:
            raise ValueError('Startup comparison needs at least two requests on the same code and flags')
        files.extend(['verification.py', '_summary_batch.py', 'measure_summary.py'])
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
            if batch_size is None:
                report, usage = run_once(folders[name], store, commands[name])
                reports = [report]
            else:
                reports, usage = run_batch(folders[name], store, commands[name], batch_size, name == 'candidate')
            for index, report in enumerate(reports, 1):
                if expected is None:
                    expected = report
                if not report or report != expected:
                    raise ValueError(f'Empty or different report in pair {i + 1} ({name}, request {index})')
            samples.append(dict(pair=i + 1, version=name, **usage))
    if inputs != hashes(store, DATABASES):
        raise ValueError('The database snapshot changed during measurement')
    for name, folder in folders.items():
        if sources[name] != hashes(folder, files):
            raise ValueError(f'Report code changed during measurement ({name})')
    medians = {name: {key: median(s[key] for s in samples if s['version'] == name)
                      for key in METRICS} for name in folders}
    result = dict(start_utc=started, commands={k: ['summary', *v] for k, v in commands.items()}, samples=samples,
                  medians=medians, identical_report_sha256=hashlib.sha256(expected).hexdigest(),
                  databases=inputs, source_sha256=sources, parallel_processes=1, energy_j=None)
    if batch_size:
        batches = [s['children'][0]['requests'] for s in samples if s['version'] == 'candidate']
        startup = median(batch[0]['dispatch_cpu_s'] for batch in batches)
        fresh = medians['baseline']['cpu_s']
        result['startup'] = dict(reports_per_arm_per_pair=batch_size,
                                 processes_per_arm_per_pair=dict(baseline=batch_size, candidate=1),
                                 first_dispatch_cpu_s=startup,
                                 repeat_dispatch_cpu_s=median(r['dispatch_cpu_s'] for b in batches for r in b[1:]),
                                 fraction_of_fresh_cpu=startup / fresh if fresh else None,
                                 cpu_hours_saved_per_1000=(fresh - medians['candidate']['cpu_s']) / 3.6)
    return result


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
    mode.add_argument('--compare-startup', type=int, metavar='N',
                      help='compare N fresh summary commands with N requests in one interpreter (N >= 2)')
    parser.add_argument('--store', type=Path, default=HERE, help='one fixed registry snapshot')
    parser.add_argument('--pairs', type=int, default=4, help='positive even number of paired runs')
    parser.add_argument('--gains', action='store_true')
    parser.add_argument('--theory', action='store_true')
    args = parser.parse_args()
    if sys.platform not in ('darwin', 'linux') or not hasattr(os, 'posix_spawn'):
        parser.error('per-process measurements require macOS or Linux with posix_spawn')
    if args.pairs < 2 or args.pairs % 2:
        parser.error('use an even number of pairs so each version goes first equally often')
    if args.compare_startup is not None and args.compare_startup < 2:
        parser.error('use at least two requests for --compare-startup')
    flags = [flag for flag in ('--gains', '--theory') if getattr(args, flag[2:])]
    baseline = args.baseline.resolve() if args.baseline else HERE
    result = compare(baseline, HERE, args.store.resolve(), args.pairs, flags,
                     compare_mmap=args.compare_mmap, batch_size=args.compare_startup)
    result['machine'] = dict(os=platform.platform(), cpu=cpu_name(), python=platform.python_version(),
                             sqlite=sqlite3.sqlite_version, architecture=platform.machine())
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
