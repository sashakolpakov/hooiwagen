#!/usr/bin/env python3
"""Profile administrative registry refreshes in a disposable, trusted Git export."""
import argparse
from contextlib import ExitStack, contextmanager
from datetime import datetime, timezone
from functools import wraps
import hashlib
import importlib
import json
from pathlib import Path
import platform
import resource
import sqlite3
import subprocess
import sys
import tempfile
import time
from unittest.mock import patch

from measure_summary import cpu_name, hashes


HERE = Path(__file__).resolve().parent
# Coarse boundaries avoid a timer call per row or SQLite operation.
STAGES = {
    'registry': ('load_rows', 'pending_review', 'make_database', 'write_review_packages',
                 'report', 'standings_report'),
    'hall_assessment': ('add_assessment', 'csv_report', 'summary_report'),
    'credited_review': ('build',),
    'method_credit': ('classify_entries', 'method_candidates', 'write_method_credit'),
    'strict_campaign': ('add_strict_campaign',),
    'submission_comments': ('add_submission_comments',),
    'local_standings': ('add_local_standings',),
    'exact_length_ties': ('add_witnesses',),
    'reader_intake': ('add_reader_intake',),
    'alternate_inputs': ('write_alternates',),
}


class Timings:
    """Charge each interval to the innermost active stage."""
    def __init__(self):
        self.stages = {}
        self.stack = []

    @contextmanager
    def stage(self, name):
        bucket = self.stages.setdefault(name, dict(calls=0, cpu_s=0., elapsed_s=0.))
        bucket['calls'] += 1
        self.stack.append(bucket)
        cpu, wall = time.process_time(), time.perf_counter()
        try:
            yield
        finally:
            cpu, wall = time.process_time() - cpu, time.perf_counter() - wall
            self.stack.pop()
            bucket['cpu_s'] += cpu
            bucket['elapsed_s'] += wall
            if self.stack:
                self.stack[-1]['cpu_s'] -= cpu
                self.stack[-1]['elapsed_s'] -= wall

    def wrap(self, name, function):
        @wraps(function)
        def timed(*args, **kwargs):
            with self.stage(name):
                return function(*args, **kwargs)
        return timed


def refresh(home, registry):
    timings = Timings()
    with ExitStack() as stack:
        for module_name, functions in STAGES.items():
            module = importlib.import_module(module_name)
            for name in functions:
                func = timings.wrap(f'{module_name}.{name}', getattr(module, name))
                stack.enter_context(patch.object(module, name, func))
        with timings.stage('registry.refresh'):
            rows, _ = registry.refresh(home)
    return dict(rows=len(rows), stages=timings.stages)


def receipts(home, registry, stored_first):
    """Separate diagnostic. Hashing stored bytes alone cannot validate a receipt."""
    rows = registry.load_rows(home / registry.LEDGER)
    keys = sorted({o['source_sha'] for row in rows for o in row['observations']})
    paths = [(key, home / 'evidence' / (key + '.gz')) for key in keys]
    timings = Timings()
    order = ['full_checksum', 'stored_digest']
    if stored_first:
        order.reverse()
    for mode in order:
        with timings.stage(mode):
            for expected, path in paths:
                if mode == 'full_checksum':
                    if registry.digest(registry.wire_bytes(path)) != expected:
                        raise ValueError(f'archived evidence checksum mismatch: {expected}')
                else:
                    registry.digest(path.read_bytes())
    return dict(receipts=len(paths), order=order, stages=timings.stages)


def probe():
    # Only the controller supplies the temporary export. Use its pinned modules.
    home = Path(sys.argv[1])
    sys.path.insert(0, str(home))
    import registry
    if registry.HOME != home.resolve():
        raise ValueError('registry imported from outside the export')
    if sys.argv[2] == 'refresh':
        result = refresh(home, registry)
    else:
        result = receipts(home, registry, sys.argv[2] == 'stored-first')
    usage = resource.getrusage(resource.RUSAGE_SELF)
    result.update(cpu_s=sum(s['cpu_s'] for s in result['stages'].values()),
                  elapsed_s=sum(s['elapsed_s'] for s in result['stages'].values()),
                  peak_rss_bytes=usage.ru_maxrss * (1 if sys.platform == 'darwin' else 1024),
                  minor_faults=usage.ru_minflt, major_faults=usage.ru_majflt)
    print(json.dumps(result))


def run_probe(home, mode):
    cmd = [sys.executable, '-B', '-c', 'from profile_refresh import probe; probe()', str(home), mode]
    return json.loads(subprocess.check_output(cmd, cwd=HERE))


def snapshot(home):
    # Every generated report, database and event log, together with the catalog
    # and other top-level inputs. Include the full set of packaged filenames.
    paths = [p for p in home.iterdir() if p.is_file()]
    paths.extend(p for p in (home / 'ready').rglob('*') if p.is_file())
    return hashes(home, sorted(str(p.relative_to(home)) for p in paths))


def check_snapshot(home, expected):
    current = snapshot(home)
    changed = sorted(k for k in expected.keys() | current.keys() if expected.get(k) != current.get(k))
    if changed:
        raise ValueError(f'Refresh changed the frozen snapshot: {", ".join(changed)}')


def git(*args):
    return subprocess.check_output(['git', *args], cwd=HERE, text=True).strip()


def profile(revision, runs):
    commit = git('rev-parse', '--verify', '--end-of-options', revision + '^{commit}')
    tree = git('rev-parse', commit + ':' + git('rev-parse', '--show-prefix').rstrip('/'))
    tools = hashes(HERE, ['profile_refresh.py', 'measure_summary.py'])
    samples = []
    with tempfile.TemporaryDirectory(prefix='registry-profile-') as folder:
        home = Path(folder).resolve()
        root = git('rev-parse', '--show-toplevel')
        with subprocess.Popen(['git', 'archive', tree], cwd=root, stdout=subprocess.PIPE) as export:
            with export.stdout:
                subprocess.run(['tar', '-xf', '-', '-C', str(home)], stdin=export.stdout, check=True)
        if export.returncode:
            raise RuntimeError('Git export failed')
        expected = snapshot(home)
        for i in range(runs):
            sample = run_probe(home, 'refresh')
            check_snapshot(home, expected)
            checks = run_probe(home, 'stored-first' if i % 2 else 'full-first')
            samples.append(dict(refresh=sample, receipt_checks=checks))
    if tools != hashes(HERE, tools):
        raise ValueError('Profiling code changed during measurement')
    return dict(revision=commit, tree=tree, samples=samples, parallel_processes=1, energy_j=None,
                tools_sha256=tools, checked_files=len(expected),
                snapshot_sha256=hashlib.sha256(json.dumps(expected, sort_keys=True).encode()).hexdigest(),
                databases={k: v for k, v in expected.items() if k.endswith('.sqlite3')})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--revision', required=True, help='trusted commit containing code and published reports')
    parser.add_argument('--runs', type=int, default=2, help='positive even count to balance receipt check order')
    args = parser.parse_args()
    if args.runs < 2 or args.runs % 2:
        parser.error('use a positive even number of runs')
    start = datetime.now(timezone.utc).isoformat()
    result = profile(args.revision, args.runs)
    result.update(start_utc=start, machine=dict(os=platform.platform(), cpu=cpu_name(),
                  python=platform.python_version(), sqlite=sqlite3.sqlite_version, architecture=platform.machine()))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
