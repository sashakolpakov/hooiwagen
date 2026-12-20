#!/usr/bin/env python3
"""Time two generator report queries on private copies of a read-only Hall snapshot."""
import argparse
from contextlib import closing
import csv
from datetime import datetime, timezone
import io
import json
from pathlib import Path
import platform
import resource
import sqlite3
import subprocess
import sys

from hall_assessment import csv_report
from measure_summary import cpu_name, hashes
from profile_refresh import Timings


HERE = Path(__file__).resolve().parent
DATABASE = 'entries.sqlite3'
REPORT = 'GENERATOR-ONLY.csv'
INDEX = 'CREATE INDEX profile_event_entry ON submission_events(entry_id)'
COUNT = 'SELECT count(*) FROM generator_only_results'
SELECT = 'SELECT * FROM generator_standings ORDER BY rank DESC,hall'


def sample(store, indexed):
    expected = (store / REPORT).read_bytes()
    reader = csv.reader(io.StringIO(expected.decode('utf-8'), newline=''))
    if not next(reader, None):
        raise ValueError('missing generator CSV header')
    records = sum(1 for _ in reader)
    clock = Timings()
    with closing(sqlite3.connect(':memory:')) as db:
        with closing(sqlite3.connect((store / DATABASE).as_uri() + '?mode=ro', uri=True)) as source:
            source.backup(db)
        db.execute('PRAGMA temp_store=MEMORY')
        if indexed:
            with clock.stage('build_index'):
                db.execute(INDEX)
        with clock.stage('generator_csv'):
            report = csv_report(db, 'generator_standings', 'rank DESC,hall')
        with clock.stage('summary_count'):
            count, = db.execute(COUNT).fetchone()
        if report != expected or count != records:
            raise ValueError('generator CSV or summary count differs from published output')
        plans = {name: [row[3] for row in db.execute('EXPLAIN QUERY PLAN ' + query)]
                 for name, query in [('generator_csv', SELECT), ('summary_count', COUNT)]}
        return dict(rows=count, stages=clock.stages, plans=plans)


def compare(store, pairs):
    files = (DATABASE, REPORT)
    inputs = hashes(store, files)
    tools = hashes(HERE, ('profile_generator.py', 'profile_refresh.py', 'measure_summary.py', 'hall_assessment.py'))
    samples, plans = [], {}
    for i in range(pairs):
        order = ['published', 'indexed']
        if i % 2:
            order.reverse()
        for name in order:
            cmd = [sys.executable, '-B', str(Path(__file__).resolve()), '--store', str(store), '--probe', name]
            result = json.loads(subprocess.check_output(cmd))
            plan = result.pop('plans')
            if plans.setdefault(name, plan) != plan:
                raise ValueError('query plan changed between runs')
            samples.append(dict(pair=i+1, version=name, **result))
    if inputs != hashes(store, files) or tools != hashes(HERE, tools):
        raise ValueError('changed inputs or profiling code')
    return dict(inputs=inputs, tools_sha256=tools, samples=samples, plans=plans, index_sql=INDEX,
                parallel_processes=1, energy_j=None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--store', required=True, type=Path, help='directory with published database and generator CSV')
    parser.add_argument('--pairs', type=int, default=2)
    parser.add_argument('--probe', choices=['published', 'indexed'], help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.pairs < 2 or args.pairs % 2:
        parser.error('use a positive even number of pairs')
    store = args.store.resolve()
    if args.probe:
        result = sample(store, args.probe == 'indexed')
        usage = resource.getrusage(resource.RUSAGE_SELF)
        result.update(peak_rss_bytes=usage.ru_maxrss * (1 if sys.platform == 'darwin' else 1024),
                      minor_faults=usage.ru_minflt, major_faults=usage.ru_majflt)
        print(json.dumps(result))
        return
    start = datetime.now(timezone.utc).isoformat()
    result = compare(store, args.pairs)
    result.update(start_utc=start, machine=dict(os=platform.platform(), cpu=cpu_name(),
                  python=platform.python_version(), sqlite=sqlite3.sqlite_version, architecture=platform.machine()))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
