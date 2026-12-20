"""Compare no-return search bands with signed words and certified minima."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sqlite3


def audit(store):
    hall = (store/'entries.sqlite3').resolve().as_uri() + '?mode=ro'
    minima = (store/'certified-minima.sqlite3').resolve().as_uri() + '?mode=ro'
    cases = []
    with sqlite3.connect(hall, uri=True) as entries, sqlite3.connect(minima, uri=True) as proofs:
        jobs = entries.execute("""
            SELECT run,timing_member,timing_sha FROM benchmark_trials
            WHERE outcome='no signed return in bounded search'
              AND batch GLOB 'hooiwagen-stock-free/*'
            ORDER BY rank,idx,seed,timing_member
        """)
        for date, member, digest in jobs:
            path = store/'benchmark-runs'/date/member
            raw = path.read_bytes()
            if sha256(raw).hexdigest() != digest:
                raise ValueError(f'Changed receipt {member}')
            attempt = json.loads(raw)
            input_id = attempt['hnf_sha']
            low, high = attempt['band']
            floor = proofs.execute('SELECT minimum_q FROM minima WHERE hnf_sha=?',
                                   (input_id,)).fetchone()
            minimum = int(floor[0]) if floor else None
            in_band = [
                (int(q), filename)
                for q, filename in entries.execute(
                    'SELECT q,vector_file FROM entries WHERE hnf_sha=?', (input_id,))
                if low <= int(q) <= high
            ]
            outcomes = Counter(
                'completed pruned profile' if a['native_status'] == 0 else a['native_summary']
                for a in attempt['attempts']
            )
            state = 'open by this audit'
            if minimum is not None and minimum > high:
                state = 'certified empty band'
            elif in_band:
                state = 'known in-band witness'
            first = min(in_band, default=None)
            cases.append(dict(receipt=str(path.relative_to(store)), rank=attempt['rank'],
                              index=attempt['index'], seed=attempt['seed'], band=[low, high],
                              minimum_q=minimum, status=state, signed_records=len(in_band),
                              shortest_record=first, profile_outcomes=dict(outcomes)))
    totals = Counter(case['status'] for case in cases)
    profiles = Counter()
    for case in cases:
        profiles.update(case['profile_outcomes'])
    return dict(case_counts=dict(totals), profile_counts=dict(profiles), cases=cases)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--store', type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    rendered = json.dumps(audit(args.store.resolve()), indent=2) + '\n'
    if args.output:
        args.output.write_text(rendered)
    else:
        print(rendered, end='')
