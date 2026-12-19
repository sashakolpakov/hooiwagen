#!/usr/bin/env python3
"""Count sequential registry requests offline for one report stream.

An overlapping start excludes the entire overlap chain from sequential groups,
including its first request. A start exactly at the previous finish is sequential.
"""
import argparse
from collections import Counter
import csv
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path


def seconds(value):
    try:
        number = Decimal(value)
    except InvalidOperation:
        number = None
    if number is None or not number.is_finite() or number < 0:
        raise ValueError('expected finite nonnegative seconds')
    return number


def intervals(source):
    rows = csv.reader(source, strict=True)
    if next(rows, None) != ['start_s', 'finish_s']:
        raise ValueError('expected CSV header start_s,finish_s')
    previous = None
    for row in rows:
        if len(row) != 2:
            raise ValueError(f'line {rows.line_num}: expected two columns')
        try:
            start, finish = map(seconds, row)
        except ValueError as exc:
            raise ValueError(f'line {rows.line_num}: {exc}') from exc
        if finish < start:
            raise ValueError(f'line {rows.line_num}: finish precedes start')
        if previous is not None and start < previous:
            raise ValueError(f'line {rows.line_num}: starts must be nondecreasing')
        previous = start
        yield start, finish
    if previous is None:
        raise ValueError('no requests')


def measure(source, idle_seconds):
    limit = seconds(idle_seconds)
    counts = Counter()
    size = overlaps = total = 0
    latest = None
    for start, finish in intervals(source):
        total += 1
        if latest is not None and start < latest:
            if size:
                # The previous request is the first member of this overlap chain.
                overlaps += 1
                if size > 1:
                    counts[size - 1] += 1
                size = 0
            overlaps += 1
            latest = max(latest, finish)
            continue
        if size and start - latest > limit:
            counts[size] += 1
            size = 0
        size += 1
        latest = finish
    if size:
        counts[size] += 1
    return dict(idle_seconds=str(limit), requests=total, overlapping_requests=overlaps,
                groups=sum(counts.values()), group_size_counts=dict(sorted(counts.items())),
                singletons=counts[1], groups_ge_4=sum(n for k, n in counts.items() if k >= 4),
                requests_in_groups_ge_4=sum(k * n for k, n in counts.items() if k >= 4))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stream', type=Path,
                        help='UTF-8 CSV with header start_s,finish_s and nonnegative decimal seconds '
                             'on one clock, sorted by start time')
    parser.add_argument('--idle-seconds', required=True,
                        help='maximum gap from finish to next start, inclusive')
    args = parser.parse_args()
    try:
        with args.stream.open(encoding='utf-8', newline='') as source:
            result = measure(source, args.idle_seconds)
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
