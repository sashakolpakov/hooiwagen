"""Verify registered generator specimens. An optional refresh fetches their original bytes."""
import argparse
from contextlib import closing
import csv
from datetime import datetime, timezone
from io import StringIO
from pathlib import Path
import sqlite3
import sys
from urllib.parse import urlencode
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE))

from registry import atomic, entry_id, exclusive
from verification import Basis, digest, parse_vector, wire_bytes

GENERATOR = 'https://www.latticechallenge.org/ideallattice-challenge/generator.php'
INPUTS = {4: (8, range(4)), 16: (32, range(4)), 32: (64, range(4)),
          40: (41, range(1)), 42: (43, range(1))}
FIELDS = ('rank', 'idx', 'seed', 'hnf_sha256', 'source_url', 'observed_utc')
RECEIPT = HERE / 'generated-inputs.csv'


def sample(index, seed):
    # The official generating form calls its cyclotomic-index field "dimension".
    data = urlencode({'dimension': index, 'seed': seed, 'sent': 'true'}).encode()
    with urlopen(Request(GENERATOR, data=data), timeout=30) as response:
        if (response.status != 200 or response.geturl() != GENERATOR
                or response.headers.get_content_type() != 'text/plain'):
            raise ValueError('Unexpected response from the generator')
        return response.read()


def verify_vectors(db, basis):
    records = db.execute('SELECT * FROM entries WHERE hnf_sha=?', (basis.sha,))
    count = 0
    for r in records:
        raw = (BASE / r['vector_file']).read_bytes()
        q, leading = basis.verify(parse_vector(raw.decode()), r['q'])
        if (str(leading) != r['first_hnf_coefficient'] or digest(raw) != r['vector_sha']
                or entry_id(basis.sha, digest(raw)) != r['id']):
            raise ValueError(f"Signed entry identity mismatch for {r['id']}")
        count += 1
    if not count:
        raise ValueError('No archived signed vector on this input')
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument('--refresh', action='store_true', help='refresh all samples, preserving review scopes')
    action.add_argument('--verify-online', nargs=2, type=int, metavar=('INDEX', 'SEED'),
                        action='append', default=[],
                        help='authenticate a registered input for Hall review (repeatable)')
    args = parser.parse_args()
    selected = {tuple(pair) for pair in args.verify_online}
    previous = []
    fields = FIELDS
    original = RECEIPT.read_bytes() if RECEIPT.is_file() else None
    if original is not None:
        with StringIO(original.decode('utf-8'), newline='') as stream:
            reader = csv.DictReader(stream)
            fields = tuple(reader.fieldnames or ())
            if fields not in (FIELDS, (*FIELDS, 'hall_scope')):
                raise ValueError('Unexpected receipt columns')
            previous = list(reader)
    if previous:
        expected = [tuple(int(row[key]) for key in ('rank', 'idx', 'seed')) for row in previous]
    elif args.refresh:
        expected = [(rank, index, seed) for rank, (index, seeds) in INPUTS.items() for seed in seeds]
    else:
        raise ValueError('Generator sample receipts are missing')
    if selected:
        if 'hall_scope' not in fields:
            raise ValueError('Online review requires scoped generator receipts')
        keys = [(index,seed) for _,index,seed in expected]
        if any(keys.count(key) != 1 for key in selected):
            raise ValueError('Each requested index and seed must have exactly one receipt')

    result = []
    words = 0
    with closing(sqlite3.connect((BASE / 'entries.sqlite3').as_uri()+'?mode=ro', uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute('BEGIN')
        for ordinal, (rank, index, seed) in enumerate(expected):
            inp = db.execute('SELECT * FROM inputs WHERE idx=? AND seed=?', (index,seed)).fetchone()
            if inp is None:
                raise ValueError(f'Missing registered index {index}, seed {seed}')
            raw = wire_bytes(BASE / inp['fixture'])
            basis = Basis.read(raw)
            if (basis.rank,basis.index,basis.seed,basis.sha) != (rank,index,seed,inp['hnf_sha']):
                raise ValueError('Organizer fixture disagrees with registry identity')
            if previous:
                old = previous[ordinal]
                if old['hnf_sha256'] != basis.sha or old['source_url'] != GENERATOR:
                    raise ValueError(f'Unmatched generator receipt for index {index}, seed {seed}')
            chosen = (index, seed) in selected
            if args.refresh or chosen:
                live = sample(index,seed)
                if live != raw:
                    raise ValueError(f'Organizer bytes changed for index {index}, seed {seed}')
                observed = datetime.now(timezone.utc).isoformat(timespec='seconds')
            else:
                observed = previous[ordinal]['observed_utc']
                stamp = datetime.fromisoformat(observed)
                if stamp.tzinfo is None or stamp.utcoffset().total_seconds():
                    raise ValueError('Receipt timestamp must be UTC')
            row = dict(rank=str(rank),idx=str(index),seed=str(seed),hnf_sha256=basis.sha,
                       source_url=GENERATOR,observed_utc=observed)
            if 'hall_scope' in fields:
                row['hall_scope'] = previous[ordinal]['hall_scope']
                if row['hall_scope'] not in ('archive', 'online_verified'):
                    raise ValueError(f"Unknown Hall scope for index {index}, seed {seed}")
                if chosen:
                    row['hall_scope'] = 'online_verified'
            result.append(row)
            words += verify_vectors(db,basis)
    if args.refresh or selected:
        buf = StringIO(newline='')
        writer = csv.DictWriter(buf, fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(result)
        with exclusive(BASE):
            if (RECEIPT.read_bytes() if RECEIPT.is_file() else None) != original:
                raise ValueError('Generator receipts changed during verification. Repeat the check.')
            atomic(RECEIPT,buf.getvalue().encode())
    elif previous != result:
        raise ValueError('Receipt differs from the registered generator inputs')
    print(f'Checked {len(result)} generator inputs across {len({row["rank"] for row in result})} dimensions and {words} signed records.')


if __name__ == '__main__':
    main()
