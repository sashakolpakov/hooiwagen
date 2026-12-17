"""Verify signed records with shorter exact length and the same displayed hall score."""
import csv
import io
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

from credited_review import MissingProvenance, verified_observation
from hall_assessment import display
from registry import HOME, atomic, audit, load_rows, vecfile


FIELDS = ('hall','rank','idx','seed','entry_id','q','display','public_q','public_display',
          'exact_q_improvement','q_reduction_needed_for_lower_display','leader','leader_url',
          'donor_credit','current_donor_urls','donor_vector_sha256','operation','attribution',
          'receipt_sha256','vector_file','snapshot_sha256','captured')


def verified_witnesses(home, db, entries):
    history = list(db.execute('SELECT * FROM organizer_postings'))
    live = list(db.execute('SELECT p.* FROM organizer_postings p JOIN active_captures USING(hall,snapshot_sha)'))
    leaders = {}
    for p in sorted(live, key=lambda p: (int(p['q']), p['position'])):
        leaders.setdefault((p['hall'],p['rank']),p)
    for r in db.execute("""
            SELECT r.entry_id,r.hall,r.source_group,c.source_sha,c.source_receipt
            FROM routed_entries r JOIN method_credit c USING(entry_id)
            WHERE r.source_group='public_derived' OR
                  (r.source_group='project' AND c.classification='hooiwagen_method')
            ORDER BY r.entry_id,r.source_group"""):
        row = entries[r['entry_id']]
        hall, n = r['hall'], row['rank']
        leader = leaders.get((hall,n))
        q = int(row['q'])
        if leader is None or q >= int(leader['q']) or display(q) != leader['score']:
            continue
        if leader['matched_entry_id'] is None:
            print(f'Pending {hall} rank {n}: official leader HNF is unavailable', file=sys.stderr)
            continue
        audit(home, [entries[leader['matched_entry_id']]])
        donors = []
        if r['source_group'] == 'public_derived':
            try:
                obs, donors = verified_observation(home, row, entries, history, live)
            except MissingProvenance as exc:
                print(f'Pending {hall} rank {n}: {exc}', file=sys.stderr)
                continue
        else:
            audit(home, [row])
            obs = next(o for o in row['observations']
                       if o['source_sha']==r['source_sha'] and o['source']==r['source_receipt'])
        public_q, score = int(leader['q']), display(q)
        if display(public_q) != score:
            raise ValueError(f'Inconsistent exact-length tie on {hall} rank {n}')
        # q and its differences use decimal strings to preserve unbounded integers in SQLite.
        yield (hall,n,row['index'],row['seed'],row['id'],str(q),score,str(public_q),leader['score'],
               str(public_q-q),str(q-score*(score-1)),leader['entrant'],leader['url'],
               ' | '.join(d['entrant'] for d in donors),
               ' | '.join(d['current_url'] or '' for d in donors),
               ' | '.join(d['vector_sha'] for d in donors),obs['method'],obs['attribution'],
               obs['source_sha'],vecfile(row),leader['snapshot_sha'],leader['observed'],r['source_group'])


def add_witnesses(home, db, rows):
    db.execute("""CREATE TABLE exact_length_witnesses(
        hall TEXT, rank INTEGER, idx INTEGER, seed INTEGER, entry_id TEXT REFERENCES entries(id),
        q TEXT, display INTEGER, public_q TEXT, public_display INTEGER, exact_q_improvement TEXT,
        q_reduction_needed_for_lower_display TEXT, leader TEXT, leader_url TEXT, donor_credit TEXT,
        current_donor_urls TEXT, donor_vector_sha256 TEXT, operation TEXT, attribution TEXT,
        receipt_sha256 TEXT, vector_file TEXT, snapshot_sha256 TEXT, captured TEXT, source_group TEXT,
        PRIMARY KEY(hall,entry_id,source_group))""")
    placeholders = ','.join('?' for _ in range(len(FIELDS) + 1))
    db.executemany(f'INSERT INTO exact_length_witnesses VALUES({placeholders})',
                   verified_witnesses(home,db,{r['id']: r for r in rows}))
    db.execute('PRAGMA user_version=6')


def slot_csv(witnesses):
    """Keep the historical one-row-per-slot CSV, including its tie-break by signed ID."""
    out = io.StringIO(newline='')
    writer = csv.writer(out, lineterminator='\n')
    writer.writerow(FIELDS)
    seen = set()
    for row in sorted(witnesses, key=lambda r: (r[0],r[1],int(r[5]),r[4],r[-1])):
        slot = row[0],row[1]
        if slot not in seen:
            writer.writerow(tuple(row)[:-1])
            seen.add(slot)
    return out.getvalue().encode(), len(seen)


def write_ties(home):
    """Recheck the source files independently, including on earlier registry versions."""
    home = Path(home).resolve()
    with closing(sqlite3.connect((home / 'entries.sqlite3').as_uri() + '?mode=ro', uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute('BEGIN')
        entries = {r['id']: r for r in load_rows(home / 'catalog.jsonl')}
        data, count = slot_csv(verified_witnesses(home,db,entries))
    atomic(home/'EXACT-LENGTH-TIES.csv', data)
    return count


if __name__ == '__main__':
    print(f'{write_ties(HOME)} exact-length improvements with tied displayed scores')
