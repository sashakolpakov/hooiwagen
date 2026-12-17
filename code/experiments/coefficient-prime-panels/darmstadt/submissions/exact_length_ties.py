"""Report credited dimension leaders with shorter exact lengths and equal displayed scores."""
import csv
import io
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

from credited_review import MissingProvenance, verified_observation
from hall_assessment import display
from registry import HOME, atomic, audit, load_rows, vecfile


def write_ties(home):
    home = Path(home).resolve()
    entries = {e['id']: e for e in load_rows(home / 'catalog.jsonl')}
    out = io.StringIO(newline='')
    writer = csv.writer(out, lineterminator='\n')
    writer.writerow(('hall','rank','idx','seed','entry_id','q','display','public_q','public_display',
                     'exact_q_improvement','q_reduction_needed_for_lower_display','leader','leader_url',
                     'donor_credit','current_donor_urls','donor_vector_sha256','operation','attribution',
                     'receipt_sha256','vector_file','snapshot_sha256','captured'))
    with closing(sqlite3.connect((home / 'entries.sqlite3').as_uri() + '?mode=ro', uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute('BEGIN')
        history = list(db.execute('SELECT * FROM organizer_postings'))
        live = list(db.execute('SELECT p.* FROM organizer_postings p JOIN active_captures USING(hall,snapshot_sha)'))
        slots = list(db.execute("""SELECT * FROM dimension_opportunities
                    WHERE derived_verdict='shorter, display tied' ORDER BY hall,rank"""))
        verified = 0
        for slot in slots:
            candidate = entries[slot['derived_entry_id']]
            hall, rank = slot['hall'], slot['rank']
            postings = [p for p in live if (p['hall'], p['rank']) == (hall, rank)]
            leader = min(postings, key=lambda p: (int(p['q']), p['position']))
            if leader['matched_entry_id'] is None:
                print(f'Pending {hall} rank {rank}: official leader HNF is unavailable', file=sys.stderr)
                continue
            audit(home, [entries[leader['matched_entry_id']]])
            try:
                obs, donors = verified_observation(home, candidate, entries, history, live)
            except MissingProvenance as exc:
                print(f'Pending {hall} rank {rank}: {exc}', file=sys.stderr)
                continue
            q, public_q = int(candidate['q']), int(leader['q'])
            score = display(q)
            if not (q < public_q and score == display(public_q) == min(p['score'] for p in postings)
                    and str(public_q) == slot['public_q'] and score == slot['public_score']):
                raise ValueError(f'Inconsistent exact-length tie on {hall} rank {rank}')
            # The greatest integer q whose square root rounds below s is s*(s-1).
            gap = q - score * (score - 1)
            writer.writerow((hall, rank, candidate['index'], candidate['seed'], candidate['id'],
                             q, score, public_q, leader['score'], public_q-q, gap, leader['entrant'],
                             leader['url'], ' | '.join(d['entrant'] for d in donors),
                             ' | '.join(d['current_url'] or '' for d in donors),
                             ' | '.join(d['vector_sha'] for d in donors), obs['method'],
                             obs['attribution'], obs['source_sha'], vecfile(candidate),
                             leader['snapshot_sha'], leader['observed']))
            verified += 1
    atomic(home / 'EXACT-LENGTH-TIES.csv', out.getvalue().encode())
    return verified


if __name__ == '__main__':
    print(f'{write_ties(HOME)} exact-length improvements with tied displayed scores')
