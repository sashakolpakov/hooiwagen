"""Export distinct-input substitutes for the current dimension review candidates."""
import csv
import json
from collections import defaultdict
from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile

from hall_assessment import display, provenance
from verification import cyclotomic, parse_vector


def public_or_previous_rotation(vector, index, known):
    """Compare against previously recorded vectors on this index and seed, up to sign and X."""
    if not known:
        return False
    polynomial = cyclotomic(index)
    for _ in range(index):
        if vector in known or tuple(-x for x in vector) in known:
            return True
        leading = vector[-1]
        vector = (0,) + vector[:-1]
        if leading:
            vector = tuple(x - leading * a for x, a in zip(vector, polynomial))
    return False


def write_alternates(home):
    home = Path(home).resolve()
    with closing(sqlite3.connect((home / 'entries.sqlite3').as_uri() + '?mode=ro', uri=True)) as db:
        db.row_factory = sqlite3.Row
        # The main review kit already supplies one vector for each of these slots.
        candidates = list(db.execute("""
            SELECT r.hall, i.rank, i.idx, i.seed, e.id, e.q, e.vector_file, i.hnf_sha,
                   s.entry_id AS queued_id, s.q AS queued_q, d.public_q, d.public_score
            FROM routed_entries r JOIN entries e ON r.entry_id=e.id JOIN inputs i USING(hnf_sha)
            JOIN review_candidates s ON s.hall=r.hall AND s.rank=i.rank
            JOIN dimension_opportunities d ON d.hall=r.hall AND d.rank=i.rank
            WHERE r.source_group='project' AND (i.idx!=s.idx OR i.seed!=s.seed)
            ORDER BY r.hall, i.rank, i.idx, i.seed, length(e.q), e.q, e.id"""))
        public = defaultdict(list)
        for row in db.execute("""SELECT p.* FROM organizer_postings p
                                 JOIN active_captures USING(hall,snapshot_sha)"""):
            public[row['idx'], row['seed']].append(row)
        known = defaultdict(set)
        # Preserve the main kit's exclusion of every vector with a submission history.
        for row in db.execute("""SELECT DISTINCT i.idx,i.seed,e.vector_file
                                 FROM submission_events s JOIN entries e ON e.id=s.entry_id
                                 JOIN inputs i USING(hnf_sha)"""):
            known[row['idx'], row['seed']].add(tuple(parse_vector((home / row['vector_file']).read_text())))
        for key, postings in public.items():
            known[key].update(tuple(parse_vector(p['payload'])) for p in postings)

    catalog = {}
    with (home / 'catalog.jsonl').open() as f:
        for line in f:
            entry = json.loads(line)
            catalog[entry['id']] = [o for o in entry['observations'] if provenance(o) == 'project']

    rows, chosen = [], set()
    for r in candidates:
        key = r['idx'], r['seed']
        group = r['hall'], *key
        q = int(r['q'])
        score = display(q)
        if group in chosen:
            continue
        if r['public_q'] is not None and (q >= int(r['public_q']) or score >= r['public_score']):
            continue
        vector = tuple(parse_vector((home / r['vector_file']).read_text()))
        if public_or_previous_rotation(vector, r['idx'], known[key]):
            continue
        chosen.add(group)
        others = [p for p in public[key] if p['hall'] != r['hall'] and int(p['q']) < q]
        stronger = min(others, key=lambda p: (int(p['q']), p['position']), default=None)
        obs = catalog[r['id']]
        if not obs:
            raise ValueError(f'Missing project provenance on {r["id"]}')
        queued = int(r['queued_q'])
        relative = 'equal' if q == queued else ('shorter' if q < queued else 'longer')
        rows.append((r['hall'], r['rank'], *key, r['id'], q, score,
                     'vacant' if r['public_q'] is None else 'strict improvement',
                     r['public_q'], r['public_score'], r['queued_id'], queued, relative,
                     'yes' if stronger else 'no', stronger['q'] if stronger else '',
                     stronger['url'] if stronger else '', r['hnf_sha'], r['vector_file'],
                     ' | '.join(sorted({o['attribution'] for o in obs})),
                     ' | '.join(sorted({o['source'] for o in obs}))))

    fields = ('hall','rank','idx','seed','entry_id','q','score','dimension_result',
              'public_dimension_q','public_dimension_score','queued_id','queued_q','versus_queued',
              'shorter_other_hall_same_input','other_hall_q','other_hall_posting_url',
              'hnf_sha','vector_file','project_attribution','source')
    with tempfile.TemporaryDirectory(dir=home) as temporary:
        path = Path(temporary) / 'ALTERNATE-INPUTS.csv'
        with path.open('w', encoding='utf-8', newline='') as f:
            writer = csv.writer(f, lineterminator='\n')
            writer.writerow(fields)
            writer.writerows(rows)
        path.replace(home / path.name)
    return len(rows)


if __name__ == '__main__':
    print(f'{write_alternates(Path(__file__).parent)} distinct-input substitutes')
