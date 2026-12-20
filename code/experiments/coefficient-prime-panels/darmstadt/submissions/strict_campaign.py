"""Index reviewed acquisition chains and select unpublished Hooiwagen-only results.

acquisition-reviews.tsv is keyed by signed entry and producing source, with one
archived supporting receipt for each human decision. An absent review makes no
claim about the origin of that acquisition.
"""
import csv
from pathlib import Path
import re

from hall_assessment import display, provenance
from registry import entry_id
from verification import digest, parse_vector, vector_text, wire_bytes


HEADER = ['entry_id', 'source_sha', 'status', 'reason', 'supporting_sha']
DIGEST = re.compile('[a-f0-9]{64}')


def strict_observation(row, source_sha):
    """Resolve the reviewed source to the project observation for form attribution."""
    matches = [o for o in row['observations']
               if o['source_sha'] == source_sha and provenance(o) == 'project']
    if not matches:
        raise ValueError(f"{row['id']}: no project acquisition with receipt {source_sha}")
    if len({(o['method'], o['attribution'], o['ideal_use']) for o in matches}) != 1:
        raise ValueError(f"{row['id']}: ambiguous acquisition declarations for {source_sha}")
    return next((o for o in matches if o.get('form_note')), matches[0])


def read_reviews(home, project_sources):
    path = home/'acquisition-reviews.tsv'
    reviews = {}
    if not path.is_file():
        return reviews
    checked = set()
    with path.open(encoding='utf-8', newline='') as source:
        reader = csv.DictReader(source, delimiter='\t', strict=True)
        if reader.fieldnames != HEADER:
            raise ValueError(f'{path}: expected tab-separated header {HEADER}')
        for data in reader:
            context = f'{path.name} line {reader.line_num}'
            if None in data or any(not data[key] or not data[key].strip() for key in HEADER):
                raise ValueError(f'{context}: expected five nonempty columns')
            ident, sha, status, reason, supporting = (data[key] for key in HEADER)
            if (ident, sha) not in project_sources:
                raise ValueError(f'{context}: receipt {sha} is not a project source for entry {ident}')
            if (ident, sha) in reviews:
                raise ValueError(f'{context}: duplicate acquisition review for {ident} {sha}')
            if status not in ('hooiwagen_only', 'stock_in_chain'):
                raise ValueError(f'{context}: unknown acquisition status {status!r}')
            for key in (sha, supporting):
                if not DIGEST.fullmatch(key):
                    raise ValueError(f'{context}: invalid receipt SHA-256 {key!r}')
                if key not in checked:
                    receipt = home/'evidence'/f'{key}.gz'
                    if not receipt.is_file() or digest(wire_bytes(receipt)) != key:
                        raise ValueError(f'{context}: missing or damaged archived receipt {key}')
                    checked.add(key)
            reviews[ident, sha] = (status, reason, supporting)
    return reviews


def add_strict_campaign(db, home, rows):
    """Install after add_assessment in the same registry rebuild transaction."""
    home = Path(home)
    records = {row['id']: row for row in rows}
    project_sources = {(r['id'], o['source_sha']) for r in records.values()
                       for o in r['observations'] if provenance(o) == 'project'}
    reviews = read_reviews(home, project_sources)
    db.execute("""CREATE TABLE acquisition_reviews(
        entry_id TEXT REFERENCES entries(id), source_sha TEXT NOT NULL,
        status TEXT NOT NULL CHECK (status IN ('unreviewed','stock_in_chain','hooiwagen_only')),
        reason TEXT, supporting_sha TEXT, form_note TEXT, PRIMARY KEY(entry_id,source_sha)) WITHOUT ROWID""")
    for ident, sha in sorted(project_sources):
        status, reason, supporting = reviews.get((ident, sha), ('unreviewed', None, None))
        form_note = None
        if status == 'hooiwagen_only':
            form_note = strict_observation(records[ident], sha).get('form_note') or None
        db.execute('INSERT INTO acquisition_reviews VALUES(?,?,?,?,?,?)',
                   (ident, sha, status, reason, supporting, form_note))
    db.execute("""CREATE TABLE strict_qualified(
        hall TEXT NOT NULL, rank INTEGER NOT NULL, idx INTEGER NOT NULL, seed INTEGER NOT NULL,
        entry_id TEXT NOT NULL, q TEXT NOT NULL, score INTEGER NOT NULL, vector_file TEXT NOT NULL,
        source_sha TEXT NOT NULL, supporting_sha TEXT NOT NULL, reason TEXT NOT NULL,
        comparison TEXT NOT NULL, eligibility TEXT NOT NULL, PRIMARY KEY(entry_id,source_sha),
        FOREIGN KEY(entry_id,source_sha) REFERENCES acquisition_reviews(entry_id,source_sha)) WITHOUT ROWID""")
    published = set(map(tuple, db.execute('SELECT DISTINCT idx,seed,vector_sha FROM organizer_postings')))
    acted = {r[0] for r in db.execute('SELECT DISTINCT entry_id FROM submission_events')}
    eligible = db.execute("""SELECT r.entry_id,r.hall,i.rank,i.idx,i.seed,e.q,e.vector_file,
                    d.public_q,d.public_score,a.source_sha,a.supporting_sha,a.reason
            FROM acquisition_reviews a JOIN routed_entries r USING(entry_id)
            JOIN entries e ON e.id=r.entry_id JOIN inputs i USING(hnf_sha)
            JOIN dimension_opportunities d ON (d.hall,d.rank)=(r.hall,i.rank)
            JOIN active_captures c ON c.hall=r.hall
            WHERE a.status='hooiwagen_only' AND r.source_group='project'
              AND r.hall IN ('SVP','Approx-SVP')
              AND (d.dimension_origin != 'online_generator' OR EXISTS (
                SELECT 1 FROM generator_samples g
                WHERE g.hnf_sha=e.hnf_sha AND g.hall_scope='online_verified'))
            ORDER BY r.entry_id,a.source_sha""")
    for ident, hall, rank, idx, seed, q, path, leader, score, sha, support, reason in eligible:
        row = records[ident]
        observation = strict_observation(row, sha)
        whole_q = int(q)
        # hall_dimensions computes the minimum exact q over every current posting
        # in this hall and dimension, including other seeds and conductors.
        leader_q = int(leader) if leader is not None else None
        if leader_q is None:
            comparison = 'vacant'
        elif whole_q < leader_q:
            comparison = 'shorter_exact_display_tied' if display(whole_q) == score else 'strict'
        elif whole_q == leader_q:
            comparison = 'equal squared length'
        else:
            comparison = 'longer'
        word = parse_vector((home/path).read_text(encoding='ascii'))
        opposite_sha = digest(vector_text([-x for x in word]).encode())
        prior = any((idx, seed, sign) in published or entry_id(row['hnf_sha'], sign) in acted
                    for sign in (row['vector_sha'], opposite_sha))
        if observation['ideal_use'] == 'unknown':
            status = 'ideal use undeclared'
        elif prior:
            status = 'submitted or published'
        elif leader_q is not None and whole_q >= leader_q:
            status = 'dimension exact length not improved'
        else:
            status = 'eligible'
        db.execute('INSERT INTO strict_qualified VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)',
                   (hall,rank,idx,seed,ident,q,display(whole_q),path,sha,support,reason,comparison,status))

    db.execute("""CREATE VIEW strict_pending AS
        WITH choices AS (
          SELECT *,row_number() OVER (
              PARTITION BY hall,rank ORDER BY length(q),q,entry_id,source_sha
          ) AS choice FROM strict_qualified WHERE eligibility='eligible'
        )
        SELECT hall,rank,idx,seed,entry_id,q,score,vector_file,source_sha,supporting_sha,reason,comparison
        FROM choices WHERE choice=1""")
    db.execute("""CREATE VIEW strict_slot_status AS
        WITH counts AS (
            SELECT hall,rank,count(DISTINCT entry_id) AS qualifiers
            FROM strict_qualified GROUP BY hall,rank
        )
        SELECT d.hall,d.rank,d.posting_count,d.public_q,d.public_score,
               coalesce(c.qualifiers,0) AS reviewed_qualifiers,p.entry_id AS pending_entry_id,
               p.q AS pending_q,p.score AS pending_score,p.comparison AS pending_comparison
        FROM hall_dimensions d LEFT JOIN counts c USING(hall,rank)
        LEFT JOIN strict_pending p USING(hall,rank) WHERE d.source_group='project'""")


def add_posting_campaign(db):
    """Keep historical columns and compare each public row with reviewed project runs."""
    # q is canonical decimal text. Length and then text compare arbitrary-size integers.
    # Receipt and word tie-breakers keep multiple proofs of a word from duplicating a posting.
    db.execute("""CREATE VIEW posting_campaign_standings AS
        WITH reviewed AS (
            SELECT s.hall, s.rank, s.entry_id, s.q, s.source_sha, e.hnf_sha,
                   row_number() OVER (PARTITION BY s.hall, e.hnf_sha
                       ORDER BY length(s.q), s.q, s.entry_id, s.source_sha) AS input_place,
                   row_number() OVER (PARTITION BY s.hall, s.rank
                       ORDER BY length(s.q), s.q, s.entry_id, s.source_sha) AS dimension_place
            FROM strict_qualified s JOIN entries e ON e.id=s.entry_id
        )
        SELECT p.*, r.status AS reader_input_status, r.row_calls AS reader_actual_calls,
               r.completed_row_calls AS reader_completed_calls, r.output_count AS reader_signed_outputs,
               i.entry_id AS strict_same_input_entry_id, i.q AS strict_same_input_q,
               i.source_sha AS strict_same_input_source_sha,
               CASE WHEN pub.hnf_sha IS NULL THEN 'awaiting HNF'
                    WHEN i.q IS NULL THEN 'no reviewed result'
                    WHEN (length(i.q),i.q) < (length(p.public_q),p.public_q) THEN 'shorter'
                    WHEN i.q = p.public_q THEN 'equal squared length'
                    ELSE 'longer' END AS strict_same_input_verdict,
               d.entry_id AS strict_dimension_entry_id, d.q AS strict_dimension_q,
               d.source_sha AS strict_dimension_source_sha,
               CASE WHEN d.q IS NULL THEN 'no reviewed result'
                    WHEN (length(d.q),d.q) < (length(p.public_q),p.public_q) THEN 'shorter'
                    WHEN d.q = p.public_q THEN 'equal squared length'
                    ELSE 'longer' END AS strict_dimension_verdict,
               w.entry_id AS strict_pending_entry_id, w.q AS strict_pending_q,
               w.comparison AS strict_pending_comparison
        FROM posting_standings p JOIN reader_posting_coverage r USING(hall,position)
        LEFT JOIN entries pub ON pub.id=p.public_entry_id
        LEFT JOIN reviewed i ON i.hall=p.hall AND i.hnf_sha=pub.hnf_sha AND i.input_place=1
        LEFT JOIN reviewed d ON d.hall=p.hall AND d.rank=p.rank AND d.dimension_place=1
        LEFT JOIN strict_pending w ON w.hall=p.hall AND w.rank=p.rank""")
