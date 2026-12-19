#!/usr/bin/env python3
"""Repository-backed registry of signed Darmstadt benchmark results."""
import argparse
from collections import Counter
from contextlib import closing, contextmanager
from datetime import datetime
import fcntl
import filecmp
import gzip
import json
from math import isqrt
import os
from pathlib import Path
import sqlite3
import sys
import tempfile
from urllib.parse import urlsplit

from verification import Basis, digest, parse_vector, vector_text, wire_bytes

HOME = Path(__file__).resolve().parent
LEDGER = 'catalog.jsonl'
EVENTS = 'submission-events.jsonl'
DATABASE = 'entries.sqlite3'
POLICY = 'selection.json'


def dump(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False, separators=(',', ':'))


def atomic(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_bytes() == data:
        return
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temp:
        try:
            temp.write(data)
            temp.flush()
            os.fchmod(temp.fileno(), 0o644)
            os.fsync(temp.fileno())
        except BaseException:
            Path(temp.name).unlink(missing_ok=True)
            raise
    try:
        os.replace(temp.name, path)
    finally:
        Path(temp.name).unlink(missing_ok=True)


def content_file(path, data):
    if path.exists() and path.read_bytes() != data:
        raise ValueError(f'conflicting archived file {path}')
    atomic(path, data)


def load_rows(path):
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def row_bytes(rows):
    return ''.join(dump(row) + '\n' for row in rows).encode()


@contextmanager
def exclusive(home):
    home.mkdir(parents=True, exist_ok=True)
    with (home/'.registry.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        yield


def fixture(sha):
    return f'inputs/{sha}.hnf.gz'


def entry_id(sha, vector_sha):
    return digest(bytes.fromhex(sha) + bytes.fromhex(vector_sha))


def vecfile(row):
    q = row['q']
    label = f"{q}-{row['vector_sha'][:16]}" if len(q)<180 else row['vector_sha']
    return f"vectors/{row['index']}-{row['seed']}/{label}.txt"


def metadata(doc, directory, evidence):
    fields = {k: str(doc.get(k) or '').strip() for k in
              ('method','ideal_use','disposition','attribution','note','link','observed','review_hall','form_note')}
    parts = (directory / doc['source']).resolve().parts if doc.get('source') else ()
    if 'research-audits' in parts:
        prefix = str(Path(*parts[:parts.index('research-audits')]))+'/'
        for key in ('note','form_note','method'):
            fields[key] = fields[key].replace(prefix+'research-audits/', 'research-audits/')
    if fields['disposition'] not in ('candidate','research','reference'):
        raise ValueError('disposition must be candidate, research or reference')
    if doc.get('source_group'):
        if doc['source_group'] not in ('project', 'public_derived'):
            raise ValueError('source_group must be project or public_derived')
        fields['source_group'] = doc['source_group']
    if fields['ideal_use'] not in ('yes','no','mixed','unknown'):
        raise ValueError('ideal_use must be yes, no, mixed or unknown')
    if not fields['method'] or not fields['attribution']:
        raise ValueError('method and attribution are required')
    source = doc.get('source')
    if not source:
        raise ValueError('provide an evidence file in source')
    path = (directory/source).resolve()
    if path not in evidence:
        raw = path.read_bytes()
        evidence[path] = digest(raw),raw
    raw_sha,_ = evidence[path]
    if doc.get('source_sha') and raw_sha != doc['source_sha']:
        raise ValueError(f'source digest mismatch for {path.name}')
    parts = path.parts
    if 'research-audits' in parts:
        label = '/'.join(parts[parts.index('research-audits'):])
    else:
        label = path.name
    fields.update(source=label, source_sha=raw_sha)
    if fields['link'] and urlsplit(fields['link']).scheme not in ('https','http'):
        raise ValueError('link must be an http(s) URL')
    return fields


def normalize(doc, directory, inputs, cache, fresh, home, evidence):
    index,seed = doc['index'], doc['seed']
    if type(index) is not int or type(seed) is not int or seed < 0:
        raise ValueError('index and seed must be integers and seed nonnegative')
    key = index, seed
    if doc.get('hnf'):
        path = (directory/doc['hnf']).resolve()
        if path not in cache:
            raw = wire_bytes(path)
            basis = Basis.read(raw)
            cache[path] = basis
            fresh.setdefault(basis.sha, raw)
        basis = cache[path]
    else:
        if key not in inputs:
            raise ValueError(f'first entry for {key} requires the organizer HNF')
        sha = inputs[key]
        if sha not in cache:
            raw = fresh[sha] if sha in fresh else wire_bytes(home/fixture(sha))
            cache[sha] = Basis.read(raw)
        basis = cache[sha]
    if (basis.index,basis.seed) != key:
        raise ValueError(f'wrong organizer input for {key}')
    if doc.get('hnf_sha') and basis.sha != doc['hnf_sha']:
        raise ValueError('organizer HNF digest mismatch')
    pinned = inputs.setdefault(key,basis.sha)
    incoming_sha = basis.sha
    if pinned != basis.sha:
        if pinned not in cache:
            raw = fresh[pinned] if pinned in fresh else wire_bytes(home/fixture(pinned))
            cache[pinned] = Basis.read(raw)
        if cache[pinned].column != basis.column:
            raise ValueError(f'conflicting complete HNF for {key}')
        basis = cache[pinned]
    if 'word' in doc:
        word = doc['word']
    else:
        word = parse_vector((directory/doc['vector_file']).read_text())
    q,t0 = basis.verify(word,doc.get('q'))
    text = vector_text(word)
    vsha = digest(text.encode())
    row = dict(index=index,seed=seed,rank=basis.rank,hnf_sha=basis.sha,vector_sha=vsha,
               id=entry_id(basis.sha,vsha),q=str(q),cutoff=str(basis.cutoff),first_coefficient=str(t0))
    obs = metadata(doc,directory,evidence)
    if incoming_sha != pinned:
        obs['equivalent_input_sha'] = incoming_sha
    return row, text, obs


def ingest(home, docs):
    from method_credit import classify_entries
    old = load_rows(home/LEDGER)
    rows = {r['id']:r for r in old}
    inputs = {(r['index'],r['seed']):r['hnf_sha'] for r in old}
    new_wires, files, cache, evidence = {}, {}, {}, {}
    changed = set()
    count = sum(len(r['observations']) for r in old)
    for doc,directory,location in docs:
        try:
            row, text, obs = normalize(doc,directory,inputs,cache,new_wires,home,evidence)
            id_ = row['id']
            if id_ not in rows:
                rows[id_] = dict(row,observations=[])
            stored = rows[id_]
            if any(stored[k] != v for k,v in row.items()):
                raise ValueError('archived identity conflicts with new verification')
            if obs not in stored['observations']:
                changed.add(id_)
                stored['observations'].append(obs)
                stored['observations'].sort(key=dump)
            files[vecfile(row)] = text.encode()
        except (KeyError,TypeError,OSError,ValueError) as exc:
            raise ValueError(f'{location}: {exc}') from exc
    ordered = sorted(rows.values(),key=lambda r:(r['rank'],r['index'],r['seed'],int(r['q']),r['id']))
    created = []
    try:
        for sha,raw in new_wires.items():
            path = home/fixture(sha)
            if not path.exists():
                created.append(path)
                atomic(path,gzip.compress(raw,compresslevel=9,mtime=0))
            elif digest(wire_bytes(path)) != sha:
                raise ValueError(f'damaged archived input {sha}')
        for sha,raw in evidence.values():
            path = home/'evidence'/(sha+'.gz')
            if not path.exists():
                created.append(path)
                atomic(path,gzip.compress(raw,mtime=0))
            elif digest(wire_bytes(path)) != sha:
                raise ValueError(f'damaged source receipt {sha}')
        for name,data in files.items():
            path = home/name
            if not path.exists():
                created.append(path)
            content_file(path,data)
        if changed:
            classify_entries(home, rows=ordered, only_ids=changed)
        atomic(home/LEDGER,row_bytes(ordered))
    except Exception:
        for path in reversed(created):
            path.unlink(missing_ok=True)
        raise
    return len(rows)-len(old), sum(len(r['observations']) for r in ordered)-count


def audit(home,rows):
    bases,keys,ids,receipts = {},{},set(),set()
    for row in rows:
        sha = row['hnf_sha']
        if sha not in bases:
            bases[sha] = Basis.read(wire_bytes(home/fixture(sha)))
        b = bases[sha]
        raw = (home/vecfile(row)).read_bytes()
        word = parse_vector(raw.decode())
        q,t0 = b.verify(word,row['q'])
        vsha = digest(raw)
        key = b.index,b.seed
        valid = (b.sha == sha and key == (row['index'],row['seed']) and b.rank == row['rank']
                 and str(b.cutoff) == row['cutoff'] and str(t0) == row['first_coefficient']
                 and vsha == row['vector_sha'] and vector_text(word).encode() == raw
                 and entry_id(sha,vsha) == row['id'] and row['id'] not in ids
                 and keys.setdefault(key,sha) == sha and bool(row['observations']))
        if not valid:
            raise ValueError(f"archived verification failed for {row['id']}")
        ids.add(row['id'])
        for o in row['observations']:
            receipt = o['source_sha']
            if receipt not in receipts:
                if digest(wire_bytes(home/'evidence'/(receipt+'.gz'))) != receipt:
                    raise ValueError(f'archived evidence checksum mismatch: {receipt}')
                receipts.add(receipt)
    return len(bases)


def candidate(row):
    approved = [o for o in row['observations'] if o['disposition']=='candidate' and o['ideal_use']!='unknown']
    return max(approved,key=lambda o:(bool(o.get('form_note')),bool(o['link']),o['note']!=o['method'],len(o['note']),dump(o)),default=None)


def selections(rows,policy):
    wanted = {tuple(key) for key in policy['manual_approx']}
    out = {}
    for r in rows:
        key = r['index'],r['seed']
        if key not in wanted or not candidate(r) or int(r['q']) > int(r['cutoff']):
            continue
        if r['rank'] not in out or (int(r['q']),r['id']) < (int(out[r['rank']]['q']),out[r['rank']]['id']):
            out[r['rank']] = r
    return sorted(out.values(),key=lambda r:-r['rank'])


def observed_hall(obs):
    hall = obs.get('review_hall')
    return 'Approx-SVP' if hall == 'Approx' else hall


def queue_choices(rows, selected):
    chosen = {(r['rank'], 'Approx-SVP'): r for r in selected}
    for r in rows:
        for obs in r['observations']:
            if obs['disposition'] != 'candidate' or not obs.get('review_hall'):
                continue
            hall = observed_hall(obs)
            if hall == 'Approx-SVP' and int(r['q']) > int(r['cutoff']):
                continue
            key = r['rank'], hall
            if key not in chosen or (int(r['q']), r['id']) < (int(chosen[key]['q']), chosen[key]['id']):
                chosen[key] = r
    return chosen


SCHEMA = """
CREATE TABLE inputs(hnf_sha TEXT PRIMARY KEY, idx INTEGER, seed INTEGER, rank INTEGER,
                    cutoff TEXT, fixture TEXT, UNIQUE(idx,seed));
CREATE TABLE entries(id TEXT PRIMARY KEY, hnf_sha TEXT REFERENCES inputs, q TEXT,
                    vector_sha TEXT, vector_file TEXT, first_hnf_coefficient TEXT, meets_approx INTEGER) WITHOUT ROWID;
CREATE TABLE observations(entry_id TEXT REFERENCES entries, disposition TEXT, method TEXT, ideal_use TEXT,
                    attribution TEXT, source TEXT, source_sha TEXT, link TEXT, note TEXT, observed TEXT, review_hall TEXT,
                    form_note TEXT NOT NULL DEFAULT '');
CREATE TABLE submission_events(entry_id TEXT REFERENCES entries, hall TEXT, status TEXT, recorded TEXT, receipt TEXT);
CREATE INDEX entry_input ON entries(hnf_sha,length(q),q);
CREATE INDEX provenance_entry ON observations(entry_id);
CREATE VIEW leaderboard AS SELECT i.rank, i.idx, i.seed, e.q, e.meets_approx, e.id, e.vector_file
 FROM entries e JOIN inputs i USING(hnf_sha)
 ORDER BY i.rank, i.idx, i.seed, length(e.q), e.q, e.id;
PRAGMA user_version = 1;
"""


def make_database(home,rows,events,postings,captures,review,project_entrants):
    from credited_review import build, write_credited_archive
    from exact_length_ties import add_witnesses, slot_csv
    from hall_assessment import add_approx_replacement_windows, add_assessment, csv_report, summary_report
    from strict_campaign import add_posting_campaign, add_strict_campaign
    from submission_comments import add_submission_comments
    from reader_intake import add_reader_intake
    from local_standings import add_local_standings
    from method_credit import classify_entries, method_candidates, write_method_credit
    scratch = tempfile.TemporaryDirectory(dir=home, prefix='.registry-build-')
    name = Path(scratch.name) / DATABASE
    try:
        db = sqlite3.connect(':memory:')
        try:
            db.execute('PRAGMA temp_store=MEMORY')
            db.execute('PRAGMA foreign_keys=ON')
            db.executescript(SCHEMA)
            for r in rows:
                sha = r['hnf_sha']
                db.execute('INSERT OR IGNORE INTO inputs VALUES(?,?,?,?,?,?)',
                           (sha,r['index'],r['seed'],r['rank'],r['cutoff'],fixture(sha)))
                db.execute('INSERT INTO entries VALUES(?,?,?,?,?,?,?)',
                           (r['id'],sha,r['q'],r['vector_sha'],vecfile(r),r['first_coefficient'],int(r['q'])<=int(r['cutoff'])))
                for o in r['observations']:
                    db.execute('INSERT INTO observations VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',
                               [r['id']]+[o[k] for k in ('disposition','method','ideal_use','attribution',
                                                         'source','source_sha','link','note','observed','review_hall')]
                               + [o.get('form_note', '')])
            for e in events:
                db.execute('INSERT INTO submission_events VALUES(?,?,?,?,?)',
                           [e[k] for k in ('id','hall','status','recorded','receipt')])
            db.executescript('''
                CREATE TABLE organizer_postings(
                    snapshot_sha TEXT NOT NULL, hall TEXT NOT NULL, position INTEGER NOT NULL,
                    rank INTEGER NOT NULL, idx INTEGER NOT NULL, seed INTEGER NOT NULL,
                    entrant TEXT NOT NULL, submitted TEXT NOT NULL, q TEXT NOT NULL,
                    payload TEXT NOT NULL, payload_sha TEXT NOT NULL, vector_sha TEXT NOT NULL,
                    score INTEGER NOT NULL, structure TEXT NOT NULL, url TEXT NOT NULL,
                    hall_url TEXT NOT NULL, hall_sha TEXT NOT NULL, observed TEXT NOT NULL,
                    matched_entry_id TEXT REFERENCES entries(id),
                    PRIMARY KEY(snapshot_sha,hall,position)
                );
                CREATE INDEX posting_input ON organizer_postings(idx,seed,vector_sha);
                CREATE INDEX posting_entry ON organizer_postings(matched_entry_id,hall);
                CREATE VIEW credited_queue AS
                    SELECT DISTINCT e.id, i.rank, i.idx, i.seed, e.q, e.vector_file,
                           CASE o.review_hall WHEN 'Approx' THEN 'Approx-SVP' ELSE o.review_hall END AS target_hall,
                           o.attribution, o.link
                    FROM observations o JOIN entries e ON e.id=o.entry_id JOIN inputs i USING(hnf_sha)
                    WHERE o.review_hall<>'';
                PRAGMA user_version = 2;
            ''')
            db.executemany('''INSERT INTO organizer_postings VALUES (
                :snapshot_sha,:hall,:position,:rank,:idx,:seed,:entrant,:submitted,:q,
                :payload,:payload_sha,:vector_sha,:score,:structure,:url,:hall_url,:hall_sha,
                :observed,:matched_entry_id)''', postings)
            add_assessment(db, home, rows, captures, postings, review)
            db.row_factory = sqlite3.Row
            credited_files, credited_manifest = build(home, db)
            credits = classify_entries(home, rows=rows, db=db)
            native = method_candidates(home, credits, db=db)
            add_strict_campaign(db, home, rows)
            add_approx_replacement_windows(db)
            add_submission_comments(db, home, rows)
            db.row_factory = None
            add_local_standings(db, review, credited_manifest['entries'], credits, native, project_entrants)
            db.row_factory = sqlite3.Row
            add_witnesses(home, db, rows)
            add_reader_intake(db, home)
            db.row_factory = None
            ties, _ = slot_csv(db.execute('SELECT * FROM exact_length_witnesses'))
            local = csv_report(db, 'local_standings', 'rank DESC,hall')
            method_entries = csv_report(db, 'hooiwagen_entries', 'rank DESC,hall')
            strict_entries = csv_report(db, 'strict_submission_comments', 'rank DESC,hall')
            cutoff_comments = csv_report(db, 'certified_cutoff_comments', 'rank,idx,seed,hall')
            replacement_obstructions = csv_report(db, 'approx_replacement_obstructions', 'rank,idx,seed')
            db.execute("""CREATE VIEW dimension_campaign_standings AS
                WITH attempts AS (
                    SELECT rank, count(*) AS measured_trials
                    FROM benchmark_trials WHERE batch GLOB 'hooiwagen-stock-free/*'
                    GROUP BY rank
                )
                SELECT d.*, s.reviewed_qualifiers AS strict_reviewed_qualifiers,
                       s.pending_entry_id AS strict_pending_entry_id, s.pending_q AS strict_pending_q,
                       s.pending_score AS strict_pending_score, s.pending_comparison AS strict_pending_comparison,
                       r.fixtures AS reader_inputs, r.row_calls AS reader_actual_calls,
                       r.preflight_rows AS reader_preflight_only_rows,
                       r.completed_row_calls AS reader_completed_calls, r.output_count AS reader_signed_outputs,
                       coalesce(a.measured_trials,0) AS stock_free_trials_at_rank
                FROM dimension_standings d JOIN strict_slot_status s USING(hall,rank)
                JOIN reader_slot_coverage r USING(hall,rank)
                LEFT JOIN attempts a USING(rank)""")
            dimensions = csv_report(db, 'dimension_campaign_standings', 'hall,rank')
            add_posting_campaign(db)
            comparisons = csv_report(db, 'posting_campaign_standings', 'hall,position')
            generated = csv_report(db, 'generator_standings', 'rank DESC,hall')
            assessment = summary_report(db, captures)
            db.commit()
            with closing(sqlite3.connect(name)) as staged:
                staged.execute('PRAGMA journal_mode=MEMORY')
                db.backup(staged)
        finally:
            db.close()
        database_path = home / DATABASE
        if not database_path.exists() or not filecmp.cmp(name, database_path, shallow=False):
            os.chmod(name, 0o644)
            os.replace(name, database_path)
        atomic(home/'LOCAL-STANDINGS.csv', local)
        atomic(home/'HOOIWAGEN-ENTRIES.csv', method_entries)
        atomic(home/'STRICT-CAMPAIGN.csv', strict_entries)
        atomic(home/'CERTIFIED-CUTOFF-COMMENTS.csv', cutoff_comments)
        atomic(home/'APPROX-REPLACEMENT-OBSTRUCTIONS.csv', replacement_obstructions)
        write_method_credit(home, credits)
        write_credited_archive(home, credited_files)
        atomic(home/'HALL-DIMENSIONS.csv', dimensions)
        atomic(home/'ALL-POSTINGS.csv', comparisons)
        atomic(home/'GENERATOR-ONLY.csv', generated)
        atomic(home/'EXACT-LENGTH-TIES.csv', ties)
        atomic(home/'WHOLE-LIST.md', assessment)
    finally:
        scratch.cleanup()


def report(home,rows,selected,events,postings):
    def cell(text):
        return str(text).replace('|', r'\|').replace('\n', ' ')

    groups = {}
    queue = {}
    for r in rows:
        groups.setdefault((r['rank'],r['index'],r['seed']),[]).append(r)
        for observation in r['observations']:
            hall = observation.get('review_hall')
            if hall:
                hall = 'Approx-SVP' if hall=='Approx' else hall
                credits = queue.setdefault((hall,r['rank'],r['index'],r['seed'],r['id']), (r,set()))[1]
                credit = cell(observation['attribution'])
                if observation.get('link'):
                    credit += f" [Source]({observation['link']})"
                credits.add(credit)
    manual = sum(e['status']!='listed' for e in events)
    captures = len({p['snapshot_sha'] for p in postings})
    lines = ['# Darmstadt entry index','',
             '[End-to-end Hooiwagen queue](Darmstadt-Review.zip) · [Historical method comparisons](HOOIWAGEN-ENTRIES.csv) · [Whole-list assessment](WHOLE-LIST.md) · [Every posting](ALL-POSTINGS.csv) · '
             '[Vacancies and replacements](HALL-DIMENSIONS.csv)','',
             f'{len(rows)} distinct signed vectors on {len(groups)} organizer inputs. '
             f"{len(postings)} public organizer posting observations across {captures} archived snapshot{'s' if captures!=1 else ''}. "
             f'{manual} manual submission status events recorded.','',
             '## End-to-end Hooiwagen Approx-SVP package','',
             '| Rank | Index | Seed | Squared length | Largest eligible integer | Matched Approx-SVP listing | Signed vector |',
             '|---:|---:|---:|---:|---:|---|---|']
    for r in selected:
        matches = [p for p in postings if p['matched_entry_id']==r['id'] and p['hall']=='Approx-SVP']
        if matches:
            latest = max(matches,key=lambda p:(p['observed'],p['position']))
            status = f"[Listed]({latest['url']}) · {cell(latest['entrant'])} · {cell(latest['submitted'])}"
        else:
            status = 'No exact signed match in archived Approx-SVP postings'
        lines.append(f"| {r['rank']} | {r['index']} | {r['seed']} | {int(r['q']):,} | {int(r['cutoff']):,} | {status} | [Form text]({vecfile(r)}) |")
    lines.extend(['','## Historical entries with designated halls','',
                  f'{len(queue)} signed entries with a target hall and source attribution.','',
                  '| Target hall | Rank | Index | Seed | Squared length | Attribution | Signed vector |',
                  '|---|---:|---:|---:|---:|---|---|'])
    for (hall,rank,index,seed,_), (r,credits) in sorted(queue.items()):
        lines.append(f"| {cell(hall)} | {rank} | {index} | {seed} | {int(r['q']):,} | {' / '.join(sorted(credits))} | [Vector]({vecfile(r)}) |")
    lines.extend(['','## Historical inventory by organizer input','',
                  'The shortest archived vector can be a credited reference or an above-cutoff research result. '
                  'The designated result column applies the historical producer labels and input cutoff. The end-to-end queue has its own acquisition review.','',
                  '| Rank | Index | Seed | Signed vectors | Shortest archived | Best historically designated result |',
                  '|---:|---:|---:|---:|---:|---:|'])
    for (rank,index,seed),bank in sorted(groups.items()):
        best = min(bank,key=lambda r:(int(r['q']),r['id']))
        qualified = [r for r in bank if candidate(r) and int(r['q'])<=int(r['cutoff'])]
        item = min(qualified,key=lambda r:(int(r['q']),r['id'])) if qualified else None
        link = lambda r:f"[{int(r['q']):,}]({vecfile(r)})"
        lines.append(f'| {rank} | {index} | {seed} | {len(bank)} | {link(best)} | {link(item) if item else "—"} |')
    lines.extend(['','[End-to-end Hooiwagen review package](Darmstadt-Review.zip) · [Comparison with archived standings](STANDINGS.md) · [All signed entries and source observations](catalog.jsonl) · [SQLite database](entries.sqlite3) · [Usage and verification](README.md)',''])
    atomic(home/'INDEX.md','\n'.join(lines).encode())


def latest_postings(captures, postings):
    return {hall: [p for p in postings if p['hall'] == hall and p['snapshot_sha'] == capture[1]]
            for hall, capture in captures.items()}


def compare_in_hall(row, hall, latest):
    score = (isqrt(4 * int(row['q'])) + 1) // 2
    dimension = [p for p in latest.get(hall, []) if p['rank'] == row['rank']]
    fixture = [p for p in dimension if (p['idx'], p['seed']) == (row['index'], row['seed'])]
    matched = next((p for p in fixture if p['vector_sha'] == row['vector_sha']), None)
    if matched:
        outcome = 'listed'
    elif hall not in latest:
        outcome = 'unknown'
    elif not dimension:
        outcome = 'vacant'
    elif all(int(row['q']) < int(p['q']) and score < p['score'] for p in dimension):
        outcome = 'strict'
    else:
        outcome = 'other'
    return outcome, score, dimension, fixture, matched


def pending_review(home, rows, selected, captures, postings, events):
    latest = latest_postings(captures, postings)
    history = {e['id'] for e in events}
    published = {(p['idx'], p['seed'], p['vector_sha']) for p in postings}
    manual_ids = {r['id'] for r in selected}
    pending = {}
    for (_, hall), r in queue_choices(rows, selected).items():
        outcome, _, dimension, _, _ = compare_in_hall(r, hall, latest)
        if outcome not in ('vacant', 'strict'):
            continue
        observations = [o for o in r['observations']
                        if (observed_hall(o) == hall
                            or (not o.get('review_hall') and r['id'] in manual_ids and hall == 'Approx-SVP'))]
        obs = candidate(dict(r, observations=observations))
        if not obs:
            continue
        text = (home / vecfile(r)).read_text()
        opposite_sha = digest(vector_text([-x for x in parse_vector(text)]).encode())
        signs = (r['vector_sha'], opposite_sha)
        if any((r['index'], r['seed'], sha) in published or entry_id(r['hnf_sha'], sha) in history for sha in signs):
            continue
        # The organizer accepts one physical vector through a single form for both halls.
        key = r['index'], r['seed'], min(signs)
        if key in pending and pending[key]['hall'] == 'SVP':
            continue
        form_note = obs.get('form_note') or f"{obs['method']} {obs['attribution']} Squared norm {r['q']}."
        _, snapshot_sha, observed = captures[hall]
        entry = {**r, **obs}
        entry.update(note=form_note, evidence_note=obs['note'], source_observed=obs.get('observed'),
                     vector_text=text, hall=hall, observed=observed, snapshot_sha=snapshot_sha,
                     comparison=outcome, best_q=str(min(int(p['q']) for p in dimension)) if dimension else None,
                     best_score=min((p['score'] for p in dimension), default=None))
        pending[key] = entry
    return list(pending.values())


def strict_review_rows(home, rows):
    """Build forms only for reviewed observations in advertised or posted dimensions."""
    from strict_campaign import strict_observation
    by_id = {r['id']: r for r in rows}
    with closing(sqlite3.connect((home/DATABASE).resolve().as_uri()+'?mode=ro', uri=True)) as db:
        db.row_factory = sqlite3.Row
        selected = db.execute("""SELECT s.*, d.public_q, d.public_score, c.snapshot_sha, c.observed, h.svp_q_max
            FROM strict_submission_comments s JOIN dimension_opportunities d USING(hall,rank)
            JOIN entries e ON e.id=s.entry_id JOIN hall_cutoffs h ON h.hnf_sha=e.hnf_sha
            JOIN active_captures c USING(hall)
            WHERE s.dimension_origin IN ('download','posted')
            ORDER BY s.rank DESC,s.hall""")
        result = []
        for slot in selected:
            r = by_id[slot['entry_id']]
            obs = strict_observation(r, slot['source_sha'])
            proof = {key:slot[key] for key in ('certified_minimum_q', 'minimum_certificate_id', 'minimum_status')
                     if key in slot.keys() and slot[key] is not None}
            result.append({**r, **obs, 'note': slot['submission_comment'], 'observed': slot['observed'],
                           **proof,
                           'submission_timing_sha': slot['submission_timing_sha'], 'repository_url': slot['repository_url'],
                           'dimension_origin': slot['dimension_origin'],
                           'hall': slot['hall'], 'svp_q_max': slot['svp_q_max'], 'snapshot_sha': slot['snapshot_sha'],
                           'best_q': slot['public_q'], 'best_score': slot['public_score'],
                           'comparison': slot['comparison'], 'vector_text': (home/vecfile(r)).read_text(),
                           'evidence_note': f"{obs['note']}\nAcquisition review: {slot['reason']}\n"
                                            f"Supporting SHA-256: {slot['supporting_sha']}"})
        return result


def standings_report(home, rows, selected, captures, postings):
    def comparison(pool, q, score):
        if not pool:
            return 'Vacant'
        shortest = min(pool, key=lambda p: (int(p['q']), p['score'], p['position']))
        best_score = min(pool, key=lambda p: (p['score'], int(p['q']), p['position']))
        def result(value, baseline):
            if value == baseline:
                return 'equal'
            return 'lower' if value < baseline else 'higher'
        public_q = int(shortest['q'])
        return (f"[{public_q:,}]({shortest['url']}) / [{best_score['score']:,}]({best_score['url']}) "
                f"({result(q, public_q)} q, {result(score, best_score['score'])} score)")

    latest = latest_postings(captures, postings)
    lines = ['# Historical Darmstadt standings comparison', '', '[Historical method comparisons](HOOIWAGEN-ENTRIES.csv) · [End-to-end Hooiwagen review package](Darmstadt-Review.zip)', '',
             'Each public comparison uses the lowest exact squared length (q) and lowest displayed '
             'score in the indicated hall at its latest archived capture. A local score is the Euclidean '
             'length rounded to the nearest integer. Lower, equal and higher describe the local result. '
             'A signed match requires the same index, seed and coefficient sequence.', '']
    for hall in ('SVP', 'Approx-SVP'):
        if hall in captures:
            _, sha, observed = captures[hall]
            lines.append(f"- {hall} · [{observed}](snapshots/{sha}.json.gz) · {len(latest[hall])} postings")
        else:
            lines.append(f"- {hall} · No hall capture")

    with closing(sqlite3.connect((home/DATABASE).resolve().as_uri()+'?mode=ro', uri=True)) as db:
        listed = {rank for rank, in db.execute(
            "SELECT DISTINCT rank FROM dimension_opportunities WHERE dimension_origin IN ('download','posted')")}
    choices = queue_choices(rows, selected)
    candidates = [(hall, r, '') for (rank, hall), r in choices.items() if rank in listed]
    research = {}
    for r in rows:
        if r['rank'] not in listed:
            continue
        for obs in r['observations']:
            if obs['disposition'] == 'research' and obs.get('review_hall'):
                hall = observed_hall(obs)
                credit = obs['attribution'].replace('|', r'\|').replace('\n', ' ')
                if obs['link']:
                    credit = f"[{credit}]({obs['link']})"
                research.setdefault((hall, r['id']), (r, set()))[1].add(credit)
    credited = [(hall, r, ' · '.join(sorted(credits))) for (hall, _), (r, credits) in research.items()]
    details = []
    counts = Counter()
    for title, items, with_credit in (('Selected project entries', candidates, False),
                                     ('Credited research with a designated hall', credited, True)):
        details.extend(['', f'## {title}', '',
                      '| Hall | Rank | Index / seed | Local q / score | Best in dimension | Best on fixture | Exact signed match |'
                      + (' Attribution |' if with_credit else ''),
                      '|---|---:|---|---|---|---|---|' + ('---|' if with_credit else '')])
        for hall, r, credit in sorted(items, key=lambda x: (x[0], x[1]['rank'], int(x[1]['q']), x[1]['id'])):
            q = int(r['q'])
            outcome, score, rank_pool, fixture_pool, matched = compare_in_hall(r, hall, latest)
            dimension = fixture_best = 'No hall capture'
            status = 'Unknown'
            if hall in latest:
                dimension = comparison(rank_pool, q, score)
                fixture_best = comparison(fixture_pool, q, score)
                status = f"[Listed #{matched['position']}]({matched['url']})" if matched else 'No signed match'
            if not with_credit:
                counts[hall,outcome] += 1
            details.append(f"| {hall} | {r['rank']} | {r['index']} / {r['seed']} | [{q:,}]({vecfile(r)}) / "
                         f"{score:,} | {dimension} | {fixture_best} | {status} |" + (f' {credit} |' if with_credit else ''))
    lines.extend(['', '## Designated project entries by hall', '',
                  'These historical designations cover advertised or previously posted dimensions. '
                  'The [current review package](Darmstadt-Review.zip) requires a separate end-to-end acquisition review. '
                  '[Unlisted teaching examples](GENERATOR-ONLY.csv) are archived separately.', '',
                  '| Hall | Improves both dimension scores | No listing in dimension | Already listed | Other or no capture |',
                  '|---|---:|---:|---:|---:|'])
    for hall in ('SVP','Approx-SVP'):
        lines.append(f"| {hall} | {counts[hall,'strict']} | {counts[hall,'vacant']} | "
                     f"{counts[hall,'listed']} | {counts[hall,'other'] + counts[hall,'unknown']} |")
    lines.extend(details)
    atomic(home/'STANDINGS.md', ('\n'.join(lines) + '\n').encode())


def write_review_packages(home, rows):
    """Keep the manual kits aligned with the listed queue and retain the full archive."""
    from exporter import export_kit, export_review_kit
    from hall_assessment import csv_report
    pending = strict_review_rows(home, rows)
    approx = [r for r in pending if r['hall']=='Approx-SVP']
    with closing(sqlite3.connect((home/DATABASE).resolve().as_uri()+'?mode=ro', uri=True)) as db:
        comments = csv_report(db, "certified_cutoff_comments WHERE scope='listed_dimension'", 'rank,idx,seed,hall')
    export_kit(approx,home/'ready',home/'Darmstadt-Approx-SVP.zip')
    export_review_kit(pending, home/'Darmstadt-Review.zip', cutoff_comments=comments)
    return pending


def refresh(home):
    from alternate_inputs import write_alternates
    rows = load_rows(home/LEDGER)
    from campaign import posting_events
    events = load_rows(home/EVENTS)
    postings = []
    captures = {}
    ids = {(r['index'],r['seed'],r['vector_sha']):r['id'] for r in rows}
    for path in sorted((home/'snapshots').glob('*.json.gz')):
        raw = wire_bytes(path)
        snapshot_sha = digest(raw)
        if snapshot_sha != path.name.split('.')[0]:
            raise ValueError('archived organizer snapshot checksum mismatch')
        snapshot = json.loads(raw)
        for track, source in snapshot['halls'].items():
            hall = {'Approx':'Approx-SVP', 'SVP':'SVP'}[track]
            observed = source['saved_utc']
            capture = datetime.fromisoformat(observed.replace('Z', '+00:00')), snapshot_sha, observed
            if hall not in captures or capture > captures[hall]:
                captures[hall] = capture
        for pub in snapshot['postings']:
            track = pub['track']
            hall = {'Approx':'Approx-SVP', 'SVP':'SVP'}[track]
            source = snapshot['halls'][track]
            payload = pub['payload']
            word = parse_vector(payload)
            q = sum(x*x for x in word)
            if (digest(payload.encode())!=pub['payload_sha256'] or len(word)!=pub['rank']
                    or str(q)!=str(pub['raw_q'])):
                raise ValueError(f"archived organizer payload mismatch at {hall} position {pub['position']}")
            vsha = digest(vector_text(word).encode())
            postings.append(dict(snapshot_sha=snapshot_sha,hall=hall,position=pub['position'],
                                 rank=pub['rank'],idx=pub['conductor'],seed=pub['seed'],
                                 entrant=pub['contestant'],submitted=pub['submitted'],q=str(q),
                                 payload=payload,payload_sha=pub['payload_sha256'],vector_sha=vsha,
                                 score=pub['score'],structure=pub['structure'],url=pub['solution'],
                                 hall_url=source['url'],hall_sha=source['sha256'],observed=source['saved_utc'],
                                 matched_entry_id=ids.get((pub['conductor'],pub['seed'],vsha))))
        for e in posting_events(rows,snapshot):
            if e not in events:
                events.append(e)
    atomic(home/EVENTS,row_bytes(events))
    policy = json.loads((home/POLICY).read_text())
    selected = selections(rows,policy)
    historical = pending_review(home, rows, selected, captures, postings, events)
    make_database(home,rows,events,postings,captures,historical,policy.get('project_entrants', []))
    pending = write_review_packages(home, rows)
    write_alternates(home)
    report(home,rows,[r for r in pending if r['hall']=='Approx-SVP'],events,postings)
    standings_report(home, rows, selected, captures, postings)
    return rows,pending


def documents(paths):
    for path in paths:
        if path.is_dir():
            yield from documents(sorted(p for p in path.iterdir() if p.suffix in ('.json','.jsonl')))
        elif path.suffix == '.jsonl' or path.name.endswith('.jsonl.gz'):
            opener = gzip.open if path.suffix == '.gz' else open
            with opener(path, 'rt', encoding='utf-8') as manifest:
                for line_no,line in enumerate(manifest,1):
                    if line.strip():
                        yield json.loads(line),path.parent,f'{path}:{line_no}'
        else:
            doc = json.loads(path.read_text())
            for item in doc if isinstance(doc,list) else [doc]:
                yield item,path.parent,path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--store',type=Path,default=HOME,help='registry directory (defaults to this checkout)')
    cmds = parser.add_subparsers(dest='cmd',required=True)
    watcher = cmds.add_parser('watch',help='continuously import new or changed inbox manifests')
    watcher.add_argument('--interval',type=int,default=10,help='poll interval in seconds')
    record = cmds.add_parser('add',help='archive one signed vector directly from a production run')
    record.add_argument('file',type=Path,help='bracketed vector or signed JSON containing an integer array')
    record.add_argument('--index',type=int,required=True)
    record.add_argument('--seed',type=int,required=True)
    record.add_argument('--hnf',type=Path,help='full organizer HNF for a new input')
    record.add_argument('--method',required=True)
    record.add_argument('--attribution',required=True)
    record.add_argument('--ideal-use',choices=['yes','no','mixed','unknown'],default='unknown')
    record.add_argument('--disposition',choices=['candidate','research','reference'],default='research')
    record.add_argument('--link',default='')
    record.add_argument('--note',default='')
    record.add_argument('--field',default='word',help='top-level signed JSON vector field')
    add = cmds.add_parser('sync',help='verify incoming entries, archive, rebuild database, index and manual ZIP')
    add.add_argument('files',nargs='*',type=Path,help='JSON/JSONL files or directories; defaults to inbox')
    harvest = cmds.add_parser('harvest',help='read signed results directly from the registered project producers')
    harvest.add_argument('root',type=Path,help='path to the plan-followthrough research directory')
    campaign = cmds.add_parser('sync-campaign',help='import an organizer campaign queue and reconcile dated public postings')
    campaign.add_argument('folder',type=Path)
    standings = cmds.add_parser('sync-standings',help='import dated public listings and check their signed vectors against registered inputs')
    standings.add_argument('folder',type=Path)
    standings.add_argument('--fixture-dir',type=Path,help='directory of organizer ideallatticedim{rank}index{index}seed{seed}.txt files')
    cmds.add_parser('rebuild',help='verify the hall archive and regenerate its standings and review kits')
    cmds.add_parser('rebuild-minima',help='rebuild the separate certified-minima database from its proof archive')
    cmds.add_parser('verify-minima',help='verify the separate certified-minima database and its proof archive')
    cmds.add_parser('verify',help='replay all exact HNF, norm, cutoff and file checks')
    summary = cmds.add_parser('summary', help='show a read-only census of the hall and proof databases')
    summary.add_argument('--gains', action='store_true', help='include same-input improvements over public postings')
    summary.add_argument('--theory', action='store_true', help='check archived tensor and residue reports against trial metadata')
    summary.add_argument('--mmap', action='store_true', help='request memory mapping of up to 128 MiB of the read-only Hall database')
    cmds.add_parser('queue',help='show pending Hooiwagen entries in advertised or previously posted dimensions')
    show = cmds.add_parser('list',help='list signed vector history')
    for key in ('rank','index','seed'):
        show.add_argument('--'+key,type=int)
    show.add_argument('--qualified',action='store_true')
    status = cmds.add_parser('record-status',help='record a confirmed manual organizer action')
    status.add_argument('id',help='full entry ID or unique prefix')
    status.add_argument('hall',choices=['Approx-SVP','SVP'])
    status.add_argument('status',choices=['submitted','accepted','declined','withdrawn'])
    status.add_argument('--date',required=True,help='actual date in YYYY-MM-DD form')
    status.add_argument('--receipt',required=True,help='organizer response/reference, excluding private contact details')
    args = parser.parse_args()
    home = args.store.resolve()
    if args.cmd == 'summary':
        from registry_summary import registry_summary
        print(registry_summary(home, gains=args.gains, theory=args.theory, mmap=args.mmap))
        return
    if args.cmd == 'queue':
        # Read a single published SQLite snapshot even during an archive rebuild.
        with closing(sqlite3.connect((home/DATABASE).as_uri()+'?mode=ro', uri=True)) as db:
            selected = db.execute("""
                SELECT hall, rank, idx, seed, q, source_sha, vector_file
                FROM strict_submission_comments
                WHERE dimension_origin IN ('download', 'posted')
                ORDER BY rank DESC, hall
            """)
            print('hall\trank\tindex\tseed\tsquared_length\tacquisition_source_sha256\tvector')
            for record in selected:
                print(*record, sep='\t')
        return
    if args.cmd == 'watch':
        from intake_watch import watch
        try:
            watch(home,args.interval)
        except KeyboardInterrupt:
            pass
        return
    with exclusive(home):
        if args.cmd in ('rebuild-minima', 'verify-minima'):
            from certified_minima import export_certified_minima, verify_certified_minima
            if args.cmd == 'rebuild-minima':
                counts = export_certified_minima(home)
                print(f"Rebuilt the certified-minima database for {counts['inputs']} fixtures.")
            else:
                counts = verify_certified_minima(home)
                print(f"Verified full-input minimum certificates on {counts['inputs']} fixtures.")
            return
        if args.cmd == 'add':
            source = args.file.resolve()
            doc = dict(index=args.index,seed=args.seed,method=args.method,attribution=args.attribution,
                       source=str(source),link=args.link,note=args.note,ideal_use=args.ideal_use,
                       disposition=args.disposition)
            if args.hnf:
                doc['hnf'] = str(args.hnf.resolve())
            if source.suffix == '.json':
                signed = json.loads(source.read_bytes())
                doc['word'] = signed[args.field]
                for key in ('q','squared','squared_norm'):
                    if key in signed:
                        doc['q'] = signed[key]
                        break
                if isinstance(signed.get('hnf'),str) and len(signed['hnf'])==64:
                    doc['hnf_sha'] = signed['hnf']
            else:
                doc['vector_file'] = str(source)
            added,obs = ingest(home,[(doc,source.parent,str(source))])
            rows,selected = refresh(home)
            print(f'{added} new vectors, {obs} new observations; {len(rows)} archived.')
            return
        if args.cmd == 'harvest':
            from sources import harvested
            rules = json.loads((home/'sources.json').read_bytes())
            docs = harvested(args.root.resolve(),rules,load_rows(home/LEDGER))
            added,obs = ingest(home,docs)
            rows,selected = refresh(home)
            print(f'{added} new vectors, {obs} new observations; {len(rows)} archived.')
            return
        if args.cmd == 'sync-standings':
            from campaign import snapshot
            folder = args.folder.resolve()
            snap = snapshot(folder)
            public = []
            known = {(r['index'],r['seed']) for r in load_rows(home/LEDGER)}
            missing = set()
            for p in snap['postings']:
                key = p['conductor'], p['seed']
                doc = dict(index=p['conductor'], seed=p['seed'], word=parse_vector(p['payload']),
                           q=p['raw_q'], source=str(folder/'priced.json'), method='Published organizer entry',
                           attribution=p['contestant'], ideal_use=p['structure'], disposition='reference',
                           link=p['solution'], observed=snap['halls'][p['track']]['saved_utc'],
                           note=f"Published {p['submitted']}. Original payload SHA-256 {p['payload_sha256']}.")
                if key not in known:
                    name = f"ideallatticedim{p['rank']}index{key[0]}seed{key[1]}.txt"
                    directory = (args.fixture_dir or folder / 'originals').resolve()
                    original = next((f for f in (directory/name,directory/(name+'.gz')) if f.is_file()), None)
                    if original is None:
                        missing.add(name)
                        continue
                    doc['hnf'] = str(original)
                    known.add(key)
                public.append((doc, folder, str(folder/'priced.json')))
            added, obs = ingest(home, public)
            captured = (dump(snap)+'\n').encode()
            atomic(home/'snapshots'/(digest(captured)+'.json.gz'),gzip.compress(captured,mtime=0))
            refresh(home)
            print(f"{len(snap['postings'])} public postings archived, {len(public)} HNF-checked; "
                  f"{added} new vectors, {obs} new observations.")
            if missing:
                print('For HNF verification, rerun sync-standings with --fixture-dir containing:')
                print('\n'.join(sorted(missing)))
            return
        if args.cmd == 'sync-campaign':
            from itertools import chain
            from archive_controls import control_documents
            from campaign import queue_documents, reference_and_result_documents, snapshot
            from supplement import supplement_documents
            folder = args.folder.resolve()
            captured = (dump(snapshot(folder))+'\n').encode()
            added,obs = ingest(home,chain(queue_documents(folder), supplement_documents(folder),
                                          reference_and_result_documents(folder), control_documents(folder)))
            path = home/'snapshots'/(digest(captured)+'.json.gz')
            if not path.exists():
                atomic(path,gzip.compress(captured,mtime=0))
            rows,sel = refresh(home)
            print(f'{added} new vectors, {obs} new observations; {len(rows)} archived.')
            return
        if args.cmd == 'sync':
            paths = args.files or [home/'inbox']
            added,obs = ingest(home,documents(paths))
            rows,selected = refresh(home)
            print(f'{added} new vectors, {obs} new observations; {len(rows)} archived, {len(selected)} packaged.')
            return
        rows = load_rows(home/LEDGER)
        if args.cmd in ('verify','rebuild'):
            n = audit(home,rows)
            if args.cmd == 'rebuild':
                refresh(home)
            print(f'Verified {len(rows)} distinct signed vectors against {n} complete organizer HNFs.')
        elif args.cmd == 'list':
            print('rank\tindex\tseed\tsquared_length\tmeets_approx\tdisposition\tentry_id')
            for r in rows:
                if any(getattr(args,k) is not None and getattr(args,k)!=r[k] for k in ('rank','index','seed')):
                    continue
                ok = int(r['q'])<=int(r['cutoff'])
                if args.qualified and not ok:
                    continue
                modes = ','.join(sorted({o['disposition'] for o in r['observations']}))
                print(r['rank'],r['index'],r['seed'],r['q'],int(ok),modes,r['id'],sep='\t')
        elif args.cmd == 'record-status':
            from datetime import date
            date.fromisoformat(args.date)
            hits = [r for r in rows if r['id'].startswith(args.id)]
            if len(hits)!=1 or not args.receipt.strip():
                raise ValueError('supply one uniquely identified vector and a nonempty receipt')
            event = dict(id=hits[0]['id'],hall=args.hall,status=args.status,recorded=args.date,receipt=args.receipt.strip())
            events = load_rows(home/EVENTS)
            if event not in events:
                events.append(event)
            atomic(home/EVENTS,row_bytes(events))
            refresh(home)


if __name__=='__main__':
    try:
        main()
    except (OSError,KeyError,TypeError,ValueError,sqlite3.Error) as exc:
        sys.exit(f'Registry error: {exc}')
