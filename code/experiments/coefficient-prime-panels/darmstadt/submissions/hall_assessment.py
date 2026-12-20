"""Compare signed archive results with public entries and catalogued dimensions."""
import csv
import json
import gzip
import io
from collections import defaultdict
from math import factorial, isqrt

from verification import digest, integer_root


HALLS = ('SVP', 'Approx-SVP')
SOURCES = ('project', 'public_derived')
# Adjacent rationals enclosing pi. The exact integer tests below must agree.
PI_DIGITS = '314159265358979323846264338327950288419716939937510'


def svp_limit(n, determinant):
    """Largest eligible squared norm under the organizer's strict length cutoff."""
    if n == 1:
        return ((21 * determinant) ** 2 - 1) // 40**2
    if n % 2:
        return None  # The current cyclotomic inputs above degree one all have even rank.
    degree = n // 2
    scale = 10 ** (len(PI_DIGITS) - 1)
    numerator = (441 * scale)**degree * factorial(degree) * determinant
    pi_low = int(PI_DIGITS)
    low = integer_root(numerator // (400 * (pi_low + 1))**degree, degree)
    high = integer_root(numerator // (400 * pi_low)**degree, degree)
    return low if low == high else None


def provenance(observation):
    if observation['disposition'] == 'reference':
        return None
    if observation.get('source_group'):
        return observation['source_group']
    source = observation['source'].split('leaderboard-campaign/')[-1]
    if (source.startswith('paired-conductors/') or source in
            ('manual-queue.json', 'broad-result.json', 'units-result.json', 'divided-result.json')
            or observation['method'].startswith('Public-vector')):
        return 'public_derived'
    return 'project'


def display(q):
    return (isqrt(4*q) + 1) // 2


def strict_display_cap(score):
    """Return the greatest integer squared norm that displays below this score."""
    return score * (score - 1)


def add_approx_replacement_windows(db):
    """Price exact and displayed replacements on each archived original HNF."""
    db.execute("""CREATE TABLE approx_replacement_windows(
        hnf_sha TEXT PRIMARY KEY REFERENCES inputs, rank INTEGER NOT NULL,
        idx INTEGER NOT NULL, seed INTEGER NOT NULL, minimum_q TEXT NOT NULL,
        organizer_max_q TEXT NOT NULL, public_q TEXT, public_score INTEGER,
        exact_max_q TEXT NOT NULL, display_max_q TEXT NOT NULL,
        exact_empty INTEGER NOT NULL, display_empty INTEGER NOT NULL,
        routing_comment TEXT NOT NULL) WITHOUT ROWID""")
    for hnf,rank,index,seed,svp,approx,leader,score in db.execute("""
        SELECT i.hnf_sha,i.rank,i.idx,i.seed,h.svp_q_max,h.approx_q_max,s.public_q,s.public_score
        FROM inputs i JOIN hall_cutoffs h USING(hnf_sha)
        JOIN strict_slot_status s ON s.rank=i.rank AND s.hall='Approx-SVP'
        WHERE h.svp_q_max IS NOT NULL
    """):
        low, organizer = int(svp) + 1, int(approx)
        exact = organizer if leader is None else min(organizer, int(leader) - 1)
        rounded = exact if score is None else min(exact, strict_display_cap(score))
        comment = ''
        if exact < low:
            comment = (f'Index {index}, seed {seed} enters Approx-SVP at squared norm {low:,}. '
                       f'The upper bound for an exact improvement is {exact:,}. '
                       'This input has an empty Approx replacement interval.')
        elif rounded < low:
            comment = (f'Index {index}, seed {seed} enters Approx-SVP at squared norm {low:,}. '
                       f'A lower displayed score would require squared norm at most {rounded:,}. '
                       f'An exact improvement at the same displayed score can reach {exact:,}.')
        db.execute('INSERT INTO approx_replacement_windows VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)',
                   (hnf,rank,index,seed,str(low),str(organizer),leader,score,str(exact),str(rounded),
                    int(exact < low),int(rounded < low),comment))
    db.execute("""CREATE VIEW approx_replacement_obstructions AS
        SELECT * FROM approx_replacement_windows WHERE display_empty=1""")


def compare(word, q, score):
    if q is None:
        return 'vacant with local result' if word else 'vacant'
    if word is None:
        return 'no eligible result'
    local = int(word['q'])
    if local < q and display(local) < score:
        return 'strict improvement'
    if local < q:
        return 'shorter, display tied' if display(local) == score else 'shorter only'
    if local == q:
        return 'equal squared length'
    return 'longer'


def add_assessment(db, home, rows, captures, postings, review=()):
    """Keep exact score strings, provenance and signed entry IDs with all comparisons."""
    db.executescript("""
        CREATE TABLE hall_cutoffs(hnf_sha TEXT PRIMARY KEY REFERENCES inputs, svp_q_max TEXT, approx_q_max TEXT) WITHOUT ROWID;
        CREATE TABLE routed_entries(entry_id TEXT REFERENCES entries, source_group TEXT, hall TEXT,
                                    PRIMARY KEY(entry_id,source_group)) WITHOUT ROWID;
        CREATE TABLE hall_dimensions(hall TEXT,rank INTEGER,source_group TEXT,posting_count INTEGER,
            public_q TEXT,public_score INTEGER, entry_id TEXT REFERENCES entries,
            local_q TEXT,local_score INTEGER,local_index INTEGER,local_seed INTEGER,
            verdict TEXT, PRIMARY KEY(hall,rank,source_group));
        CREATE TABLE hall_comparisons(hall TEXT,position INTEGER,rank INTEGER,idx INTEGER,seed INTEGER,
            entrant TEXT,posting_url TEXT,public_q TEXT,public_score INTEGER,source_group TEXT,
            same_input_id TEXT REFERENCES entries,same_input_q TEXT,same_input_verdict TEXT,
            dimension_id TEXT REFERENCES entries,dimension_q TEXT,dimension_verdict TEXT,
            any_hall_input_id TEXT REFERENCES entries,any_hall_input_q TEXT,any_hall_verdict TEXT,
            PRIMARY KEY(hall,position,source_group));
        CREATE TABLE offered_dimensions(rank INTEGER PRIMARY KEY, archive_url TEXT NOT NULL);
        CREATE TABLE download_samples(rank INTEGER REFERENCES offered_dimensions,idx INTEGER,seed INTEGER,
            member TEXT, PRIMARY KEY(rank,idx,seed));
        CREATE TABLE archived_method_ranks(rank INTEGER PRIMARY KEY);
        CREATE TABLE generator_samples(hnf_sha TEXT PRIMARY KEY REFERENCES inputs,source_url TEXT,
            observed_utc TEXT,hall_scope TEXT NOT NULL);
        CREATE TABLE benchmark_trials(run TEXT,batch TEXT,rank INTEGER,idx INTEGER,seed INTEGER,
            outcome TEXT,scored_rows INTEGER,measured_cpu_s REAL,clock_scope TEXT,case_wall_s REAL,
            best_svp_q TEXT,best_approx_q TEXT,hnf_sha TEXT,timing_member TEXT,timing_sha TEXT,
            PRIMARY KEY(run,batch,idx,seed));
        CREATE TABLE review_candidates(hall TEXT,rank INTEGER, idx INTEGER,seed INTEGER,
            entry_id TEXT REFERENCES entries, q TEXT,score INTEGER,reason TEXT,
            PRIMARY KEY(hall,rank));
        CREATE TABLE active_captures(hall TEXT PRIMARY KEY, snapshot_sha TEXT NOT NULL,observed TEXT NOT NULL);
    """)
    catalog = home / 'organizer-catalog' / 'dimensions.csv'
    if catalog.is_file():
        with catalog.open(encoding='utf-8', newline='') as stream:
            db.executemany('INSERT INTO offered_dimensions VALUES(?,?)',
                           ((int(r['rank']), r['archive_url']) for r in csv.DictReader(stream)))
    samples = catalog.with_name('indices.csv')
    if samples.is_file():
        with samples.open(encoding='utf-8', newline='') as stream:
            db.executemany('INSERT INTO download_samples VALUES(?,?,?,?)',
                           ((int(r['rank']),int(r['idx']),int(r['seed']),r['member']) for r in csv.DictReader(stream)))
    generated = catalog.with_name('generated-inputs.csv')
    if generated.is_file():
        with generated.open(encoding='utf-8', newline='') as stream:
            for r in csv.DictReader(stream):
                ident = db.execute('SELECT rank,idx,seed FROM inputs WHERE hnf_sha=?',
                                   (r['hnf_sha256'],)).fetchone()
                if ident != tuple(int(r[k]) for k in ('rank','idx','seed')):
                    raise ValueError(f"Generator receipt disagrees with stored HNF {r['hnf_sha256']}")
                scope = r.get('hall_scope') or 'archive'
                if scope not in ('archive', 'online_verified'):
                    raise ValueError(f"Unrecognized generator source scope {scope!r}")
                if scope == 'online_verified' and r['source_url'] != (
                    'https://www.latticechallenge.org/ideallattice-challenge/generator.php'
                ):
                    raise ValueError('Direct generator samples require the organizer generator URL')
                db.execute('INSERT INTO generator_samples VALUES(?,?,?,?)',
                           (r['hnf_sha256'],r['source_url'],r['observed_utc'],scope))
    for inventory in sorted((home / 'benchmark-runs').glob('*/hooiwagen-readouts/dimension-coverage.csv')):
        raw = inventory.read_bytes()
        metadata = json.loads(inventory.with_name('dimension-coverage-sources.json').read_bytes())
        if digest(raw) != metadata['comparison_sha256']:
            raise ValueError(f'Changed archived method coverage inventory: {inventory}')
        for row in csv.DictReader(io.StringIO(raw.decode('utf-8'))):
            if row['method_attempt_evidence'] == 'present' and int(row['all_evidenced_inputs']) > 0:
                db.execute('INSERT OR IGNORE INTO archived_method_ranks VALUES(?)', (int(row['rank']),))
    for measurement in sorted((home/'benchmark-runs').glob('*/*.csv')):
        if measurement.name not in ('listed-164.csv', 'fresh-60.csv', 'hooiwagen-closed-ball.csv', 'hooiwagen-phase.csv'):
            continue
        with measurement.open(encoding='utf-8', newline='') as stream:
            for r in csv.DictReader(stream):
                n,index,seed = map(int,r['fixture'].split('-'))
                case_clock = 'case_cpu_s' in r
                db.execute('INSERT INTO benchmark_trials VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)', (
                    measurement.parent.name, r.get('batch','listed-164'),n,index,seed,r['status'],
                    int(r.get('scored_rows',r.get('returned_rows'))),
                    float(r['case_cpu_s'] if case_clock else r['solver_cpu_s']),
                    r.get('clock_scope', 'full case' if case_clock else 'solver'),float(r['case_wall_s']),
                    r['best_svp_band_q'] or None,r['best_approx_band_q'] or None,
                    r['hnf_sha256'],r['timing_member'],r['timing_sha256']))
    add_stock_free_trials(db, home)
    db.executemany('INSERT INTO active_captures VALUES(?,?,?)',
                   ((hall, sha, stamp) for hall, (_, sha, stamp) in captures.items()))
    db.executemany('INSERT INTO review_candidates VALUES(?,?,?,?,?,?,?,?)',
                   ((r['hall'],r['rank'],r['index'],r['seed'],r['id'],r['q'],
                     display(int(r['q'])),r['comparison']) for r in review))
    cutoffs = {}
    for sha, n, fixture, cap in db.execute('SELECT hnf_sha,rank,fixture,cutoff FROM inputs'):
        with gzip.open(home / fixture, 'rb') as stream:
            first = stream.readline().lstrip()
            determinant = int(first[2:].split(b']')[0].split()[0])
        small = svp_limit(n, determinant)
        db.execute('INSERT INTO hall_cutoffs VALUES(?,?,?)', (sha, str(small) if small is not None else None, cap))
        cutoffs[sha] = small, int(cap)

    current = [p for p in postings if p['snapshot_sha'] == captures[p['hall']][1]]
    by_dimension = defaultdict(list)
    for p in current:
        by_dimension[p['hall'],p['rank']].append(p)
    offered = {n for n, in db.execute('SELECT rank FROM offered_dimensions')}
    online = {n for n, in db.execute("""SELECT rank FROM generator_samples JOIN inputs USING(hnf_sha)
                                       WHERE hall_scope='online_verified'""")}
    dimensions = sorted(offered | {p['rank'] for p in postings} | online)
    best_input, best_dimension, unrestricted = {}, {}, {}
    # The first occurrence in increasing exact length is a minimizer in each group.
    for r in sorted(rows, key=lambda r: (int(r['q']),r['id'])):
        small, large = cutoffs[r['hnf_sha']]
        q = int(r['q'])
        if q > large:
            hall = 'outside'
        elif small is None:
            hall = 'undetermined'
        else:
            hall = 'SVP' if q <= small else 'Approx-SVP'
        for group in sorted({provenance(o) for o in r['observations']} - {None}):
            db.execute('INSERT INTO routed_entries VALUES(?,?,?)', (r['id'], group, hall))
            unrestricted.setdefault((r['index'],r['seed'],group),r)
            if hall in HALLS:
                best_input.setdefault((hall,r['index'],r['seed'],group),r)
                best_dimension.setdefault((hall,r['rank'],group),r)

    for n in dimensions:
        for hall in HALLS:
            if hall not in captures:
                continue
            posted = by_dimension[hall,n]
            q = min((int(p['q']) for p in posted), default=None)
            score = min((p['score'] for p in posted), default=None)
            for group in SOURCES:
                local = best_dimension.get((hall,n,group))
                values = ((local['id'], local['q'], display(int(local['q'])), local['index'],local['seed'])
                          if local else (None,)*5)
                db.execute('INSERT INTO hall_dimensions VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',
                           (hall,n,group,len(posted),str(q) if q is not None else None,score,
                            *values,compare(local,q,score)))
                for p in posted:
                    fixture = best_input.get((hall,p['idx'],p['seed'],group))
                    any_hall = unrestricted.get((p['idx'],p['seed'],group))
                    result = []
                    for item in (fixture,local,any_hall):
                        result.extend((item['id'] if item else None,item['q'] if item else None,
                                       compare(item,int(p['q']),p['score'])))
                    db.execute('INSERT INTO hall_comparisons VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
                               (hall,p['position'],n,p['idx'],p['seed'],p['entrant'],p['url'],p['q'],
                                p['score'],group,*result))
    db.executescript("""
        CREATE VIEW current_public_entries AS
          SELECT p.hall,p.position,p.rank,p.idx,p.seed,p.entrant,p.submitted,p.score AS public_score,
                 p.q AS public_q,p.structure,p.url AS public_url,p.matched_entry_id AS public_entry_id,
                 e.vector_file AS public_vector_file,p.payload_sha,p.snapshot_sha,p.observed,
                 CASE WHEN e.id IS NULL THEN 'awaiting HNF' ELSE 'verified' END AS public_membership,
                 (p.score=leader.public_score AND p.q=leader.public_q) AS is_dimension_leader,
                 a.same_input_verdict AS project_on_same_input,a.same_input_q AS project_same_input_q,
                 a.same_input_id AS project_same_input_id,a.dimension_verdict AS project_in_dimension,
                 a.dimension_q AS project_dimension_q,a.dimension_id AS project_dimension_id,
                 b.same_input_verdict AS derived_on_same_input,b.same_input_q AS derived_same_input_q,
                 b.same_input_id AS derived_same_input_id,b.dimension_verdict AS derived_in_dimension,
                 b.dimension_q AS derived_dimension_q,b.dimension_id AS derived_dimension_id,
                 a.any_hall_verdict AS project_on_same_input_either_hall,
                 a.any_hall_input_q AS project_same_input_either_hall_q,
                 r.entry_id AS dimension_review_entry_id,r.score AS dimension_review_score
            FROM organizer_postings p JOIN active_captures USING(hall,snapshot_sha)
            JOIN hall_comparisons a USING(hall,position)
            JOIN hall_comparisons b USING(hall,position)
            JOIN hall_dimensions leader ON leader.hall=p.hall AND leader.rank=p.rank AND leader.source_group='project'
            LEFT JOIN entries e ON e.id=p.matched_entry_id
            LEFT JOIN review_candidates r ON r.hall=p.hall AND r.rank=p.rank
           WHERE a.source_group='project' AND b.source_group='public_derived';
        CREATE VIEW dimension_opportunities AS
          SELECT a.hall,a.rank,d.archive_url,a.posting_count,a.public_score,a.public_q,
                 a.verdict AS project_verdict,a.local_score AS project_score,a.local_q AS project_q,
                 a.local_index AS project_index,a.local_seed AS project_seed,a.entry_id AS project_entry_id,
                 b.verdict AS derived_verdict,b.local_score AS derived_score,b.local_q AS derived_q,
                 b.entry_id AS derived_entry_id,
                 r.idx AS review_index,r.seed AS review_seed,r.q AS review_q,r.score AS review_score,
                 r.entry_id AS review_entry_id,r.reason AS review_reason,e.vector_file AS review_vector_file,
                 CASE WHEN d.rank IS NOT NULL THEN 'download'
                      WHEN EXISTS (SELECT 1 FROM organizer_postings p WHERE p.rank=a.rank) THEN 'posted'
                      ELSE 'online_generator' END AS dimension_origin
            FROM hall_dimensions a JOIN hall_dimensions b USING(hall,rank)
            LEFT JOIN offered_dimensions d USING(rank)
            LEFT JOIN review_candidates r USING(hall,rank)
            LEFT JOIN entries e ON e.id=r.entry_id
           WHERE a.source_group='project' AND b.source_group='public_derived';
        CREATE VIEW unlisted_local_results AS
          SELECT i.rank,i.idx,i.seed,r.hall,e.q,e.id,e.vector_file
            FROM routed_entries r JOIN entries e ON e.id=r.entry_id JOIN inputs i USING(hnf_sha)
           WHERE r.source_group='project' AND r.hall IN ('SVP','Approx-SVP')
             AND NOT EXISTS (SELECT 1 FROM offered_dimensions d WHERE d.rank=i.rank)
             AND NOT EXISTS (SELECT 1 FROM organizer_postings p WHERE p.rank=i.rank);
        CREATE VIEW generator_only_results AS
          WITH ranked AS (
              SELECT u.*,g.hnf_sha,g.source_url,g.observed_utc,
                     row_number() OVER (PARTITION BY u.hall,u.rank
                         ORDER BY length(u.q),u.q,u.id) AS choice
              FROM unlisted_local_results u JOIN entries e ON e.id=u.id
              JOIN generator_samples g ON g.hnf_sha=e.hnf_sha
              WHERE NOT EXISTS (SELECT 1 FROM submission_events s WHERE s.entry_id=u.id)
          )
          SELECT r.hall,r.rank,r.idx,r.seed,r.q,r.id,r.vector_file,r.hnf_sha,r.source_url,r.observed_utc
          FROM ranked r WHERE r.choice=1;
        PRAGMA user_version=3;
    """)


def add_stock_free_trials(db, home):
    """Index measured searches, independently of signed-word admission."""
    roots = home.glob('benchmark-runs/*/stock-free-hall')
    for root in sorted(roots):
        measured = sorted(root.glob('*.json')) + sorted((root/'attempts').glob('*.json'))
        official = {sha:(rank,idx,seed) for sha,rank,idx,seed in db.execute('SELECT hnf_sha,rank,idx,seed FROM inputs')}
        receipts = {}
        for path in measured:
            raw = path.read_bytes()
            data = json.loads(raw)
            if 'hnf_sha' not in data or 'basis_sha' not in data:
                continue
            ident = data['hnf_sha']
            rank, index, seed = (int(data[k]) for k in ('rank','index','seed'))
            if official.get(ident) != (rank,index,seed):
                raise ValueError(f'Unregistered basis fixture in {path}')
            receipts[digest(raw)] = (path, data, ident, rank, index, seed)
        for sha, (path,data,ident,rank,index,seed) in receipts.items():
            if 'attempts' in data:
                parent = receipts.get(data['prep_receipt_sha'])
                if parent is None:
                    raise ValueError(f'Missing stock-free preparation receipt for {path}')
                prep = parent[1]
                if prep['hnf_sha'] != ident or prep['basis_sha'] != data['basis_sha']:
                    raise ValueError(f'Wrong stock-free preparation receipt for {path}')
                words = [item['q'] for item in data['attempts'] if 'word' in item]
                best = {
                    'SVP': min((q for q in words if q <= prep['svp_q_max']), default=None),
                    'Approx-SVP': min((q for q in words if prep['svp_q_max'] < q <= prep['approx_q_max']), default=None),
                }
                cpu, wall, scope = data['CPU'], data['wall'], 'pruned search only'
                if 'outer_suffix' in data:
                    scope = 'guarded exact suffix fiber and signed-return checks'
                status = 'signed return' if words else 'no signed return in bounded search'
                scored = len(words)
            else:
                best = {k: v['q'] for k,v in data['best'].items()}
                scored = data.get('basis_rank', rank)
                cpu, wall = data['full_cpu'], data['full_wall']
                scope = 'HNF preparation and phase search'
                if data.get('resumed_frame'):
                    scope = 'phase search resumed on precomputed HNF frame'
                if 'parent_sha' in data:
                    parent = receipts.get(data['parent_sha'])
                    if parent is None or parent[1]['hnf_sha'] != ident or parent[1]['basis_sha'] != data['input_basis_sha']:
                        raise ValueError(f'Missing or wrong refinement parent for {path}')
                    scope = 'basis refinement and phase search'
                status = 'completed phase search'
                if data.get('phase_scanned') is False:
                    scope = ('basis refinement and raw-row checks' if 'parent_sha' in data
                             else 'HNF preparation and raw-row checks')
                    status = 'checked frame with phase readout deferred'
                if data.get('selected_snapshot') == 'physical_incumbent':
                    if data.get('observer_stop') == 'exact qualifying snapshot':
                        scope = 'projected tours through an exactly checked qualifying snapshot'
                        status = 'signed return before observer stop'
                    else:
                        scope = 'projected tours with retained physical words and terminal comparison'
                if data.get('selected_snapshot') == 'physical_outside_incumbent':
                    scope = 'projected tours and exact checks on the retained above-cutoff frame'
                if 'band_readout_scope' in data:
                    scope = 'band-restricted exact coefficient-phase readout'

            db.execute('INSERT INTO benchmark_trials VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)', (
                root.parent.name, 'hooiwagen-stock-free/'+path.stem,rank,index,seed,status,scored,
                cpu,scope,wall,best.get('SVP'),best.get('Approx-SVP'),ident,
                str(path.relative_to(root.parent)),sha))


def csv_report(db, table, order):
    cursor = db.execute(f'SELECT * FROM {table} ORDER BY {order}')
    out = io.StringIO(newline='')
    writer = csv.writer(out, lineterminator='\n')
    writer.writerow([v[0] for v in cursor.description])
    writer.writerows(cursor)
    return out.getvalue().encode()


def summary_report(db, captures):
    def count(table, column='*'):
        return db.execute(f'SELECT count({column}) FROM {table}').fetchone()[0]

    posted = count('current_public_entries', 'DISTINCT rank')
    dimensions, pending, examples, example_ranks = db.execute("""
        SELECT count(DISTINCT rank) FILTER (WHERE dimension_origin IN ('download','posted')),
               count(pending_entry_id) FILTER (WHERE dimension_origin IN ('download','posted')),
               count(pending_entry_id) FILTER (WHERE dimension_origin='online_generator'),
               count(DISTINCT rank) FILTER (WHERE dimension_origin='online_generator' AND pending_entry_id IS NOT NULL)
        FROM strict_slot_status JOIN dimension_opportunities USING(hall,rank)""").fetchone()
    previous = count('native_candidates')
    excluded_previous = db.execute("""
        SELECT count(*) FROM native_candidates n
        JOIN method_credit m USING(entry_id)
        JOIN acquisition_reviews a ON (a.entry_id,a.source_sha)=(n.entry_id,m.source_sha)
        WHERE a.status='stock_in_chain'""").fetchone()[0]
    tested = db.execute("""SELECT count(DISTINCT rank) FROM dimension_standings
                           WHERE rank_trial_documented AND dimension_origin IN ('download','posted')""").fetchone()[0]
    lines = [
        '# Hooiwagen hall campaign', '',
        f'**{pending} pending Hooiwagen-only {"entry" if pending == 1 else "entries"} across {dimensions*2} dimension-and-hall slots.** '
        'The count covers dimensions advertised for download or posted in either hall. '
        'A counted entry requires a reviewed acquisition from the organizer input through basis preparation '
        'and final vector search. Each hall uses its own entry cutoff and dimension leader.', '',
        '| Hall | Occupied dimensions | Vacant dimensions | Replacements ready | Fills ready |',
        '|---|---:|---:|---:|---:|',
    ]
    for hall in HALLS:
        occupied, vacant, wins, fills = db.execute("""
            SELECT count(*) FILTER (WHERE s.posting_count>0), count(*) FILTER (WHERE s.posting_count=0),
                   count(*) FILTER (WHERE pending_comparison IN ('strict','shorter_exact_display_tied')),
                   count(*) FILTER (WHERE pending_comparison='vacant')
            FROM strict_slot_status s JOIN dimension_opportunities USING(hall,rank)
            WHERE hall=? AND dimension_origin IN ('download','posted')""", (hall,)).fetchone()
        lines.append(f'| {hall} | {occupied} | {vacant} | {wins} | {fills} |')
    lines.extend(['', '[Ready entries](Darmstadt-Review.zip) · [Every dimension and hall](HALL-DIMENSIONS.csv) · '
                  '[Hall database](entries.sqlite3)', '',
                  '## Hooiwagen-only comparisons with individual postings', '',
                  'The [posting sheet](ALL-POSTINGS.csv) counts each public entry once. '
                  'Several postings can belong to one dimension. The two shorter counts overlap. '
                  'Use the table above for the number of eligible replacements.', '',
                  '| Hall | Postings | Compared on same input | Shorter on same input | Shorter in dimension |',
                  '|---|---:|---:|---:|---:|'])
    for hall, total, compared, same, dimension in db.execute("""
            SELECT hall, count(*), count(strict_same_input_entry_id),
                   count(*) FILTER (WHERE strict_same_input_verdict='shorter'),
                   count(*) FILTER (WHERE strict_dimension_verdict='shorter')
            FROM posting_campaign_standings GROUP BY hall ORDER BY hall DESC"""):
        lines.append(f'| {hall} | {total} | {compared} | {same} | {dimension} |')
    lines.extend(['', 'Both comparisons use exact squared lengths within the same hall. '
                  'The first requires the identical organizer basis. The second allows another '
                  'index or seed at that dimension.', '',
                  '## Archived acquisitions', '',
                  f'The [acquisition archive](STRICT-CAMPAIGN.csv) also holds {examples} teaching examples '
                  f'across {example_ranks} unlisted dimensions. These are excluded from both review packages and vacancy counts.', '',
                  f'The earlier tally selected {previous} candidates with a documented Hooiwagen stage. '
                  f'For {excluded_previous} of those selections the producing run used stock in its acquisition chain. '
                  'A different independently documented acquisition of the same vector can qualify on its own evidence. '
                  '[Acquisition reviews](acquisition-reviews.tsv) · [Historical candidates and signed receipts](HOOIWAGEN-ENTRIES.csv)', '',
                  f'The earlier run inventory documented at least one Hooiwagen stage in {tested} of {dimensions} dimensions. '
                  f'It contained no project-method trial for the other {dimensions-tested}. '
                  'That coverage figure includes runs on prepared bases.', ''])
    checked, calls, finished, outputs = db.execute("""
        SELECT count(*), coalesce(sum(row_calls),0), coalesce(sum(completed_row_calls),0),
               coalesce(sum(output_count),0) FROM reader_intake_fixtures""").fetchone()
    if checked:
        postings = count('reader_posting_coverage', 'hnf_sha')
        lines.extend(['## Direct runs on the organizer input', '',
                      f'The unchanged phase reader has input receipts for {checked:,} fixtures, '
                      f'including those behind {postings} public postings. The records report {calls:,} actual row calls, '
                      f'{finished:,} completed row calls and {outputs:,} signed outputs. '
                      'Each fixture is counted once even if entrants used it more than once. '
                      'The reader accepts signed 64-bit coefficients. A conversion failure ends the call before the search.', '',
                      '[Per-posting outcomes](ALL-POSTINGS.csv) · [Reader receipts](benchmark-runs/2026-12-17/literal-hnf-reader/summary.json)', ''])
    samples, archives, new_calls, preflight = db.execute("""
        SELECT count(*),count(DISTINCT rank),coalesce(sum(new_invocations),0),
               coalesce(sum(preflight_only_rows),0) FROM reader_catalog_members""").fetchone()
    if samples:
        lines.extend([f'The download audit covers {samples:,} seed-zero fixtures in {archives} advertised dimensions. '
                      f'It made {new_calls:,} additional calls and checked the input range of {preflight:,} other rows '
                      'without invoking the reader on them. Previously exercised rows retain their original measurements. '
                      '[Download audit](benchmark-runs/2026-12-17/literal-hnf-reader/catalog-summary.json)', ''])
    diagnostics = list(db.execute('SELECT rank,idx,seed FROM reader_setup_diagnostics ORDER BY rank,idx,seed'))
    stock_free = db.execute("""SELECT count(*), count(DISTINCT rank) FROM benchmark_trials
                            WHERE batch GLOB ? AND rank IN (SELECT rank FROM dimension_opportunities
                            WHERE dimension_origin IN ('download','posted'))""",('hooiwagen-stock-free/*',)).fetchone()
    if stock_free[0]:
        lines.extend([f'The stock-free acquisition archive records {stock_free[0]} measured trials '
                      f'across {stock_free[1]} listed dimensions. These are separate from the original raw-reader failures. '
                      'See the signed outputs, capped searches and preparation receipts in the '
                      '[stock-free runs](benchmark-runs/2026-12-17/stock-free-hall/README.md).', ''])
    if diagnostics:
        cases = ', '.join(f'{rank}/{idx}/{seed}' for rank,idx,seed in diagnostics)
        lines.extend([f'The separate closed-ball worker also stopped during preparation on rank/index/seed {cases}. '
                      '[Worker results](benchmark-runs/2026-12-17/literal-hnf-reader/closed-ball-check.json)', ''])
    derived = count('hooiwagen_entries', "CASE WHEN local_source='public_derived' THEN 1 END")
    lines.extend(['', '## Public comparisons and source credit', '',
                  f'The capture contains **{count("current_public_entries")} public postings** in {posted} dimensions. '
                  'The historical displayed-score comparisons require improvement in both length and display. '
                  f'There are **{derived} additional selected comparisons** using transformations of published vectors. '
                  'Each carries the original entrant’s credit. [Full credited standings](HOOIWAGEN-ENTRIES.csv) · '
                  '[Every posting](ALL-POSTINGS.csv) · [All-run comparisons including stock](STANDINGS.md)'])
    ties = list(db.execute("""
        SELECT DISTINCT hall,rank FROM exact_length_witnesses ORDER BY hall,rank"""))
    if ties:
        labels = ', '.join(f'{hall} rank {n}' for hall,n in ties)
        signed = count('exact_length_witnesses', 'DISTINCT entry_id')
        lines.extend(['', f'The database contains {signed} distinct signed vectors with shorter exact '
                      f'length and the same displayed score as the published leader at {labels}. '
                      'The organizer describes the comparison in terms of vector length. '
                      'The active queue uses exact lengths and labels a display tie when the acquisition qualifies. '
                      '[Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/index.php) · '
                      '[One verified vector per tied-score slot](EXACT-LENGTH-TIES.csv)'])
    offered = count('offered_dimensions')
    if offered:
        sample_count = count('download_samples')
        lines.extend(['', f'The [organizer catalog](organizer-catalog/dimensions.csv) advertises {offered} dimensions. '
                      f'The union of its clickable downloads and historically posted dimensions contains {dimensions} ranks. '
                      f'{dimensions-posted} of those ranks have no current posting in either hall.'])
        if sample_count:
            lines.append(f'The archived ZIP directories identify [{sample_count:,} sample inputs](organizer-catalog/indices.csv) by rank, index and seed.')
        outside = db.execute('''SELECT DISTINCT rank FROM unlisted_local_results u
            WHERE NOT EXISTS (SELECT 1 FROM dimension_opportunities d WHERE d.rank=u.rank)
            ORDER BY rank''').fetchall()
        if outside:
            labels = ', '.join(str(n) for n, in outside)
            lines.extend(['', f'The archive also holds eligible-length local results at ranks {labels}. '
                          'These dimensions have neither an advertised download nor a posting in the snapshot. '
                          'They are recorded in the SQLite view '
                          '`unlisted_local_results` and excluded from the vacancy count.'])
    generator_count = count('generator_only_results')
    if generator_count:
        lines.append(f'The [generator archive](GENERATOR-ONLY.csv) records {generator_count} hall and dimension '
                     'combinations for teaching. [Original input receipts](organizer-catalog/generated-inputs.csv)')
    lines.extend(['', '[Original trial inventory](benchmark-runs/2026-12-17/hooiwagen-readouts/dimension-coverage.csv) · '
                  '[Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/) · '
                  '[Separate certified-minima database](certified-minima.sqlite3)', '', '## Capture dates', ''])
    for hall in HALLS:
        if hall in captures:
            _,sha,observed=captures[hall]
            lines.append(f'- {hall}, [{observed}](snapshots/{sha}.json.gz)')
    return ('\n'.join(lines)+'\n').encode()
