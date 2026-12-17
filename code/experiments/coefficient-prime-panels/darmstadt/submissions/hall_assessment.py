"""Compare signed archive results with public entries and catalogued dimensions."""
import csv
import gzip
import io
from collections import defaultdict
from math import factorial, isqrt

from verification import integer_root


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
        CREATE TABLE hall_cutoffs(hnf_sha TEXT PRIMARY KEY REFERENCES inputs, svp_q_max TEXT, approx_q_max TEXT);
        CREATE TABLE routed_entries(entry_id TEXT REFERENCES entries, source_group TEXT, hall TEXT,
                                    PRIMARY KEY(entry_id,source_group));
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
        CREATE TABLE generator_samples(hnf_sha TEXT PRIMARY KEY REFERENCES inputs,source_url TEXT,observed_utc TEXT);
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
                db.execute('INSERT INTO generator_samples VALUES(?,?,?)',
                           (r['hnf_sha256'],r['source_url'],r['observed_utc']))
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
    dimensions = sorted(offered | {p['rank'] for p in current})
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
                 r.entry_id AS review_entry_id,r.reason AS review_reason,e.vector_file AS review_vector_file
            FROM hall_dimensions a JOIN hall_dimensions b USING(hall,rank)
            LEFT JOIN offered_dimensions d USING(rank)
            LEFT JOIN review_candidates r USING(hall,rank)
            LEFT JOIN entries e ON e.id=r.entry_id
           WHERE a.source_group='project' AND b.source_group='public_derived';
        CREATE VIEW unlisted_local_results AS
          SELECT i.rank,i.idx,i.seed,r.hall,e.q,e.id,e.vector_file
            FROM routed_entries r JOIN entries e ON e.id=r.entry_id JOIN inputs i USING(hnf_sha)
           WHERE r.source_group='project' AND r.hall IN ('SVP','Approx-SVP')
             AND NOT EXISTS (SELECT 1 FROM hall_dimensions d WHERE d.rank=i.rank);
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
    dimensions = count('hall_dimensions', 'DISTINCT rank')
    lines = [
        '# Whole-list assessment', '',
        f"The database covers **{count('current_public_entries')} public postings** in {posted} dimensions. "
        f"The [Hooiwagen entry list](HOOIWAGEN-ENTRIES.csv) covers **{count('hooiwagen_entries')} distinct slots**. "
        'A strict win requires a lower squared length and a lower displayed score.', '',
        '[Local standings, highest rank first](LOCAL-STANDINGS.csv) · '
        '[Every public posting](ALL-POSTINGS.csv) · [Every dimension and hall](HALL-DIMENSIONS.csv) · '
        '[SQLite database](entries.sqlite3) · [All-run project archive](Darmstadt-Review.zip)', '',
        '| Hall | Postings | Occupied dimensions | Leaders beaten using project inputs | Leaders beaten using credited public inputs | Vacancies | Vacancies filled by Hooiwagen |',
        '|---|---:|---:|---:|---:|---:|---:|',
    ]
    for row in db.execute("""
        SELECT hall,sum(posting_count),sum(posting_count>0),sum(local_source='project' AND result='beats leader'),
               sum(local_source='public_derived' AND result='beats leader'),sum(posting_count=0),sum(result='fills vacancy')
        FROM local_standings GROUP BY hall ORDER BY hall"""):
        lines.append('| ' + ' | '.join(map(str,row)) + ' |')
    wins, fills = db.execute("""SELECT count(*) FILTER (WHERE result='beats leader'),
        count(*) FILTER (WHERE result='fills vacancy') FROM local_standings""").fetchone()
    lines.extend(['', f'The local standings improve **{wins}** published leaders and fill **{fills}** vacancies. '
                  'Each row identifies the official entrant and the credit for the local result. '
                  '[Public-vector source credits and review files](Darmstadt-Credited-Review.zip) · '
                  '[Alternate inputs for existing slots](ALTERNATE-INPUTS.csv)'])
    published, overlap, covered, slot_count = db.execute("""
        SELECT sum(hooiwagen_leads_on_public_hall),
               sum(hooiwagen_leads_on_public_hall AND hooiwagen_entry_id IS NOT NULL),
               sum(hooiwagen_leads_on_public_hall OR hooiwagen_entry_id IS NOT NULL), count(*)
        FROM dimension_standings""").fetchone()
    if published:
        lines.extend(['', f'Project entrants already lead **{published}** slots on the official halls. '
                      f'The pending list improves **{overlap}** of those existing leads. '
                      f'Together, posted leads and pending results cover **{covered} of {slot_count} slots**. '
                      'The dimension sheet identifies each published project lead.'])
    ties = list(db.execute("""
        SELECT DISTINCT hall,rank FROM exact_length_witnesses ORDER BY hall,rank"""))
    if ties:
        labels = ', '.join(f'{hall} rank {n}' for hall,n in ties)
        signed = count('exact_length_witnesses', 'DISTINCT entry_id')
        lines.extend(['', f'The database contains {signed} distinct signed vectors with shorter exact '
                      f'length and the same displayed score as the published leader at {labels}. '
                      'The organizer describes the comparison in terms of vector length. '
                      'Acceptance with an unchanged display is unconfirmed. '
                      '[Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/index.php) · '
                      '[One verified vector per tied-score slot](EXACT-LENGTH-TIES.csv)'])
    offered = count('offered_dimensions')
    if offered:
        sample_count = count('download_samples')
        lines.extend(['', f'The [organizer catalog](organizer-catalog/dimensions.csv) advertises {offered} dimensions. '
                      f'The union of its clickable downloads and the posted dimensions contains {dimensions} ranks. '
                      f'{dimensions-posted} catalog ranks have no posting in either hall.'])
        if sample_count:
            lines.append(f'The archived ZIP directories identify [{sample_count:,} sample inputs](organizer-catalog/indices.csv) by rank, index and seed.')
        outside = db.execute('SELECT DISTINCT rank FROM unlisted_local_results ORDER BY rank').fetchall()
        if outside:
            labels = ', '.join(str(n) for n, in outside)
            lines.extend(['', f'The archive also holds eligible-length local results at ranks {labels}. '
                          'These dimensions have neither an advertised download nor a posting in the snapshot. '
                          'Organizer acceptance is unconfirmed. They are recorded in the SQLite view '
                          '`unlisted_local_results` and excluded from the vacancy count.'])
    generator_count = count('generator_only_results')
    if generator_count:
        lines.append(f'The official generator returned the archived input bytes for '
                     f'**{generator_count} additional hall/dimension candidates** outside the coverage above. '
                     'Admission at these dimensions has no precedent in the captured standings. '
                     '[Generator-authenticated candidates](GENERATOR-ONLY.csv)')
    lines.extend(['', '## All-run project comparisons with individual public entries', '',
                  '| Hall | Posted entries beaten with a project vector in the same dimension | Of all postings, beaten on the identical index and seed |',
                  '|---|---:|---:|'])
    for hall, general, same in db.execute("""
        SELECT hall,sum(dimension_verdict='strict improvement'),sum(same_input_verdict='strict improvement')
        FROM hall_comparisons WHERE source_group='project' GROUP BY hall ORDER BY hall"""):
        lines.append(f'| {hall} | {general} | {same} |')
    lines.extend(['', 'Both columns require that the project vector qualifies for the same hall as the posting. '
                  'A dimension result can use another index or seed. Multiple postings may share a dimension. '
                  'Each posting has one CSV row with its signed vector path, entrant, date, score and comparison results.', '',
                  'Project entries have documented runs. Some use previously prepared inputs. The credited public-vector '
                  'group includes rotations and transfers between conductors. A transfer can beat a target hall score '
                  'while being longer than the published donor. The database preserves the source and attribution.', '',
                  'The organizer tests the SVP length cutoff first and the Approx cutoff second. A shortest-vector '
                  'proof settles that particular lattice. Another seed can still improve the dimension. '
                  '[Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/)', '',
                  '## All-run project archive, including stock-only outputs', '',
                  '| Hall | Rank | Index / seed | Public display | Project display | Squared length | Action |',
                  '|---|---:|---|---:|---:|---:|---|'])
    for hall,n,idx,seed,old,score,q,reason,path in db.execute("""
        SELECT hall,rank,review_index,review_seed,public_score,review_score,review_q,review_reason,review_vector_file
        FROM dimension_opportunities WHERE review_entry_id IS NOT NULL ORDER BY hall,rank"""):
        action = 'fill vacancy' if reason == 'vacant' else 'improve leader'
        lines.append(f"| {hall} | {n} | {idx} / {seed} | {old if old is not None else 'Vacant'} | {score:,} | "
                     f"[{int(q):,}]({path}) | {action} |")
    lines.extend(['', 'The dimension CSV also gives the shortest archived project result that routes to each hall. '
                  'A shorter research observation can differ from the designated manual entry.', '',
                  '## Capture dates', ''])
    for hall in HALLS:
        if hall in captures:
            _,sha,observed=captures[hall]
            lines.append(f'- {hall}, [{observed}](snapshots/{sha}.json.gz)')
    return ('\n'.join(lines)+'\n').encode()
