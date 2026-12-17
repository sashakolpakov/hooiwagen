"""Archive observed reader calls separately from preflight and missing runs."""
from collections import Counter, defaultdict
import base64
import csv
import gzip
import io
import json
from pathlib import Path
import re
from zipfile import ZipFile

from verification import digest

SOURCE = Path('benchmark-runs/2026-12-17/literal-hnf-reader')
READER = '498d9d2b385da84f6cfca4564f63e00e452cc8d8de7e5a7aee7727807e2c8d26'
SETUP_RECEIPT = 'd9897dfc939dfe3b1b0a00017619a12a9dfedee8c4fc05381a0f0a8bf5885022'


def count(value):
    if type(value) is not int or value < 0:
        raise ValueError(f'invalid reader count: {value!r}')
    return value


def add_reader_intake(db, home):
    """Install after hall assessment, including on stores without intake evidence."""
    db.execute("""CREATE TABLE reader_intake_fixtures(
        rank INTEGER NOT NULL, idx INTEGER NOT NULL, seed INTEGER NOT NULL,
        hnf_sha TEXT NOT NULL, reader_sha TEXT NOT NULL, cohort TEXT NOT NULL,
        mode TEXT NOT NULL, status TEXT NOT NULL, row_calls INTEGER NOT NULL,
        completed_row_calls INTEGER NOT NULL, output_count INTEGER NOT NULL,
        min_first_coefficient_bits INTEGER, rejected_row_calls INTEGER NOT NULL,
        source TEXT NOT NULL, rejections_json TEXT NOT NULL, preflight_rows INTEGER NOT NULL,
        PRIMARY KEY(rank,idx,seed))""")
    db.execute("""CREATE TABLE reader_catalog_members(
        rank INTEGER,idx INTEGER,seed INTEGER,member TEXT,wire_sha TEXT,mode TEXT,
        actual_invocations INTEGER,preflight_only_rows INTEGER,completed_rows INTEGER,
        signed_outputs INTEGER,new_invocations INTEGER,source_url TEXT,zip_sha256 TEXT,
        directory_sha256 TEXT,member_crc32 INTEGER,member_size INTEGER,
        PRIMARY KEY(rank,idx,seed),
        FOREIGN KEY(rank,idx,seed) REFERENCES reader_intake_fixtures(rank,idx,seed))""")
    db.execute("""CREATE TABLE reader_setup_diagnostics(
        reader_sha TEXT,native_sha TEXT,rank INTEGER,idx INTEGER,seed INTEGER,hnf_sha TEXT,
        basis_sha TEXT,cap TEXT,status TEXT,exit_code INTEGER,completed_searches INTEGER,
        output_count INTEGER,child_cpu_s REAL,wall_s REAL,receipt_sha TEXT,
        PRIMARY KEY(reader_sha,rank,idx,seed))""")
    folder = Path(home)/SOURCE
    if folder.is_dir():
        _load(db,folder)
        if (folder/'catalog-compatibility.csv.gz').exists() or (folder/'catalog-summary.json').exists():
            _load_catalog(db,Path(home),folder)
        if (folder/'closed-ball-check.json').is_file():
            _setup_diagnostics(db,folder/'closed-ball-check.json')
    db.execute("""CREATE VIEW reader_posting_coverage AS
        SELECT p.hall,p.position,p.snapshot_sha,p.rank,p.idx,p.seed,f.hnf_sha,f.reader_sha,
               f.cohort,f.mode,coalesce(f.status,'no receipt') AS status,f.row_calls,
               f.completed_row_calls,f.output_count,f.min_first_coefficient_bits,
               f.rejected_row_calls,f.source,f.rejections_json,f.preflight_rows
        FROM organizer_postings p JOIN active_captures USING(hall,snapshot_sha)
        LEFT JOIN reader_intake_fixtures f USING(rank,idx,seed)""")
    db.execute("""CREATE VIEW reader_slot_coverage AS
        WITH by_rank AS (
            SELECT rank,count(*) AS fixtures,sum(row_calls>0) AS actual_fixtures,
                sum(preflight_rows>0) AS preflight_fixtures,sum(preflight_rows) AS preflight_rows,
                sum(status='setup rejected') AS setup_rejected_fixtures,
                sum(row_calls) AS row_calls,sum(completed_row_calls) AS completed_row_calls,
                sum(output_count) AS output_count FROM reader_intake_fixtures GROUP BY rank
        ), by_hall AS (
            SELECT hall,rank,count(hnf_sha) AS matched_postings,
                   count(CASE WHEN row_calls>0 THEN 1 END) AS actual_postings
              FROM reader_posting_coverage GROUP BY hall,rank
        )
        SELECT d.hall,d.rank,d.posting_count,coalesce(h.matched_postings,0) AS matched_postings,
               coalesce(h.actual_postings,0) AS actual_postings,
               coalesce(b.fixtures,0) AS fixtures,coalesce(b.actual_fixtures,0) AS actual_fixtures,
               coalesce(b.preflight_fixtures,0) AS preflight_fixtures,
               coalesce(b.setup_rejected_fixtures,0) AS setup_rejected_fixtures,
               coalesce(b.row_calls,0) AS row_calls,coalesce(b.completed_row_calls,0) AS completed_row_calls,
               coalesce(b.output_count,0) AS output_count,coalesce(b.preflight_rows,0) AS preflight_rows
        FROM hall_dimensions d LEFT JOIN by_rank b USING(rank) LEFT JOIN by_hall h USING(hall,rank)
        WHERE d.source_group='project'""")


def _load(db, folder):
    summary = json.loads((folder/'summary.json').read_bytes())
    raw = gzip.decompress((folder/'fixtures.jsonl.gz').read_bytes())
    if summary['reader_sha256'] != READER or digest(raw) != summary['files']['fixtures.jsonl']:
        raise ValueError('reader source or decompressed fixture ledger digest mismatch')
    known = {(n,i,s): sha for n,i,s,sha in db.execute('SELECT rank,idx,seed,hnf_sha FROM inputs')}
    fresh = {}
    for item in summary['fresh_sources']:
        key = item['rank'],item['idx'],item['seed']
        fresh[key] = item['wire_sha']
    posted = set()
    posts = 0
    for hall, snapshot in summary['captures'].items():
        for row in db.execute('SELECT rank,idx,seed FROM organizer_postings WHERE hall=? AND snapshot_sha=?',
                              (hall,snapshot)):
            posts += 1
            posted.add(tuple(row))
    if posts != summary['postings'] or set(summary['captures']) != {'SVP','Approx-SVP'}:
        raise ValueError('reader capture and archived organizer posting counts disagree')

    grouped = defaultdict(Counter)
    dimensions = defaultdict(set)
    posted_rows = set()
    consumed_fresh = set()
    for line in raw.splitlines():
        r = json.loads(line)
        key = (r['rank'], r['idx'], r['seed'])
        sha, cohort, origin = r['wire_sha'], r['cohort'], r['source']
        if key in fresh:
            consumed_fresh.add(key)
        if ((key not in known and key not in fresh) or (key in known and sha != known[key])
                or (key in fresh and sha != fresh[key])):
            raise ValueError(f'reader fixture {key}: HNF differs from the archived input or download receipt')
        if cohort == 'posted':
            posted_rows.add(key)
        mode = r.get('mode', 'actual')
        calls = count(r['row_calls'])
        completed = count(r['completed_row_calls'])
        output = r['signed_outputs']
        if not isinstance(output,list):
            raise ValueError(f'reader fixture {key}: signed_outputs must be a list')
        if mode not in ('actual','preflight') or len(output) != completed:
            raise ValueError(f'reader fixture {key}: invalid mode or inconsistent signed output count')
        rejected = sum(count(reason['rows']) for reason in r['rejections'])
        if calls != rejected + completed or calls > key[0]:
            raise ValueError(f'reader fixture {key}: row calls disagree with completions and rejections')
        bits = r['min_first_coefficient_bits']
        if bits is not None:
            count(bits)
        if mode == 'preflight':
            if calls:
                raise ValueError(f'reader fixture {key}: preflight includes actual row calls')
            status = 'preflight only'
        elif not calls:
            if not r.get('setup_rejection'):
                raise ValueError(f'reader fixture {key}: missing reason for zero actual calls')
            status = 'setup rejected'
        elif not completed:
            status = 'reader rejected every attempted row'
        else:
            status = 'some row calls completed' if rejected else 'row calls completed'
        preflight_rows = count(r.get('preflight_rows', key[0] if mode == 'preflight' else 0))
        if calls + preflight_rows > key[0]:
            raise ValueError(f'reader fixture {key}: actual and preflight rows overlap')
        db.execute('INSERT INTO reader_intake_fixtures VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
                   (*key,sha,READER,cohort,mode,status,calls,completed,len(output),bits,rejected,origin,
                    json.dumps(r['rejections'] or r.get('setup_rejection', []),sort_keys=True),preflight_rows))
        grouped[cohort].update(fixtures=1,row_calls=calls,completed_row_calls=completed,signed_outputs=len(output))
        dimensions[cohort].add(key[0])
    if posted_rows != posted or consumed_fresh != set(fresh):
        raise ValueError('reader fixture ledger disagrees with the captured postings or new downloads')
    if set(grouped) != set(summary['cohorts']):
        raise ValueError('reader cohort list mismatch')
    for cohort, totals in grouped.items():
        totals['dimensions'] = len(dimensions[cohort])
        if any(summary['cohorts'][cohort][field] != number for field,number in totals.items()):
            raise ValueError(f'reader cohort {cohort}: totals disagree with fixture rows')


CATALOG_FIELDS = ('rank idx seed member wire_sha mode actual_invocations preflight_only_rows '
                  'completed_rows signed_outputs new_invocations source_url zip_sha256 '
                  'directory_sha256 member_crc32 member_size').split()
COUNT_FIELDS = CATALOG_FIELDS[6:11]


def _load_catalog(db, home, folder):
    summary = json.loads((folder/'catalog-summary.json').read_bytes())
    raw = gzip.decompress((folder/'catalog-compatibility.csv.gz').read_bytes())
    if digest(raw) != summary['files']['catalog-compatibility.csv']:
        raise ValueError('reader catalog CSV differs from summary digest')
    catalog = home/'organizer-catalog'
    dir_bytes = (catalog/'zip-directories.json.gz').read_bytes()
    pins = summary['pins']
    expected = {'reader':READER, 'catalog':digest(dir_bytes), 'indices':digest((catalog/'indices.csv').read_bytes()),
                'prior_calls':digest(gzip.decompress((folder/'fixtures.jsonl.gz').read_bytes()))}
    if any(pins[key] != value for key,value in expected.items()):
        raise ValueError('reader catalog provenance pins disagree with registry sources')
    dirs = json.loads(gzip.decompress(dir_bytes))
    offered = {(n,i,s):(member,url) for n,i,s,member,url in db.execute(
        'SELECT rank,idx,seed,member,archive_url FROM download_samples JOIN offered_dimensions USING(rank)')}
    original = {(n,i,s):(sha,calls,completed,outputs) for n,i,s,sha,calls,completed,outputs in db.execute(
        'SELECT rank,idx,seed,hnf_sha,row_calls,completed_row_calls,output_count FROM reader_intake_fixtures')}
    pinned = {}
    zip_hashes = {}
    totals = Counter({field:0 for field in COUNT_FIELDS})
    modes = Counter()
    wire_hashes = set()
    seen_keys = set()
    reader = csv.DictReader(io.StringIO(raw.decode('utf-8'), newline=''), strict=True)
    if reader.fieldnames != CATALOG_FIELDS:
        raise ValueError('unexpected reader catalog CSV header')
    for r in reader:
        key = tuple(int(r[name]) for name in ('rank','idx','seed'))
        n = key[0]
        member, url = r['member'], r['source_url']
        sha, zip_sha = r['wire_sha'], r['zip_sha256']
        if offered.get(key) != (member,url):
            raise ValueError(f'reader catalog {key}: member or download URL differs from organizer index')
        if not all(re.fullmatch('[0-9a-f]{64}',h) for h in (sha,zip_sha)):
            raise ValueError(f'reader catalog {key}: invalid wire or archive SHA-256')
        if zip_hashes.setdefault(n,zip_sha) != zip_sha:
            raise ValueError(f'reader catalog {key}: conflicting archive digests')
        if n not in pinned:
            raw_dir = base64.b64decode(dirs[str(n)],validate=True)
            with ZipFile(io.BytesIO(raw_dir)) as archive:
                pinned[n] = (digest(raw_dir), {m.filename:(m.CRC,m.file_size) for m in archive.infolist()})
        dir_sha, members = pinned[n]
        crc,size = members[member]
        if (r['directory_sha256'] != dir_sha or int(r['member_size']) != size
                or r['member_crc32'].lower() not in (str(crc),f'{crc:08x}',f'0x{crc:x}')):
            raise ValueError(f'reader catalog {key}: ZIP directory, CRC or size mismatch')
        nums = {field:count(int(r[field])) for field in COUNT_FIELDS}
        calls,preflight,completed,outputs,new = nums.values()
        if calls+preflight != n or outputs != completed or completed > calls:
            raise ValueError(f'reader catalog {key}: row accounting mismatch')
        mode = r['mode']
        modes[mode] += 1
        wire_hashes.add(sha)
        seen_keys.add(key)
        if mode == 'reused_verified_full_call_log':
            if (original.get(key) != (sha,calls,completed,outputs) or
                    new != 0 or preflight != 0 or calls != n):
                raise ValueError(f'reader catalog {key}: reused counts disagree with original call log')
        elif mode == 'new_first_call_remaining_preflight':
            if key in original or new != 1 or calls != 1:
                raise ValueError(f'reader catalog {key}: expected one new call on a fresh fixture')
            status = 'reader rejected attempted row' if completed == 0 else 'row call completed'
            db.execute('INSERT INTO reader_intake_fixtures VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
                       (*key,sha,READER,'catalog download','actual+preflight',status,calls,completed,
                        outputs,None,calls-completed,f'{url}#{member}','[]',preflight))
        else:
            raise ValueError(f'reader catalog {key}: unknown mode {mode!r}')
        db.execute('INSERT INTO reader_catalog_members VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
                   (*key,member,sha,mode,calls,preflight,completed,outputs,new,url,zip_sha,dir_sha,crc,size))
        totals.update(nums)
        totals['fixtures'] += 1
    totals['archives'] = len(pinned)
    totals['unique_wire_sha256'] = len(wire_hashes)
    totals['reused_prior_invocations'] = totals['actual_invocations'] - totals['new_invocations']
    if summary.get('complete') is True and seen_keys != set(offered):
        raise ValueError('complete reader catalog does not cover every advertised download sample')
    if dict(modes) != summary['modes']:
        raise ValueError('reader catalog mode totals disagree with fixture rows')
    if any(summary[field] != number for field,number in totals.items()):
        raise ValueError('reader catalog totals disagree with the audit summary')


def _setup_diagnostics(db, path):
    raw = path.read_bytes()
    if digest(raw) != SETUP_RECEIPT:
        raise ValueError('closed-ball setup receipt digest mismatch')
    report = json.loads(raw)
    for case in report['cases']:
        key = case['rank'],case['idx'],case['seed']
        hnf = db.execute('SELECT hnf_sha FROM inputs WHERE (rank,idx,seed)=(?,?,?)',key).fetchone()
        event = json.loads(case['stderr'].splitlines()[0])
        if (hnf is None or hnf[0] != case['wire_sha'] or event['input_sha256'] != hnf[0]
                or event['cap'] != case['cap'] or event['rank'] != key[0]
                or case['exit_code'] == 0 or case['stdout'].strip()
                or 'assert min(weights) > 0' not in case['stderr']):
            raise ValueError(f'closed-ball setup receipt disagrees with fixture or outcome: {key}')
        db.execute('INSERT INTO reader_setup_diagnostics VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
                   (report['worker_sha'],report['native_sha'],*key,hnf[0],case['basis_sha'],
                    str(case['cap']),'setup rejected',case['exit_code'],0,0,
                    case['child_cpu_s'],case['wall_s'],SETUP_RECEIPT))
