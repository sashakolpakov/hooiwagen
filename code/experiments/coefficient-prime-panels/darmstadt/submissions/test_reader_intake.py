import base64
import csv
import gzip
import io
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from reader_intake import add_reader_intake, CATALOG_FIELDS, READER, SOURCE
from verification import digest


class IntakeTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.home = Path(tmp.name)
        self.db = sqlite3.connect(':memory:')
        self.addCleanup(self.db.close)
        self.db.executescript("""
            CREATE TABLE inputs(rank,idx,seed,hnf_sha);
            CREATE TABLE organizer_postings(hall,position,snapshot_sha,rank,idx,seed);
            INSERT INTO organizer_postings VALUES ('SVP',1,'snap',2,4,0),
                ('SVP',2,'snap',2,4,0),('Approx-SVP',1,'snap',2,4,0);
            CREATE TABLE active_captures(hall,snapshot_sha);
            INSERT INTO active_captures VALUES('SVP','snap'),('Approx-SVP','snap');
            CREATE TABLE hall_dimensions(hall,rank,posting_count,source_group);
            INSERT INTO hall_dimensions VALUES('SVP',2,2,'project'),('Approx-SVP',2,1,'project');
        """)
        self.rows = []
        for seed,cohort in enumerate(('posted','new-download-vacancy','unposted-local-other')):
            sha = digest(f'fixture {seed}'.encode())
            self.rows.append(dict(cohort=cohort,rank=2,idx=4,seed=seed,wire_sha=sha,source='synthetic',
                                  row_calls=2 if seed == 0 else 0,completed_row_calls=0,signed_outputs=[],
                                  min_first_coefficient_bits=93 if seed == 0 else None,
                                  rejections=[dict(rows=2,exception='OverflowError')] if seed == 0 else []))
            if seed != 1:
                self.db.execute('INSERT INTO inputs VALUES(2,4,?,?)',(seed,sha))
        self.rows[1].update(mode='preflight')
        self.rows[2].update(mode='actual',setup_rejection='setup failed')

    def stage(self):
        folder = self.home/SOURCE
        folder.mkdir(parents=True)
        data = ('\n'.join(json.dumps(r) for r in self.rows)+'\n').encode()
        (folder/'fixtures.jsonl.gz').write_bytes(gzip.compress(data))
        summary = dict(reader_sha256=READER,files={'fixtures.jsonl':digest(data)},
                       captures={'Approx-SVP':'snap','SVP':'snap'},postings=3,
                       fresh_sources=[self.rows[1]],
                       cohorts={r['cohort']:dict(fixtures=1,dimensions=1,row_calls=r['row_calls'],
                                                 completed_row_calls=0,signed_outputs=0) for r in self.rows})
        (folder/'summary.json').write_text(json.dumps(summary))
        return folder

    def test_actual_fixture_join_and_deduplicated_slot_counts(self):
        self.stage()
        add_reader_intake(self.db,self.home)
        self.assertEqual(self.db.execute('SELECT count(*) FROM reader_posting_coverage WHERE row_calls=2').fetchone(),(3,))
        self.assertEqual(self.db.execute("""SELECT matched_postings,fixtures,actual_fixtures,
            preflight_fixtures,setup_rejected_fixtures,row_calls FROM reader_slot_coverage
            ORDER BY hall""").fetchall(),[(1,3,1,1,1,2),(2,3,1,1,1,2)])
        self.assertEqual(self.db.execute("SELECT status FROM reader_intake_fixtures WHERE seed=1").fetchone(),('preflight only',))

    def test_absent_evidence_never_implies_a_call(self):
        add_reader_intake(self.db,self.home)
        self.assertEqual(self.db.execute('SELECT count(*) FROM reader_intake_fixtures').fetchone(),(0,))
        self.assertEqual(self.db.execute('SELECT distinct status,row_calls FROM reader_posting_coverage').fetchall(),[('no receipt',None)])

    def test_corrupt_digest_fails(self):
        folder = self.stage()
        (folder/'fixtures.jsonl.gz').write_bytes(gzip.compress(b'{}\n'))
        with self.assertRaisesRegex(ValueError,'digest mismatch'):
            add_reader_intake(self.db,self.home)

    def test_missing_completions_fail(self):
        self.rows[0]['rejections'][0]['rows'] = 1
        self.stage()
        with self.assertRaisesRegex(ValueError,'completions and rejections'):
            add_reader_intake(self.db,self.home)

    def test_reported_hnf_must_match(self):
        self.rows[0]['wire_sha'] = self.rows[1]['wire_sha']
        self.stage()
        with self.assertRaisesRegex(ValueError,'HNF differs'):
            add_reader_intake(self.db,self.home)

    def catalog(self, bad_crc=False):
        folder = self.stage()
        self.db.executescript("""
            CREATE TABLE offered_dimensions(rank,archive_url);
            CREATE TABLE download_samples(rank,idx,seed,member);
            INSERT INTO offered_dimensions VALUES(2,'https://example.net/d2.zip');
        """)
        members = {'file0.txt':b'fixture 0','file3.txt':b'fixture 3'}
        stream = io.BytesIO()
        with ZipFile(stream,'w') as archive:
            for member,body in members.items():
                archive.writestr(member,body)
        raw = stream.getvalue()
        with ZipFile(stream) as archive:
            directory = raw[archive.start_dir:]
            stored = self.home/'organizer-catalog'
            stored.mkdir()
            dirs = {'2':base64.b64encode(directory).decode()}
            (stored/'zip-directories.json.gz').write_bytes(gzip.compress(json.dumps(dirs).encode()))
            text = io.StringIO()
            writer = csv.writer(text)
            writer.writerow(CATALOG_FIELDS)
            for seed, mode, calls, seen, new in ((0,'reused_verified_full_call_log',2,0,0),
                                                  (3,'new_first_call_remaining_preflight',1,1,1)):
                name = f'file{seed}.txt'
                info = archive.getinfo(name)
                self.db.execute('INSERT INTO download_samples VALUES(2,4,?,?)',(seed,name))
                writer.writerow((2,4,seed,name,digest(members[name]),mode,calls,seen,0,0,new,
                                 'https://example.net/d2.zip',digest(raw),digest(directory),
                                 'bad' if bad_crc else f'{info.CRC:08x}',info.file_size))
        payload = text.getvalue().encode()
        (folder/'catalog-compatibility.csv.gz').write_bytes(gzip.compress(payload))
        (stored/'indices.csv').write_bytes(b'test index bytes')
        pins = dict(reader=READER,catalog=digest((stored/'zip-directories.json.gz').read_bytes()),
                    indices=digest((stored/'indices.csv').read_bytes()),
                    prior_calls=digest(gzip.decompress((folder/'fixtures.jsonl.gz').read_bytes())))
        summary = dict(fixtures=2,actual_invocations=3,preflight_only_rows=1,completed_rows=0,
                       complete=True,archives=1,unique_wire_sha256=2,reused_prior_invocations=2,pins=pins,
                       modes={'reused_verified_full_call_log':1,'new_first_call_remaining_preflight':1},
                       signed_outputs=0,new_invocations=1,files={'catalog-compatibility.csv':digest(payload)})
        (folder/'catalog-summary.json').write_text(json.dumps(summary))

    def test_catalog_merges_full_logs_and_counts_new_calls_separately(self):
        self.catalog()
        add_reader_intake(self.db,self.home)
        self.assertEqual(self.db.execute("""SELECT count(*),sum(row_calls),sum(preflight_rows)
            FROM reader_intake_fixtures""").fetchone(), (4,3,3))
        self.assertEqual(self.db.execute('SELECT sum(new_invocations) FROM reader_catalog_members').fetchone(),(1,))

    def test_catalog_rejects_mismatched_member_crc(self):
        self.catalog(bad_crc=True)
        with self.assertRaisesRegex(ValueError,'CRC or size mismatch'):
            add_reader_intake(self.db,self.home)

    def test_complete_catalog_requires_each_advertised_member(self):
        self.catalog()
        self.db.execute("INSERT INTO download_samples VALUES(2,4,4,'file4.txt')")
        with self.assertRaisesRegex(ValueError,'every advertised download sample'):
            add_reader_intake(self.db,self.home)

    def test_separate_setup_receipt_requires_pinned_bytes(self):
        folder = self.stage()
        (folder/'closed-ball-check.json').write_bytes(b'{}')
        with self.assertRaisesRegex(ValueError,'closed-ball setup receipt digest mismatch'):
            add_reader_intake(self.db,self.home)


if __name__ == '__main__':
    unittest.main()
