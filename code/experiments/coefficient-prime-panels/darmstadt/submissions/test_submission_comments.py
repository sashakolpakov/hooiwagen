from contextlib import closing
import gzip
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest

from certified_minima import SCHEMA
from hall_assessment import add_approx_replacement_windows, strict_display_cap
from submission_comments import REPOSITORY, PROOF_ARCHIVE, add_submission_comments, minimum_note


class SubmissionCommentsTest(unittest.TestCase):
    def test_svp_cutoff_and_full_input_proof_are_distinct(self):
        self.assertIn('No minimum certificate', minimum_note('3', None, 'SVP', '', False))
        self.assertEqual(minimum_note('3', None, 'Approx-SVP', '', False), '')
        low = 10**32
        self.assertIn('attains the certified minimum',
                      minimum_note(str(low), str(low), 'SVP', 'Bounded run.', False))
        self.assertIn('lower', minimum_note(str(low + 1), str(low), 'Approx-SVP',
                                             f'Squared norm {low + 1}.', False))
        self.assertEqual(minimum_note('15', '15', 'SVP', 'Certified squared minimum 15.', False), '')
        with self.assertRaisesRegex(ValueError, 'contradicts'):
            minimum_note(str(low - 1), str(low), 'SVP', '', True)

    def test_approx_replacement_windows_preserve_same_display_improvements(self):
        with closing(sqlite3.connect(':memory:')) as db:
            db.executescript("""
                CREATE TABLE inputs(hnf_sha TEXT PRIMARY KEY,rank,idx,seed);
                INSERT INTO inputs VALUES('blocked',84,129,6),('open',84,258,29),
                    ('display-tied',66,67,18),('boundary',66,67,19),('vacancy',80,165,0);
                CREATE TABLE hall_cutoffs(hnf_sha,svp_q_max,approx_q_max);
                INSERT INTO hall_cutoffs VALUES('blocked','6067784','7388531628'),
                    ('open','5982076','7286000000'),('display-tied','4829760','5000000000'),
                    ('boundary','4831394','6000000000'),('vacancy','5200000','7100000000');
                CREATE TABLE strict_slot_status(hall,rank,public_q,public_score);
                INSERT INTO strict_slot_status VALUES('Approx-SVP',84,'6053261',2460),
                    ('Approx-SVP',66,'4831396',2198),('Approx-SVP',80,NULL,NULL);
            """)
            add_approx_replacement_windows(db)
            rows = {name: tuple(values) for name,*values in db.execute("""
                SELECT hnf_sha,minimum_q,exact_max_q,display_max_q,exact_empty,display_empty
                FROM approx_replacement_windows
            """)}
            self.assertEqual(strict_display_cap(2460), 6049140)
            self.assertEqual(rows, {
                'blocked': ('6067785','6053260','6049140',1,1),
                'open': ('5982077','6053260','6049140',0,0),
                'display-tied': ('4829761','4831395','4829006',0,1),
                'boundary': ('4831395','4831395','4829006',0,1),
                'vacancy': ('5200001','7100000000','7100000000',0,0),
            })
            self.assertEqual(db.execute('SELECT count(*) FROM approx_replacement_obstructions').fetchone(), (3,))

    def test_timing_and_cutoff_comments_follow_the_verified_original_input(self):
        with tempfile.TemporaryDirectory() as folder, closing(sqlite3.connect(':memory:')) as db:
            home = Path(folder)
            db.executescript("""
                CREATE TABLE hall_cutoffs(hnf_sha,svp_q_max,approx_q_max);
                INSERT INTO hall_cutoffs VALUES('one','8','25'),('two','10','25'),('three','8','25');
                CREATE TABLE dimension_opportunities(hall,rank,dimension_origin);
                INSERT INTO dimension_opportunities VALUES('Approx-SVP',4,'download'),('SVP',4,'download');
                CREATE TABLE acquisition_reviews(entry_id,source_sha,PRIMARY KEY(entry_id,source_sha));
                INSERT INTO acquisition_reviews VALUES('opening','produced'),('other','different');
                CREATE TABLE strict_pending(entry_id,source_sha,supporting_sha,q,hall,rank);
                INSERT INTO strict_pending VALUES('opening','produced','measured','10','Approx-SVP',4),
                                                 ('other','different','unmeasured','10','SVP',4);
                CREATE TABLE benchmark_trials(hnf_sha,timing_sha,measured_cpu_s,case_wall_s,clock_scope);
                INSERT INTO benchmark_trials VALUES('one','measured',12.25,18.75,'Cold preparation and exact search.'),
                    ('two','measured',99,101,'Other fixture.'),('two','unrelated',9.25,10.75,'Other acquisition.');
            """)
            linked = 'a' * 64
            evidence = home / 'evidence'
            evidence.mkdir()
            for source in ('callback', 'different'):
                signed = json.dumps({'hnf_sha': 'one', 'run': {'result_sha': linked}}).encode()
                (evidence / f'{source}.gz').write_bytes(gzip.compress(signed))
            db.execute('INSERT INTO acquisition_reviews VALUES(?,?)', ('linked', 'callback'))
            db.execute('INSERT INTO strict_pending VALUES(?,?,?,?,?,?)',
                       ('linked', 'callback', 'plan', '10', 'Approx-SVP', 4))
            db.executemany('INSERT INTO benchmark_trials VALUES(?,?,?,?,?)', [
                ('one', linked, 32.25, 38.75, 'Whole cold run.'),
                ('two', linked, 95.25, 98.75, 'Other fixture.'),
            ])
            with closing(sqlite3.connect(home/'certified-minima.sqlite3')) as proofs:
                proofs.executescript(SCHEMA)
                minima = [('one',4,8,0,'9'), ('two',4,8,1,'10'), ('three',6,9,2,'26')]
                for sha, rank, index, seed, q in minima:
                    proofs.execute('INSERT INTO minima VALUES(?,?,?,?,?,NULL,?,?,?)',
                                   (sha,rank,index,seed,q,'witness','entry','[]'))
                    proofs.execute("""INSERT INTO certificates VALUES(
                        ?,?,'exact','producer',?,NULL,'witness','entry','[]','full_original_hnf',NULL,NULL,NULL)""",
                                   (sha+'-proof',sha,q))
                proofs.commit()
            observations = dict(method='Hooiwagen', attribution='Hooiwagen', ideal_use='yes',
                                disposition='candidate', source_group='project')
            rows = [
                dict(id='opening',hnf_sha='one', observations=[dict(observations,source_sha='produced')]),
                dict(id='linked',hnf_sha='one', observations=[dict(observations,source_sha='callback')]),
                dict(id='other',hnf_sha='two', observations=[dict(observations,source_sha='different',
                     form_note='Reviewed timing took 2.40 CPU seconds.')]),
            ]
            add_submission_comments(db, home, rows)
            found = db.execute("""SELECT hnf_sha,hall,scope,cutoff_q,minimum_q,certificate_id
                FROM certified_cutoff_comments ORDER BY hnf_sha,hall""").fetchall()
            self.assertEqual(found, [
                ('one','SVP','listed_dimension','8','9','one-proof'),
                ('three','Approx-SVP','generator_only','25','26','three-proof'),
                ('three','SVP','generator_only','8','26','three-proof'),
            ])
            self.assertTrue(db.execute("SELECT submission_comment FROM certified_cutoff_comments "
                                       "WHERE hnf_sha='three' LIMIT 1").fetchone()[0].startswith(
                                           'On generator-only index 9, seed 2,'))
            notes = dict(db.execute('SELECT entry_id,submission_comment FROM submission_comments'))
            self.assertIn('12.25 CPU seconds and 18.75 seconds elapsed', notes['opening'])
            self.assertIn('Cold preparation and exact search.', notes['opening'])
            self.assertIn('seed 0, the certified shortest squared norm is 9', notes['opening'])
            self.assertIn('which is 1 below the minimum', notes['opening'])
            self.assertIn('No vector on this input can qualify for SVP.', notes['opening'])
            self.assertNotIn('99 CPU seconds', notes['opening'])
            self.assertIn('Reviewed timing took 2.40 CPU seconds.',notes['other'])
            self.assertIn('attains the certified minimum',notes['other'])
            self.assertIn(REPOSITORY, notes['other'])
            self.assertEqual(notes['opening'].count(PROOF_ARCHIVE), 1)
            self.assertEqual(notes['other'].count(PROOF_ARCHIVE), 1)
            self.assertEqual(db.execute("""SELECT entry_id,certified_minimum_q,
                minimum_certificate_id,minimum_status FROM strict_submission_comments ORDER BY entry_id""").fetchall(), [
                ('linked','9','one-proof','above_minimum'),
                ('opening','9','one-proof','above_minimum'),
                ('other','10','two-proof','at_minimum')])
            self.assertEqual(db.execute("""SELECT submission_timing_sha FROM strict_submission_comments
                WHERE entry_id='opening'""").fetchone(), ('measured',))
            self.assertEqual(db.execute("""SELECT submission_timing_sha FROM strict_submission_comments
                WHERE entry_id='linked'""").fetchone(), (linked,))
            self.assertIn('32.25 CPU seconds and 38.75 seconds elapsed', notes['linked'])
