from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile
import unittest

from certified_minima import SCHEMA
from submission_comments import REPOSITORY, add_submission_comments


class SubmissionCommentsTest(unittest.TestCase):
    def test_timing_and_cutoff_comments_follow_the_verified_original_input(self):
        with tempfile.TemporaryDirectory() as folder, closing(sqlite3.connect(':memory:')) as db:
            home = Path(folder)
            db.executescript("""
                CREATE TABLE hall_cutoffs(hnf_sha,svp_q_max,approx_q_max);
                INSERT INTO hall_cutoffs VALUES('one','8','25'),('two','9','25'),('three','8','25');
                CREATE TABLE dimension_opportunities(rank);
                INSERT INTO dimension_opportunities VALUES(4);
                CREATE TABLE acquisition_reviews(entry_id,source_sha,PRIMARY KEY(entry_id,source_sha));
                INSERT INTO acquisition_reviews VALUES('opening','produced'),('other','different');
                CREATE TABLE strict_pending(entry_id,source_sha,supporting_sha,q);
                INSERT INTO strict_pending VALUES('opening','produced','measured','10'),
                                                 ('other','different','unmeasured','10');
                CREATE TABLE benchmark_trials(hnf_sha,timing_sha,measured_cpu_s,case_wall_s,clock_scope);
                INSERT INTO benchmark_trials VALUES('one','measured',12.25,18.75,'Cold preparation and exact search.'),
                    ('two','measured',99,101,'Other fixture.'),('two','unrelated',9.25,10.75,'Other acquisition.');
            """)
            with closing(sqlite3.connect(home/'certified-minima.sqlite3')) as proofs:
                proofs.executescript(SCHEMA)
                minima = [('one',4,8,0,'9'), ('two',4,8,1,'9'), ('three',6,9,2,'26')]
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
            self.assertEqual(notes['other'],f'Reviewed timing took 2.40 CPU seconds. Hooiwagen repository {REPOSITORY}')
            self.assertEqual(db.execute("""SELECT submission_timing_sha FROM strict_submission_comments
                WHERE entry_id='opening'""").fetchone(), ('measured',))
