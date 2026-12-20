import gzip
import hashlib
import io
from contextlib import closing, redirect_stdout
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch

import registry


class RegistrySummaryTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.store = Path(temp.name) / 'test store #1'
        self.store.mkdir()
        with closing(sqlite3.connect(self.store / 'entries.sqlite3')) as db:
            db.executescript("""
                CREATE TABLE entries(id,hnf_sha,q);
                INSERT INTO entries VALUES ('+alpha','H1','5'), ('-alpha','H1','5'), ('beta','H2','10');
                CREATE TABLE observations(source_sha);
                INSERT INTO observations VALUES ('s1'),('s1'),('s2');
                CREATE TABLE benchmark_trials(hnf_sha,timing_sha,measured_cpu_s,case_wall_s);
                INSERT INTO benchmark_trials VALUES ('H1','t1',1,2),('H1','t1',1,3),('H3','t2',NULL,NULL);
                ALTER TABLE benchmark_trials ADD COLUMN rank;
                ALTER TABLE benchmark_trials ADD COLUMN batch;
                ALTER TABLE benchmark_trials ADD COLUMN best_svp_q;
                ALTER TABLE benchmark_trials ADD COLUMN best_approx_q;
                CREATE TABLE dimension_opportunities(hall,rank,dimension_origin);
                INSERT INTO dimension_opportunities VALUES ('SVP',52,'posted'),('SVP',160,'download'),
                                                           ('Approx-SVP',160,'download');
                CREATE TABLE strict_slot_status(hall,rank,posting_count,pending_comparison,pending_entry_id);
                CREATE TABLE strict_qualified(hall,rank,entry_id);
                INSERT INTO strict_qualified VALUES ('SVP',52,'+alpha'), ('SVP',52,'+alpha'),
                    ('SVP',52,'-alpha'), ('Approx-SVP',160,'beta');
                INSERT INTO strict_slot_status VALUES ('SVP',52,1,'strict','-alpha'),('SVP',160,0,NULL,NULL),
                                                      ('Approx-SVP',160,0,'vacant','beta');
                CREATE TABLE active_captures(hall,observed,snapshot_sha);
                INSERT INTO active_captures VALUES ('SVP','2026-01-01','capture1');
            """)
        with closing(sqlite3.connect(self.store / 'certified-minima.sqlite3')) as db:
            db.executescript("""
                CREATE TABLE minima(hnf_sha,minimum_q,signed_shell_count);
                INSERT INTO minima VALUES ('H1','5',2),('H4','10',NULL);
                CREATE TABLE certificates(witness_entry_id);
                INSERT INTO certificates VALUES ('+alpha'),('+alpha'),('extra-witness');
                CREATE TABLE shell_words(entry_id);
                INSERT INTO shell_words VALUES ('+alpha'),('-alpha');
            """)

    def summary(self, store, *options):
        args = ['registry.py', '--store', str(store), 'summary', *options]
        with patch.object(sys, 'argv', args), redirect_stdout(io.StringIO()) as out:
            registry.main()
        return out.getvalue()

    def signature(self):
        return {p.name: (hashlib.sha256(p.read_bytes()).hexdigest(), p.stat().st_mtime_ns)
                for p in self.store.iterdir()}

    def test_dedup_and_same_input_minimum_on_read_only_store(self):
        before = self.signature()
        for p in self.store.iterdir():
            p.chmod(0o444)
        self.store.chmod(0o555)
        self.addCleanup(self.store.chmod, 0o755)
        report = self.summary(self.store)
        self.assertEqual(self.signature(), before)
        for name, (digest, _) in before.items():
            self.assertIn(f'{name}  {digest}', report)
        self.assertIn('SVP  2026-01-01  capture1', report)
        rows = [' '.join(line.split()) for line in report.splitlines()]
        self.assertIn('Signed words 3 3 2 4', rows)
        self.assertIn('Original HNFs with words 2 2 1 3', rows)
        self.assertIn('SVP 2 1 1 1 1 0 1 1', rows)
        self.assertIn('Approx-SVP 1 0 0 1 0 1 1 0', rows)
        self.assertIn('Total 3 1 1 2 1 1 2 1', rows)
        self.assertIn('Both 3 2 2 1', rows)
        self.assertIn('Hall observations / distinct source receipts: 3 / 2.', report)
        self.assertIn('Full-input certificates / complete first shells / signed shell entries: 3 / 1 / 2.', report)

    def test_trial_score_coverage_uses_the_original_input_once_per_band(self):
        with closing(sqlite3.connect(self.store / 'entries.sqlite3')) as db:
            db.executescript("""
                INSERT INTO dimension_opportunities VALUES ('SVP',4,'online_generator');
                UPDATE benchmark_trials SET rank=52, batch='hooiwagen-stock-free/check', best_svp_q='5';
                INSERT INTO benchmark_trials VALUES
                    ('H2','t3',1,1,160,'hooiwagen-stock-free/check','5','10'),
                    ('H3','t4',1,1,4,'hooiwagen-stock-free/example','7',NULL),
                    ('H3','t5',1,1,52,'other','7',NULL),
                    ('H1','t6',1,1,52,'hooiwagen-stock-free/empty',NULL,NULL);
            """)
        rows = [' '.join(line.split()) for line in self.summary(self.store).splitlines()]
        start = rows.index('Hall Reported Same HNF and score Missing')
        self.assertEqual(rows[start + 2:start + 4], ['SVP 4 2 2', 'Approx-SVP 1 1 0'])

    def test_unlisted_dimensions_are_counted_only_as_examples(self):
        with closing(sqlite3.connect(self.store / 'entries.sqlite3')) as db:
            db.executescript("""
                INSERT INTO entries VALUES ('teaching','H4','10'), ('listed','H5','12');
                INSERT INTO dimension_opportunities VALUES ('SVP',4,'online_generator'),
                    ('Approx-SVP',4,'online_generator'),('Approx-SVP',52,'posted');
                INSERT INTO strict_slot_status VALUES ('SVP',4,0,'vacant','teaching'),
                    ('Approx-SVP',4,0,NULL,NULL),('Approx-SVP',52,0,'vacant','listed');
                INSERT INTO strict_qualified VALUES ('SVP',4,'teaching'),('Approx-SVP',52,'listed');
            """)
        before = self.signature()
        report = self.summary(self.store)
        self.assertEqual(before, self.signature())
        rows = [' '.join(line.split()) for line in report.splitlines()]
        self.assertIn('SVP 2 1 1 1 1 0 1 1', rows)
        self.assertIn('Total 4 1 1 3 1 2 3 1', rows)
        self.assertIn('Both 4 3 2 1', rows)
        self.assertIn('Listed dimensions with selections = 2 (pending slots = 3)', report)
        self.assertIn('Unlisted dimensions with teaching examples = 1 (excluded slots = 1)', report)

    def test_both_halls_share_an_input_and_rank_without_double_counting(self):
        with closing(sqlite3.connect(self.store / 'entries.sqlite3')) as db:
            db.executescript("""
                INSERT INTO entries VALUES ('different-length','H1','10'), ('same-length','H3','5');
                INSERT INTO dimension_opportunities VALUES ('Approx-SVP',52,'posted');
                INSERT INTO strict_qualified VALUES ('Approx-SVP',52,'different-length'),
                         ('Approx-SVP',52,'different-length'),('Approx-SVP',160,'same-length');
                INSERT INTO strict_slot_status VALUES ('Approx-SVP',52,2,'shorter_exact_display_tied','different-length');
            """)
        rows = [' '.join(line.split()) for line in self.summary(self.store).splitlines()]
        self.assertIn('Approx-SVP 2 2 1 1 1 1 2 0', rows)
        self.assertIn('Listed dimensions with selections = 2 (pending slots = 3).', rows)
        self.assertIn('Approx-SVP 3 3 0 0', rows)
        self.assertIn('Both 5 3 2 1', rows)

    def test_empty_hall_still_reports_zeroes(self):
        with closing(sqlite3.connect(self.store / 'entries.sqlite3')) as db:
            db.execute("DELETE FROM dimension_opportunities WHERE hall='SVP'")
            db.commit()
        rows = [' '.join(line.split()) for line in self.summary(self.store).splitlines()]
        self.assertIn('SVP 0 0 0 0 0 0 0 0', rows)
        self.assertIn('SVP 0 0 0 0', rows)
        self.assertIn('Both 1 1 0 0', rows)

    def test_absent_databases_do_not_create_a_store_or_lock(self):
        missing = self.store / 'absent'
        with self.assertRaises(FileNotFoundError):
            self.summary(missing)
        self.assertFalse(missing.exists())
        (self.store / 'certified-minima.sqlite3').unlink()
        before = self.signature()
        with self.assertRaisesRegex(FileNotFoundError, 'certified-minima.sqlite3'):
            self.summary(self.store)
        self.assertEqual(self.signature(), before)

    def test_repeated_requests_see_each_new_snapshot(self):
        report = self.summary(self.store)
        for name, change, expected in (
            ('entries.sqlite3', "INSERT INTO observations VALUES ('s3')",
             'Hall observations / distinct source receipts: 4 / 3.'),
            ('certified-minima.sqlite3', "INSERT INTO certificates VALUES ('new')",
             'Full-input certificates / complete first shells / signed shell entries: 4 / 1 / 2.'),
        ):
            with self.subTest(name=name):
                self.assertNotIn(expected, report)
                target = self.store / name
                new = self.store / 'replacement.sqlite3'
                new.write_bytes(target.read_bytes())
                with closing(sqlite3.connect(new)) as db:
                    db.execute(change)
                    db.commit()
                new.replace(target)
                before = self.signature()
                report = self.summary(self.store)
                self.assertIn(expected, report)
                for filename, (digest, _) in before.items():
                    self.assertIn(f'{filename}  {digest}', report)
                self.assertEqual(self.signature(), before)

    def test_repeated_requests_recheck_evidence_with_unchanged_databases(self):
        from registry_theory import receipt

        raw = b'{"text":"checked receipt"}'
        digest = hashlib.sha256(raw).hexdigest()
        path = self.store / 'evidence' / (digest + '.gz')
        path.parent.mkdir()
        path.write_bytes(gzip.compress(raw))
        with patch('registry_theory.format_theory', lambda db, home, table: receipt(home, digest)['text']):
            self.assertIn('checked receipt', self.summary(self.store, '--theory'))
            path.write_bytes(gzip.compress(b'{}'))
            with self.assertRaisesRegex(ValueError, 'digest mismatch'):
                self.summary(self.store, '--theory')

    def test_mapping_preserves_report_and_detects_atomic_replacement(self):
        before = self.signature()
        self.assertEqual(self.summary(self.store), self.summary(self.store, '--mmap'))
        self.assertEqual(before, self.signature())
        for name in ('entries.sqlite3', 'certified-minima.sqlite3'):
            with self.subTest(name=name):
                def replace(db, table):
                    self.assertEqual(db.execute('PRAGMA query_only').fetchone()[0], 1)
                    target = self.store / name
                    new = self.store / 'replacement.sqlite3'
                    new.write_bytes(target.read_bytes())
                    new.replace(target)
                    return 'same data'
                gains = Mock(format_gains=Mock(side_effect=replace))
                with patch.dict(sys.modules, benchmark_gains=gains):
                    with self.assertRaisesRegex(ValueError, 'changed while reading'):
                        self.summary(self.store, '--gains', '--mmap')
                db, _ = gains.format_gains.call_args.args
                with self.assertRaises(sqlite3.ProgrammingError):
                    db.execute('SELECT 1')

    def test_gains_share_the_same_read_only_transaction(self):
        def gains(db, table):
            self.assertTrue(db.in_transaction)
            for schema in ('main','proofs'):
                with self.assertRaisesRegex(sqlite3.OperationalError, 'readonly'):
                    db.execute(f'CREATE TABLE {schema}.write_attempt(x)')
            return table(['Test', 'Count'], [('gains', 3)])
        module = Mock(format_gains=gains)
        with patch.dict(sys.modules, benchmark_gains=module):
            self.assertIn('gains      3', self.summary(self.store, '--gains'))

    def test_theory_is_optional_and_shares_the_gains_snapshot(self):
        gains = Mock(format_gains=Mock(return_value='archived gains'))
        theory = Mock(format_theory=Mock(return_value='archived checks'))
        before = self.signature()
        with patch.dict(sys.modules, benchmark_gains=gains, registry_theory=theory):
            self.summary(self.store)
            theory.format_theory.assert_not_called()
            report = self.summary(self.store, '--gains', '--theory')
        self.assertIn('archived gains\n\narchived checks', report)
        db, home, table = theory.format_theory.call_args.args
        gains.format_gains.assert_called_once_with(db, table)
        with self.assertRaises(sqlite3.ProgrammingError):
            db.execute('SELECT 1')
        self.assertEqual(home, self.store.resolve())
        self.assertEqual(self.signature(), before)


if __name__ == '__main__':
    unittest.main()
