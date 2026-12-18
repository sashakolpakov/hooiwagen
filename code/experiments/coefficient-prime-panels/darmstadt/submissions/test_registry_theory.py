import gzip
from pathlib import Path
import sqlite3
import tempfile
import unittest

from registry_summary import format_table
from registry_theory import LABELS, TENSOR, format_theory, receipt


HOME = Path(__file__).resolve().parent


class TheoryReportTest(unittest.TestCase):
    def setUp(self):
        # Copy only the accounting rows for the published checks into a
        # disposable index, so negative tests cannot change either database.
        db = self.db = sqlite3.connect(':memory:', uri=True)
        self.addCleanup(db.close)
        db.execute('ATTACH DATABASE ? AS src', ((HOME / 'entries.sqlite3').as_uri() + '?mode=ro',))
        db.executescript("""
            CREATE TABLE benchmark_trials AS SELECT * FROM src.benchmark_trials
            WHERE batch LIKE 'hooiwagen-stock-free/theory-rank320-%'
               OR batch='hooiwagen-arithmetic/original-root-hensel-labels';
            CREATE TABLE inputs AS SELECT * FROM src.inputs WHERE hnf_sha IN
                 (SELECT hnf_sha FROM benchmark_trials);
            CREATE TABLE hall_cutoffs AS SELECT * FROM src.hall_cutoffs WHERE hnf_sha IN
                 (SELECT hnf_sha FROM inputs);
            CREATE TABLE entries AS SELECT id,hnf_sha,q FROM src.entries WHERE hnf_sha IN
                 (SELECT hnf_sha FROM inputs);
            DETACH DATABASE src;
        """)

    def report(self):
        return format_theory(self.db, HOME, format_table)

    def test_followups_qualified_by_scope_and_cost(self):
        self.db.execute('PRAGMA query_only=ON')
        text = self.report()
        self.assertIn('public q=11,113,224,920', text)
        self.assertIn('Approx q<=107,013,889,345', text)
        self.assertIn('14.182 CPU s / 22.843 elapsed s', text)
        self.assertIn('0 searches, 0 new words and 0 new minima', text)
        self.assertIn('Ranks 2 through 4 remain open', text)
        lines = [' '.join(line.split()) for line in text.splitlines()]
        for seed in (0, 1):
            self.assertTrue(any(line.startswith(
                f'512/1024/{seed} 1 tagged words or canonical signed orbits 2/2 ') for line in lines))
            self.assertTrue(any(line.startswith(
                f'1024/2048/{seed} 2 full organizer ball 0/2 ') for line in lines))
        self.assertIn(TENSOR, text)
        self.assertIn(LABELS, text)

    def test_missing_or_changed_receipt(self):
        with tempfile.TemporaryDirectory() as d:
            home = Path(d)
            (home / 'evidence').mkdir()
            with self.assertRaises(FileNotFoundError):
                receipt(home, LABELS)
            (home / 'evidence' / (LABELS + '.gz')).write_bytes(gzip.compress(b'{}'))
            with self.assertRaisesRegex(ValueError, 'digest mismatch'):
                receipt(home, LABELS)

    def test_wrong_cutoff(self):
        self.db.execute("UPDATE hall_cutoffs SET approx_q_max='99'")
        with self.assertRaisesRegex(ValueError, 'cutoff mismatch'):
            self.report()

    def test_wrong_hnf(self):
        self.db.execute("UPDATE inputs SET hnf_sha='other' WHERE rank=512")
        with self.assertRaisesRegex(ValueError, 'input or cutoff mismatch'):
            self.report()

    def test_changed_tensor_clock(self):
        self.db.execute("UPDATE benchmark_trials SET measured_cpu_s=0 WHERE batch LIKE '%tensor-rank-one'")
        with self.assertRaisesRegex(ValueError, 'Trial, input or cutoff mismatch'):
            self.report()

    def test_missing_signed_example(self):
        self.db.execute('DELETE FROM entries WHERE hnf_sha IN (SELECT hnf_sha FROM inputs WHERE rank=1024)')
        with self.assertRaisesRegex(ValueError, 'signed example'):
            self.report()
