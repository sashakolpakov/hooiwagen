import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import measure_summary as measure


@unittest.skipUnless(sys.platform in ('darwin', 'linux') and hasattr(os, 'posix_spawn'), 'needs wait4')
class MeasurementTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.store = Path(temp.name) / 'archive with spaces'
        self.store.mkdir()
        for name in measure.DATABASES:
            (self.store / name).write_bytes(b'database bytes')
        self.old, self.new = self.store / 'old', self.store / 'new'
        for folder in (self.old, self.new):
            folder.mkdir()
            (folder / 'registry.py').write_text("import sys\nprint(sys.argv[1:])\n")
            for mod in ['registry_summary.py', 'benchmark_gains.py', 'registry_theory.py']:
                (folder / mod).touch()

    def run_pair(self):
        return measure.compare(self.old, self.new, self.store, 2, ['--gains', '--theory'])

    def test_alternating_reports_and_per_child_statistics(self):
        report = self.run_pair()
        self.assertEqual(report['commands']['baseline'], ['summary', '--gains', '--theory'])
        self.assertEqual(report['commands']['candidate'], report['commands']['baseline'])
        self.assertEqual([s['version'] for s in report['samples']],
                         ['baseline', 'candidate', 'candidate', 'baseline'])
        self.assertIsNone(report['energy_j'])
        for s in report['samples']:
            self.assertGreater(s['peak_rss_bytes'], 0)
            self.assertGreaterEqual(s['cpu_s'], 0)
            self.assertGreater(s['elapsed_s'], 0)
            self.assertGreaterEqual(s['minor_faults'], 0)
            self.assertGreaterEqual(s['major_faults'], 0)

    def test_mmap_flag_applies_to_candidate_only(self):
        (self.new / 'registry.py').write_text("print('same bytes')\n")
        report = measure.compare(self.new, self.new, self.store, 2, [], compare_mmap=True)
        self.assertEqual(report['commands'], {'baseline': ['summary'], 'candidate': ['summary', '--mmap']})

    def test_mismatched_report_is_rejected(self):
        (self.new / 'registry.py').write_text("print('different report')\n")
        with self.assertRaisesRegex(ValueError, 'different report'):
            self.run_pair()

    def test_snapshot_change_is_rejected_even_for_equal_text(self):
        def replace(folder, store, flags):
            (store / measure.DATABASES[1]).write_bytes(b'updated')
            return b'stable text', {}
        with patch.object(measure, 'run_once', side_effect=replace):
            with self.assertRaisesRegex(ValueError, 'snapshot changed'):
                self.run_pair()

    def test_live_code_change_is_rejected(self):
        def replace(folder, store, flags):
            (self.new / 'registry_summary.py').write_text('# edited')
            return b'stable text', {}
        with patch.object(measure, 'run_once', side_effect=replace):
            with self.assertRaisesRegex(ValueError, 'code changed'):
                self.run_pair()
