import os
from pathlib import Path
import shutil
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

    def prepare_batch(self, body):
        for module in ('_summary_batch.py', 'measure_summary.py'):
            shutil.copyfile(measure.HERE / module, self.new / module)
        (self.new / 'verification.py').touch()
        (self.new / 'registry.py').write_text(
            "import registry_summary, sys\n"
            "def main():\n"
            "    print(registry_summary.registry_summary(sys.argv[1:]))\n"
            "if __name__ == '__main__':\n"
            "    main()\n")
        (self.new / 'registry_summary.py').write_text(body)

    def test_startup_costs_include_whole_process_and_preserve_request_bytes(self):
        self.prepare_batch("def registry_summary(args):\n    return 'π\\n' + str(args)\n")
        result = measure.compare(self.new, self.new, self.store, 2, ['--gains', '--theory'], batch_size=2)
        self.assertEqual(result['startup']['processes_per_arm_per_pair'], {'baseline': 2, 'candidate': 1})
        self.assertEqual([s['version'] for s in result['samples']],
                         ['baseline', 'candidate', 'candidate', 'baseline'])
        for sample in result['samples']:
            children = sample['children']
            self.assertEqual(len(children), 2 if sample['version'] == 'baseline' else 1)
            for key in ('cpu_s', 'elapsed_s', 'major_faults', 'minor_faults'):
                self.assertEqual(sample[key], sum(child[key] for child in children) / 2)
            self.assertEqual(sample['peak_rss_bytes'], max(child['peak_rss_bytes'] for child in children))
            if sample['version'] == 'candidate':
                requests = children[0]['requests']
                self.assertEqual(len(requests), 2)
                for request in requests:
                    self.assertGreaterEqual(request['cpu_s'], request['dispatch_cpu_s'])
                    self.assertGreater(request['cli_elapsed_s'], 0)

    def test_batch_rejects_a_different_second_report(self):
        self.prepare_batch("calls = 0\ndef registry_summary(args):\n"
                           "    global calls\n    calls += 1\n    return calls\n")
        with self.assertRaisesRegex(ValueError, 'different report.*candidate, request 2'):
            measure.compare(self.new, self.new, self.store, 2, [], batch_size=2)

    def test_startup_needs_repeated_requests(self):
        with self.assertRaisesRegex(ValueError, 'at least two'):
            measure.compare(self.new, self.new, self.store, 2, [], batch_size=1)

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
