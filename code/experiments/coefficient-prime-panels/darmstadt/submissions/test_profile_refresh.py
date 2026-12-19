import gzip
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import profile_refresh as profile
import registry


class RefreshProfileTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.home = Path(folder.name)

    def test_nested_stages_charge_time_once_and_accumulate_calls(self):
        timings = profile.Timings()
        with patch.object(profile.time, 'process_time', side_effect=[1, 2, 4, 5, 8, 11]), \
             patch.object(profile.time, 'perf_counter', side_effect=[1, 3, 7, 9, 15, 21]):
            with timings.stage('total'):
                for _ in range(2):
                    with timings.stage('part'):
                        pass
        self.assertEqual(timings.stages, {
            'total': dict(calls=1, cpu_s=5, elapsed_s=10),
            'part': dict(calls=2, cpu_s=5, elapsed_s=10),
        })

    def test_repeated_refresh_matches_direct_output_in_empty_store(self):
        # This fixture has no production data. Run the plain refresh first.
        for path in profile.HERE.glob('*.py'):
            if not path.name.startswith('test_'):
                shutil.copyfile(path, self.home / path.name)
        (self.home / registry.LEDGER).write_bytes(b'')
        (self.home / registry.POLICY).write_text('{"manual_approx":[]}')
        registry.refresh(self.home)
        before = profile.snapshot(self.home)
        sample = profile.run_probe(self.home, 'refresh')
        self.assertEqual(sample['rows'], 0)
        self.assertEqual(sample['stages']['registry.make_database']['calls'], 1)
        self.assertGreater(sample['peak_rss_bytes'], 0)
        profile.check_snapshot(self.home, before)

    def test_snapshot_detects_output_changes_and_package_inventory(self):
        package = self.home / 'ready'
        package.mkdir()
        (package / 'info').write_bytes(b'keep')
        (self.home / 'entries.sqlite3').write_bytes(b'old')
        before = profile.snapshot(self.home)
        (package / 'info').unlink()
        (package / 'extra').write_bytes(b'keep')
        (self.home / 'entries.sqlite3').write_bytes(b'new')
        with self.assertRaisesRegex(ValueError, 'entries.sqlite3, ready/extra, ready/info'):
            profile.check_snapshot(self.home, before)

    def test_receipt_order_dedup_and_mandatory_full_checksum(self):
        key = registry.digest(b'example')
        obs = dict(source_sha=key)
        (self.home / registry.LEDGER).write_bytes(registry.row_bytes([dict(observations=[obs, obs])]))
        path = self.home / 'evidence' / (key + '.gz')
        path.parent.mkdir()
        path.write_bytes(gzip.compress(b'example'))
        for stored_first in (True, False):
            sample = profile.receipts(self.home, registry, stored_first)
            self.assertEqual(sample['receipts'], 1)
            self.assertEqual(sample['order'], ['stored_digest', 'full_checksum'] if stored_first
                             else ['full_checksum', 'stored_digest'])
        path.write_bytes(gzip.compress(b'changed'))
        with self.assertRaisesRegex(ValueError, 'checksum mismatch'):
            profile.receipts(self.home, registry, True)


if __name__ == '__main__':
    unittest.main()
