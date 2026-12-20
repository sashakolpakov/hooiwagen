import gzip
import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

import intake_watch
import registry


class WatchTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.home = Path(temp.name)
        self.inbox = self.home / 'inbox'
        self.inbox.mkdir()
        (self.home / 'basis').write_bytes(b'[[5 0]\n[3 1]\n]\n2 4 1\n[1 0 1]\n')
        (self.home / 'receipt').write_text('fixture observation\n')
        self.policy = self.home / registry.POLICY
        self.policy.write_text('{"manual_approx":[[4,1]]}')
        self.entry = dict(index=4, seed=1, hnf='../basis', source='../receipt', word=[-2, 1],
                          q=5, method='Fixture', attribution='Test', ideal_use='no',
                          disposition='candidate')
        snapshot = dict(halls={'Approx': dict(saved_utc='2026-01-02T00:00:00Z')}, postings=[])
        data = json.dumps(snapshot).encode()
        registry.atomic(self.home / 'snapshots' / (registry.digest(data) + '.json.gz'),
                        gzip.compress(data, mtime=0))

    def poll(self, *between_polls):
        class PollsComplete(Exception):
            pass

        actions = iter(between_polls)

        def advance(interval):
            self.assertEqual(interval, 1)
            action = next(actions, None)
            if action is None:
                raise PollsComplete
            action()

        with patch.object(intake_watch.time, 'sleep', side_effect=advance), \
                redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()), \
                self.assertRaises(PollsComplete):
            intake_watch.watch(self.home, 1)

    def ledger(self):
        return registry.load_rows(self.home / registry.LEDGER)

    def assert_archived_without_review(self, word):
        paths = [self.home / registry.vecfile(row) for row in self.ledger()]
        self.assertIn(word, [path.read_bytes() for path in paths])
        for name in ('Darmstadt-Approx-SVP.zip', 'Darmstadt-Review.zip'):
            with self.subTest(archive=name), ZipFile(self.home / name) as kit:
                entries = json.loads(kit.read('manifest.json'))['entries']
                self.assertEqual(entries, [])

    def test_malformed_neighbor_allows_independent_manifests_and_unchanged_polls(self):
        (self.inbox / 'broken.json').write_text('{')
        (self.inbox / 'first.json').write_text(json.dumps(dict(self.entry, word=[3, 1], q=10)))

        def add_second():
            self.assertEqual([r['q'] for r in self.ledger()], ['10'])
            self.assert_archived_without_review(b'[3 1]\n')
            (self.inbox / 'second.json').write_text(json.dumps(self.entry))

        def check_both():
            self.assertEqual([(r['q'], len(r['observations'])) for r in self.ledger()],
                             [('5', 1), ('10', 1)])
            self.assert_archived_without_review(b'[-2 1]\n')

        self.poll(add_second, check_both)
        check_both()
        self.poll()
        check_both()

    def test_invalid_second_entry_rolls_back_its_entire_jsonl_manifest(self):
        (self.inbox / 'invalid.jsonl').write_bytes(
            registry.row_bytes([self.entry, dict(self.entry, word=[3, 1], q=99)]))
        (self.inbox / 'valid.json').write_text(json.dumps(dict(self.entry, word=[3, 1], q=10)))
        self.poll()
        self.assertEqual([r['q'] for r in self.ledger()], ['10'])
        self.assert_archived_without_review(b'[3 1]\n')

    def test_missing_evidence_retries_without_touching_manifest(self):
        (self.inbox / 'candidate.json').write_text(json.dumps(dict(self.entry, source='../delayed')))

        def supply_evidence():
            self.assertEqual(self.ledger(), [])
            (self.home / 'delayed').write_text('delayed fixture observation\n')

        self.poll(supply_evidence)
        self.assertEqual([len(r['observations']) for r in self.ledger()], [1])
        self.assert_archived_without_review(b'[-2 1]\n')

    def test_partial_input_file_can_arrive_after_a_neighbor_is_published(self):
        fixture = self.home / 'other-basis'
        manifest = dict(self.entry, seed=2, hnf='../other-basis')
        (self.inbox / 'early.json').write_text(json.dumps(manifest))
        (self.inbox / 'good.json').write_text(json.dumps(self.entry))
        fixture.write_bytes(b'')

        def start_gzip():
            self.assertEqual([r['seed'] for r in self.ledger()], [1])
            fixture.write_bytes(b'\x1f\x8b')

        def finish_gzip():
            self.assertEqual([r['seed'] for r in self.ledger()], [1])
            raw = (self.home / 'basis').read_bytes().replace(b'2 4 1', b'2 4 2')
            fixture.write_bytes(gzip.compress(raw))

        self.poll(start_gzip, finish_gzip)
        self.assertEqual([r['seed'] for r in self.ledger()], [1, 2])

    def test_refresh_retries_after_ledger_commit_without_new_manifests(self):
        (self.inbox / 'candidate.json').write_text(json.dumps(self.entry))
        saved_policy = self.policy.read_bytes()
        self.policy.unlink()

        def restore_policy():
            self.assertEqual([r['q'] for r in self.ledger()], ['5'])
            self.assertFalse((self.home / 'Darmstadt-Review.zip').exists())
            (self.inbox / 'candidate.json').unlink()
            self.policy.write_bytes(saved_policy)

        self.poll(restore_policy)
        self.assertEqual([len(r['observations']) for r in self.ledger()], [1])
        self.assert_archived_without_review(b'[-2 1]\n')

    def test_restart_repairs_derived_files_after_consumed_manifest_is_removed(self):
        registry.ingest(self.home, [(self.entry, self.inbox, 'fixture')])
        self.assertFalse((self.home / 'Darmstadt-Review.zip').exists())
        self.poll()
        self.assert_archived_without_review(b'[-2 1]\n')


if __name__ == '__main__':
    unittest.main()
