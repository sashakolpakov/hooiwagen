import gzip
import json
from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile
import unittest

from certified_minima import check_rank_four_rotation_basis, export_certified_minima, verify_certified_minima
from registry import dump, entry_id, fixture
from verification import Basis, digest, vector_text


class CertifiedMinimaTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.home = Path(temp.name)
        self.folder = self.home / 'certified-minima'
        self.folder.mkdir()
        self.wire = b'[[5 0]\n[3 1]\n]\n2 4 1\n[1 0 1]\n'
        self.sha = digest(self.wire)
        path = self.home / fixture(self.sha)
        path.parent.mkdir()
        path.write_bytes(gzip.compress(self.wire))
        self.witness = [-2, 1]
        self.shell = [[-2, 1], [2, -1], [-1, -2], [1, 2]]
        self.sources = {}

    def asset(self, name, data):
        path = self.folder / (name + '.json')
        payload = (dump(data) + '\n').encode()
        path.write_bytes(payload)
        self.sources[name] = dict(path=path.name, sha256=digest(payload))
        return {'id': name, 'selector': []}

    def row(self, kind, q, witness, shell, refs):
        sha = digest(vector_text(witness).encode())
        return dict(rank=2, index=4, seed=1, hnf_sha=self.sha, domain='full_original_hnf',
                    proof_kind=kind, producer='Test fixture', minimum_q=q,
                    signed_shell_count=len(shell) if shell else None, witness=witness,
                    witness_sha=sha, witness_entry_id=entry_id(self.sha, sha),
                    proof_sources=refs, signed_shell=shell)

    def closed(self):
        record = dict(format='hooiwagen.archived-closed-ball.v1', rank=2, index=4, seed=1,
                      complete=True, cap=6, squared_minimum=5, signed_shortest=4,
                      hnf_sha=self.sha, words=self.shell, signed_count=4, grade_counts={'5': 4},
                      archived_result=dict(nodes=7, input_sha256=self.sha, rank=2, cap=6, squared_minimum=5))
        return self.row('archived_closed_ball', 5, self.witness, self.shell, [self.asset('closed', record)])

    def proved(self, q=5, witness=None, complete=True, det=True):
        witness = witness or self.witness
        receipt = dict(hnf_sha256=self.sha, proved=True, key=[2, 4, 1], best=dict(word=witness, q=q),
                       stages=[dict(full_det=det), dict(cmd=['fplll','-a','svp','-m','proved'],
                                                       returncode=0 if complete else -24, q=q)])
        name = f'proved{q}'
        refs = [self.asset(name, receipt), self.asset(f'replay{q}', dict(wire=self.sha, seed=1, q=q,
                    complete=complete, proved=True, result_sha256=self.sources[name]['sha256'],
                    signed_sha256=digest(dump(witness).encode())))]
        return self.row('proved_one_vector', q, witness, [], refs)

    def export(self, *records):
        (self.folder / 'minima.jsonl').write_text(''.join(dump(r) + '\n' for r in records))
        (self.folder / 'sources.json').write_text(json.dumps(self.sources))
        return export_certified_minima(self.home)

    @property
    def database(self):
        return self.home / 'certified-minima.sqlite3'

    def test_rank_four_rotation_basis_must_span_and_exclude_other_firsts(self):
        wire = b'[[257 0 0 0]\n[4 1 0 0]\n[241 0 1 0]\n[64 0 0 1]\n]\n4 8 0\n[1 0 0 0 1]\n'
        basis = Basis.read(wire)

        def check(word):
            q, _ = basis.verify(word)
            a, b, c, d = word
            orbit = [word, [-d, a, b, c], [-c, -d, a, b], [-b, -c, -d, a]]
            shell = orbit + [[-x for x in w] for w in orbit]
            record = dict(format='hooiwagen.archived-rank4-native-shell.v1', rank=4, index=8,
                          seed=0, hnf_sha=basis.sha, minimum_q=q, complete=True, terminal_status=0,
                          signed_shell=shell, native_output=dict(minimum=q, mu=q, signed_shell=shell))
            check_rank_four_rotation_basis(basis, q, word, shell, [record])

        check([4, 1, 0, 0])
        with self.assertRaisesRegex(ValueError, 'do not span'):
            check([8, 2, 0, 0])
        with self.assertRaisesRegex(ValueError, 'Gram bound'):
            check([4, 5, 5, 1])

    def test_multiple_certificates_and_deterministic_order(self):
        proved, closed = self.proved(), self.closed()
        self.assertEqual(self.export(proved)['complete_shells'], 0)
        with closing(sqlite3.connect(self.database)) as db:
            self.assertEqual(db.execute('SELECT signed_shell_count FROM minima').fetchone(), (None,))
        self.assertEqual(self.export(proved, closed, closed), dict(inputs=1, certificates=2, complete_shells=1, shell_words=4))
        before = self.database.read_bytes()
        counts = self.export(closed, proved)
        self.assertEqual(self.database.read_bytes(), before)
        self.assertEqual(verify_certified_minima(self.home), counts)
        with closing(sqlite3.connect(self.database)) as db:
            self.assertEqual(db.execute('SELECT count(*) FROM certificate_sources').fetchone(), (3,))
            self.assertEqual(db.execute('SELECT minimum_q,signed_shell_count FROM minima').fetchone(), ('5',4))
            db.execute("UPDATE minima SET minimum_q='6'")
            db.commit()
        with self.assertRaisesRegex(ValueError, 'differs in minima'):
            verify_certified_minima(self.home)

    def test_incomplete_or_restricted_proofs_cannot_replace_archive(self):
        good = self.proved()
        self.export(good)
        before = self.database.read_bytes()
        for make in [lambda: self.proved(complete=False), lambda: self.proved(det=False),
                     lambda: dict(self.proved(), domain='proper_principal_ideal'),
                     lambda: dict(self.proved(), proof_kind='heuristic'),
                     lambda: dict(self.proved(), proof_sources=[]),
                     lambda: dict(self.proved(), signed_shell=self.shell, signed_shell_count=4),
                     lambda: dict(self.closed(), signed_shell=self.shell[:2], signed_shell_count=2),
                     lambda: dict(self.proved(), witness_sha='0'*64),
                     lambda: dict(self.proved(), witness=[1,1])]:
            with self.assertRaises(ValueError):
                self.export(make())
            self.assertEqual(self.database.read_bytes(), before)

    def test_conflicts_and_substituted_source_bytes_fail_closed(self):
        first, contradictory = self.proved(), self.proved(20, [-4,2])
        self.export(first)
        before = self.database.read_bytes()
        with self.assertRaisesRegex(ValueError, 'conflicting certified minima'):
            self.export(first, contradictory)
        self.assertEqual(self.database.read_bytes(), before)
        (self.folder / 'proved5.json').write_text('{}')
        with self.assertRaisesRegex(ValueError, 'proof source digest mismatch'):
            self.export(first)
        self.assertEqual(self.database.read_bytes(), before)

    def test_missing_manifest_on_fresh_and_populated_registry(self):
        self.folder.rmdir()
        for _ in range(2):
            self.assertEqual(export_certified_minima(self.home)['inputs'], 0)
        self.folder.mkdir()
        self.export(self.proved())
        self.folder.rename(self.home / 'hidden-manifest')
        with self.assertRaisesRegex(ValueError, 'missing manifest'):
            export_certified_minima(self.home)


if __name__ == '__main__':
    unittest.main()
