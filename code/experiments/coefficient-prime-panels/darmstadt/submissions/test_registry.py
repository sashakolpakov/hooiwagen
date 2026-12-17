import gzip
import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

import registry
from verification import Basis, digest, integer_root


class ArchiveTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.home = Path(self.temp.name)
        self.raw = b'[[5 0]\n[3 1]\n]\n2 4 1\n[1 0 1]\n'
        (self.home/'basis').write_bytes(self.raw)
        (self.home/'signed.json').write_text('{"w":[-2,1]}\n')
        (self.home/'selection.json').write_text('{"manual_approx":[[4,1]]}')
        self.doc = dict(index=4,seed=1,word=[-2,1],q=5,hnf='basis',source='signed.json',
                        method='Test fixture',attribution='Test',ideal_use='no',disposition='candidate')

    def sync(self, *docs):
        return registry.ingest(self.home,[(d,self.home,'fixture') for d in docs])

    def test_strict_bound_and_shape(self):
        b=Basis.read(self.raw)
        self.assertEqual(b.cutoff,19)
        self.assertEqual(b.verify([-2,1]),(5,-1))
        self.assertEqual(integer_root(2**270-1,270),1)
        self.assertEqual(integer_root(2**270,270),2)
        for word in ([0,0],[True,1],[1,1],[5]):
            with self.assertRaises(ValueError):
                b.verify(word)
        with self.assertRaises(ValueError):
            Basis.read(self.raw.replace(b'[3 1]',b'[3 2]'))

    def test_rollback_history_ties_and_numeric_order(self):
        with self.assertRaises(ValueError):
            self.sync(self.doc,dict(self.doc,seed=0))
        self.assertFalse((self.home/registry.LEDGER).exists())
        self.assertEqual(self.sync(self.doc),(1,1))
        self.assertEqual(self.sync(self.doc),(0,0))
        self.assertEqual(self.sync(dict(self.doc,word=[2,-1])),(1,1))
        self.assertEqual(self.sync(dict(self.doc,note='Independent observation')),(0,1))
        q=10**400
        self.sync(dict(self.doc,word=[10**200,0],q=q,disposition='research'))
        before,selected=registry.refresh(self.home)
        self.assertEqual(len(before),3)
        self.assertEqual(len(selected),1)
        registry.audit(self.home,before)
        zip_before=(self.home/'Darmstadt-Approx-SVP.zip').read_bytes()
        db_before=(self.home/registry.DATABASE).read_bytes()
        registry.refresh(self.home)
        self.assertEqual((self.home/'Darmstadt-Approx-SVP.zip').read_bytes(),zip_before)
        self.assertEqual((self.home/registry.DATABASE).read_bytes(),db_before)
        with sqlite3.connect(self.home/registry.DATABASE) as db:
            self.assertEqual(db.execute('SELECT q FROM leaderboard').fetchall(),[('5',),('5',),(str(q),)])
        (self.home/registry.vecfile(before[0])).write_text('[0 0]\n')
        with self.assertRaises(ValueError):
            registry.audit(self.home,before)

    def test_a_public_hall_match_requires_the_signed_vector(self):
        self.sync(self.doc,dict(self.doc,word=[2,-1]))
        raw = '[-2 1]\n'
        snap = dict(halls={'Approx':dict(sha256='1'*64,url='https://example.com/hall',
                                         saved_utc='2026-01-02T00:00:00Z')},
                    postings=[dict(track='Approx',position=1,rank=2,conductor=4,seed=1,
                                   payload=raw,payload_sha256=digest(raw.encode()),raw_q=5,score=2,
                                   contestant='Test',structure='no',solution='https://example.com/entry',
                                   submitted='2026-01-01')])
        data = json.dumps(snap).encode()
        path = self.home/'snapshots'/(digest(data)+'.json.gz')
        registry.atomic(path,gzip.compress(data,mtime=0))
        registry.refresh(self.home)
        with sqlite3.connect(self.home/registry.DATABASE) as db:
            listed = db.execute('SELECT e.vector_sha FROM organizer_postings p JOIN entries e ON e.id=p.matched_entry_id').fetchall()
        self.assertEqual(listed,[(digest(raw.encode()),)])
        self.assertEqual(len(registry.load_rows(self.home/registry.EVENTS)),1)

    def test_semantic_input_alias(self):
        self.sync(self.doc)
        (self.home/'basis').write_bytes(self.raw+b'\n')
        self.sync(dict(self.doc,word=[2,-1]))
        rows=registry.load_rows(self.home/registry.LEDGER)
        self.assertEqual({r['hnf_sha'] for r in rows},{digest(self.raw)})
        (self.home/'basis').write_bytes(self.raw.replace(b'[3 1]',b'[2 1]'))
        with self.assertRaises(ValueError):
            self.sync(dict(self.doc,word=[2,1]))

    def test_standings_use_latest_hall_capture_and_literal_signed_match(self):
        self.sync(dict(self.doc, review_hall='SVP'),
                  dict(self.doc, word=[2,-1], disposition='research', review_hall='Approx'))

        def capture(date, entries):
            postings = []
            for position, word, seed, score in entries:
                payload = registry.vector_text(word)
                postings.append(dict(track='Approx', position=position, rank=2, conductor=4, seed=seed,
                                     payload=payload, payload_sha256=digest(payload.encode()),
                                     raw_q=sum(x*x for x in word), score=score, contestant='Test', structure='no',
                                     solution=f'https://example.com/{position}', submitted='2026-01-01'))
            halls = {'Approx': dict(saved_utc=date, sha256='1'*64, url='https://example.com/hall')}
            data = json.dumps(dict(halls=halls, postings=postings)).encode()
            registry.atomic(self.home/'snapshots'/(digest(data)+'.json.gz'), gzip.compress(data,mtime=0))

        capture('2026-01-02T00:00:00Z', [(1, [2,-1], 1, 2)])
        capture('2026-01-03T00:00:00Z', [(2, [-2,1], 1, 2), (1, [0,2], 7, 2)])
        registry.refresh(self.home)
        text = (self.home/'STANDINGS.md').read_text()
        project, research = text.split('## Credited research with a designated hall')
        self.assertIn('(higher q, equal score)', project)
        self.assertIn('(equal q, equal score)', project)
        self.assertIn('Listed #2', project)
        self.assertIn('| Approx-SVP | 0 | 0 | 1 | 0 |', project)
        self.assertIn('| SVP | 0 | 0 | 0 | 1 |', project)
        self.assertIn('No hall capture | No hall capture | Unknown', project)
        self.assertIn('No signed match', research)
        self.assertNotIn('Listed #1', research)
        capture('2026-01-04T00:00:00Z', [])
        registry.refresh(self.home)
        empty = (self.home/'STANDINGS.md').read_text()
        self.assertIn('Vacant | Vacant | No signed match', empty)
        self.assertIn('No hall capture | No hall capture | Unknown', empty)
        self.assertNotIn('Listed #', empty)
        self.assertIn('| Approx-SVP | 0 | 1 | 0 | 0 |', empty)


if __name__=='__main__':
    unittest.main()
