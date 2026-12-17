import gzip
import json
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from zipfile import ZipFile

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
        with closing(sqlite3.connect(self.home/registry.DATABASE)) as db:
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
        with closing(sqlite3.connect(self.home/registry.DATABASE)) as db:
            listed = db.execute('SELECT e.vector_sha FROM organizer_postings p JOIN entries e ON e.id=p.matched_entry_id').fetchall()
        self.assertEqual(listed,[(digest(raw.encode()),)])
        self.assertEqual(len(registry.load_rows(self.home/registry.EVENTS)),1)

    def test_invalid_method_receipt_leaves_archived_files_and_ledger_intact(self):
        self.sync(self.doc)
        ledger = (self.home / registry.LEDGER).read_bytes()
        files = {p for folder in ('inputs', 'vectors', 'evidence')
                 for p in (self.home / folder).rglob('*') if p.is_file()}
        (self.home / 'wrong.json').write_text(json.dumps({
            'format': 'hooiwagen.coefficient-orbit.result.v1', 'input_id': 'missing-parent'}))
        with self.assertRaises(ValueError):
            self.sync(dict(self.doc, word=[2,-1], source='wrong.json'))
        self.assertEqual((self.home / registry.LEDGER).read_bytes(), ledger)
        self.assertEqual({p for folder in ('inputs', 'vectors', 'evidence')
                          for p in (self.home / folder).rglob('*') if p.is_file()}, files)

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

    def test_whole_hall_separates_seed_provenance_and_numeric_eligibility(self):
        (self.home / 'seed2.hnf').write_bytes(self.raw.replace(b'2 4 1', b'2 4 2'))
        self.sync(
            dict(self.doc, word=[3,1], q=10, review_hall='SVP'),
            dict(self.doc, seed=2, hnf='seed2.hnf', review_hall='Approx-SVP'),
            dict(self.doc, word=[1,2], method='Public-vector rotation', disposition='research'),
            dict(self.doc, word=[2,-1], disposition='reference'),
            dict(self.doc, word=[-4,2], q=20),
        )
        payload = registry.vector_text([3,1])
        posting = dict(track='Approx', position=1, rank=2, conductor=4, seed=1,
                       payload=payload, payload_sha256=digest(payload.encode()), raw_q=10,
                       score=3, contestant='Test', structure='no', submitted='2026-01-01',
                       solution='https://example.com/entry')
        halls = {h: dict(saved_utc='2026-01-02T00:00:00Z', sha256='a'*64,
                        url=f'https://example.com/{h}') for h in ('SVP','Approx')}
        data = json.dumps(dict(halls=halls, postings=[posting])).encode()
        registry.atomic(self.home / 'snapshots' / (digest(data)+'.json.gz'), gzip.compress(data,mtime=0))
        registry.refresh(self.home)

        with closing(sqlite3.connect(self.home / registry.DATABASE)) as db:
            routed = db.execute('''SELECT source_group,seed,q,hall FROM routed_entries
                JOIN entries ON entries.id=entry_id JOIN inputs USING(hnf_sha)
                ORDER BY source_group,seed,length(q),q''').fetchall()
            self.assertEqual(routed, [
                ('project', 1, '10', 'Approx-SVP'), ('project', 1, '20', 'outside'),
                ('project', 2, '5', 'Approx-SVP'), ('public_derived', 1, '5', 'Approx-SVP'),
            ])
            comparisons = db.execute('''SELECT source_group,same_input_q,same_input_verdict,
                dimension_q,dimension_verdict FROM hall_comparisons
                WHERE hall='Approx-SVP' AND position=1 ORDER BY source_group''').fetchall()
            self.assertEqual(comparisons, [
                ('project', '10', 'equal squared length', '5', 'strict improvement'),
                ('public_derived', '5', 'strict improvement', '5', 'strict improvement'),
            ])
            self.assertEqual(db.execute('''SELECT source_group,local_seed FROM hall_dimensions
                WHERE hall='Approx-SVP' AND rank=2 ORDER BY source_group''').fetchall(),
                [('project', 2), ('public_derived', 1)])
            # An unclassified local result still belongs in the all-run history.
            self.assertEqual(db.execute("SELECT local_source,local_q FROM all_run_standings "
                                        "WHERE rank=2 AND hall='Approx-SVP'").fetchone(), ('project','5'))
            self.assertEqual(db.execute("SELECT local_source,local_q FROM local_standings "
                                        "WHERE rank=2 AND hall='Approx-SVP'").fetchone(), ('public','10'))
            self.assertEqual(db.execute('SELECT count(*) FROM hooiwagen_entries').fetchone(), (0,))

    def test_pending_export_uses_hall_evidence_and_submission_history(self):
        (self.home/'other.hnf').write_bytes(self.raw.replace(b'2 4 1', b'2 4 2'))
        self.sync(self.doc, dict(self.doc, seed=2, hnf='other.hnf', review_hall='SVP'))
        rows = registry.load_rows(self.home/registry.LEDGER)
        selected = registry.selections(rows, {'manual_approx': [[4,1]]})
        by_seed = {r['seed']:r for r in rows}
        captures = {hall:(None,'a'*64,'2026-01-02T00:00:00Z') for hall in ('SVP','Approx-SVP')}
        def pending(caps=captures, postings=(), events=()):
            return registry.pending_review(self.home,rows,selected,caps,postings,events)
        self.assertEqual({r['hall'] for r in pending()}, {'SVP','Approx-SVP'})
        self.assertEqual(pending({}), [])
        other_seed = dict(hall='Approx-SVP',rank=2,idx=4,seed=3,q='6',score=2,
                          snapshot_sha='a'*64,vector_sha='b'*64)
        self.assertEqual([r['hall'] for r in pending(postings=[other_seed])], ['SVP'])
        historical = dict(other_seed,seed=1,hall='SVP',snapshot_sha='0'*64,
                          vector_sha=digest(registry.vector_text([2,-1]).encode()))
        self.assertEqual([r['seed'] for r in pending(postings=[historical])], [2])
        for status in ('submitted','listed','accepted','declined','withdrawn'):
            event = dict(id=by_seed[2]['id'],hall='SVP',status=status)
            self.assertEqual([r['seed'] for r in pending(events=[event])], [1])
        self.sync(dict(self.doc,review_hall='SVP'))
        only = [r for r in registry.load_rows(self.home/registry.LEDGER) if r['seed']==1]
        self.assertEqual([r['hall'] for r in registry.pending_review(self.home,only,only,captures,[],[])],['SVP'])

    def test_two_hall_archive_rebuild_and_status_update(self):
        (self.home / 'other.hnf').write_bytes(self.raw.replace(b'2 4 1', b'2 4 2'))
        self.sync(self.doc, dict(self.doc, seed=2, hnf='other.hnf', review_hall='SVP'))
        archive = self.home / 'Darmstadt-Review.zip'
        registry.refresh(self.home)
        with ZipFile(archive) as kit:
            self.assertEqual(json.loads(kit.read('manifest.json'))['entries'], [])

        halls = {hall: dict(saved_utc='2026-01-02T00:00:00Z', sha256='a'*64,
                            url='https://example.com/' + hall) for hall in ('SVP', 'Approx')}
        raw = json.dumps(dict(halls=halls, postings=[])).encode()
        registry.atomic(self.home / 'snapshots' / (digest(raw) + '.json.gz'), gzip.compress(raw, mtime=0))
        registry.refresh(self.home)
        with ZipFile(archive) as kit:
            manifest = json.loads(kit.read('manifest.json'))
            entries = manifest['entries']
            self.assertEqual([(e['hall'], e['seed']) for e in entries], [('SVP', 2), ('Approx-SVP', 1)])
            for entry in entries:
                self.assertEqual(kit.read(entry['file']), b'[-2 1]\n')
                form = kit.read(entry['form_file']).decode()
                self.assertIn(entry['standings_url'], form)
                self.assertIn(f"Random Seed: {entry['seed']}\n", form)
            for path, sha in manifest['files'].items():
                self.assertEqual(digest(kit.read(path)), sha)
        original = archive.read_bytes()
        registry.refresh(self.home)
        self.assertEqual(archive.read_bytes(), original)
        event = dict(id=entries[0]['id'], hall='SVP', status='submitted',
                     recorded='2026-01-03', receipt='Local test receipt')
        registry.atomic(self.home / registry.EVENTS, registry.row_bytes([event]))
        registry.refresh(self.home)
        with ZipFile(archive) as kit:
            self.assertEqual([e['seed'] for e in json.loads(kit.read('manifest.json'))['entries']], [1])
            self.assertNotIn(entries[0]['file'], kit.namelist())

    def test_campaign_references_and_research_do_not_enter_review(self):
        from campaign import reference_and_result_documents

        def save(name, data):
            (self.home / name).write_text(json.dumps(data))

        key = [2,4,1]
        sha = digest(self.raw)
        (self.home / 'originals').mkdir()
        (self.home / 'originals/2-4-1.hnf.gz').write_bytes(gzip.compress(self.raw))
        save('original-sources.json', [dict(key=key, missing_member=True)])
        save('supplemental-sources.json', [dict(key=key, hnf_sha256=sha)])
        save('priced.json', [dict(rank=2, conductor=4, seed=1, raw_q=5, word=[-2,1],
                                   track='SVP', position=2, solution='https://example.com/result',
                                   contestant='Posted author', structure='no', submitted='2026-01-01',
                                   payload_sha256=digest(b'[-2 1]\n'))])
        save('snapshots.json', {'SVP': dict(saved_utc='2026-01-02T00:00:00Z')})
        result = dict(key=key, word=[2,-1], q=5, recipe=['rotation','SVP',2,2], cpu=1.0)
        save('broad-result.json', [result])
        save('verified.json', [dict(key=key, hnf=True, genuine_polynomial=True, hnf_sha256=sha,
                                    word_sha256=digest(b'[2,-1]'), recipe=result['recipe'], q=5)])
        self.assertEqual(registry.ingest(self.home, reference_and_result_documents(self.home)), (2,2))
        rows, selected = registry.refresh(self.home)
        self.assertEqual(selected, [])
        self.assertEqual(registry.queue_choices(rows, selected), {})
        obs = [row['observations'][0] for row in rows]
        self.assertEqual({o['disposition'] for o in obs}, {'reference', 'research'})
        self.assertTrue(all('Posted author' in o['attribution'] for o in obs))
        result['word'] = [-2,1]
        save('broad-result.json', [result])
        with self.assertRaisesRegex(ValueError, 'Unverified'):
            list(reference_and_result_documents(self.home))


if __name__=='__main__':
    unittest.main()
