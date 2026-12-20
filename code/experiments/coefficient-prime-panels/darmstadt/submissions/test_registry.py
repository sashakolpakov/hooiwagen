import csv
import gzip
import io
import json
import sqlite3
import tempfile
import unittest
from contextlib import closing, redirect_stdout
from pathlib import Path
from unittest.mock import patch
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
        self.assertEqual(selected,[])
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

    def test_failed_rebuild_cleans_scratch_files_and_keeps_published_database(self):
        self.sync(self.doc)
        registry.refresh(self.home)
        published = self.home / registry.DATABASE
        before = published.read_bytes()

        def fail_during_build(db, *_):
            self.assertEqual(db.execute('PRAGMA database_list').fetchone()[2], '')
            scratch, = self.home.glob('.registry-build-*')
            (scratch / 'leftover-journal').write_bytes(b'temporary transaction data')
            raise OSError('simulated failed rebuild')

        with patch('hall_assessment.add_assessment', side_effect=fail_during_build):
            with self.assertRaisesRegex(OSError, 'simulated failed rebuild'):
                registry.refresh(self.home)
        self.assertEqual(published.read_bytes(), before)
        self.assertEqual(list(self.home.glob('.registry-build-*')), [])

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

        # Removing the only posting at an unadvertised rank leaves two vacant hall slots.
        for hall in halls.values():
            hall.update(saved_utc='2026-01-03T00:00:00Z', sha256='b'*64)
        data = json.dumps(dict(halls=halls, postings=[])).encode()
        registry.atomic(self.home/'snapshots'/(digest(data)+'.json.gz'), gzip.compress(data,mtime=0))
        registry.refresh(self.home)
        with closing(sqlite3.connect(self.home / registry.DATABASE)) as db:
            slots = db.execute('''SELECT hall,posting_count,public_q,public_score
                FROM strict_slot_status WHERE rank=2 ORDER BY hall''').fetchall()
            self.assertEqual(slots, [('Approx-SVP',0,None,None), ('SVP',0,None,None)])
            self.assertEqual(db.execute('SELECT count(*) FROM current_public_entries').fetchone(), (0,))

    def test_historical_review_uses_hall_evidence_and_submission_history(self):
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

    def run_command(self, command):
        with patch('sys.argv', ['registry.py', '--store', str(self.home), command]), redirect_stdout(io.StringIO()) as out:
            registry.main()
        return out.getvalue()

    def test_active_queues_require_the_reviewed_acquisition_and_exclude_prior_signs(self):
        from strict_campaign import HEADER

        # Use a saved signed row and a separate observation of the identical row.
        (self.home / 'method-receipt').write_text('Synthetic original-input acquisition.')
        method = dict(self.doc, method='End-to-end test method', attribution='Hooiwagen',
                      source='method-receipt', ideal_use='yes')
        form_note = 'This signed result meets the Approx-SVP threshold.'
        self.sync(self.doc, method, dict(method, form_note=form_note))
        halls = {h: dict(saved_utc='2026-01-02T00:00:00Z') for h in ('Approx','SVP')}
        raw = json.dumps(dict(halls=halls, postings=[])).encode()
        registry.atomic(self.home / 'snapshots' / (digest(raw) + '.json.gz'), gzip.compress(raw,mtime=0))
        registry.atomic(self.home / 'organizer-catalog' / 'dimensions.csv',
                        b'rank,archive_url\n2,https://example.com/catalog/2.zip\n')
        rows, pending = registry.refresh(self.home)
        self.assertEqual(pending, [])
        self.assertEqual(len(self.run_command('queue').splitlines()), 1)
        entry = rows[0]
        receipt = digest((self.home/'method-receipt').read_bytes())
        def review(status):
            with (self.home/'acquisition-reviews.tsv').open('w', newline='') as handle:
                w = csv.writer(handle, delimiter='\t')
                w.writerow(HEADER)
                w.writerow([entry['id'], receipt, status, 'Synthetic acquisition review', receipt])

        def check_exports(expected):
            for name in ('Darmstadt-Approx-SVP.zip','Darmstadt-Review.zip'):
                with self.subTest(archive=name), ZipFile(self.home/name) as kit:
                    m = json.loads(kit.read('manifest.json'))
                    self.assertEqual([e['id'] for e in m['entries']], expected)
                    if name == 'Darmstadt-Approx-SVP.zip':
                        guide = kit.read('START-HERE.txt').decode()
                        self.assertNotIn('Reference: \n', guide)
                    else:
                        cutoff = 'CERTIFIED-CUTOFF-COMMENTS.csv'
                        self.assertEqual(kit.read(cutoff), (self.home/cutoff).read_bytes())
                        self.assertIn(cutoff, m['files'])
                        self.assertIn(cutoff.encode(), kit.read('START-HERE.txt'))
                    for e in m['entries']:
                        self.assertEqual(e['source_sha'], receipt)
                        self.assertEqual(e['method'], 'End-to-end test method')
                        self.assertEqual(e['note'], f"{form_note} Hooiwagen repository {e['repository_url']}")
                        self.assertEqual(e['repository_url'], 'https://github.com/sashakolpakov/hooiwagen')
                        self.assertEqual(kit.read(e['file']), b'[-2 1]\n')
                        if name=='Darmstadt-Review.zip':
                            form = kit.read(e['form_file']).decode()
                            self.assertIn(receipt, form)
                            self.assertIn(form_note, form)
                            self.assertEqual(e['svp_q_max'], '1')
                            self.assertIn('integer squared norm for SVP: 1\n', form)
                    for path, sha in m['files'].items():
                        self.assertEqual(digest(kit.read(path)), sha)
            ready = json.loads((self.home/'ready'/'manifest.json').read_text())
            self.assertEqual([e['id'] for e in ready['entries']], expected)
            with (self.home/'STRICT-CAMPAIGN.csv').open(newline='') as f:
                self.assertEqual([r['entry_id'] for r in csv.DictReader(f)], expected)
            with (self.home/'HALL-DIMENSIONS.csv').open(newline='') as f:
                slots = list(csv.DictReader(f))
            self.assertEqual([(s['hall'],s['rank']) for s in slots], [('Approx-SVP','2'),('SVP','2')])
            self.assertEqual([s['strict_pending_entry_id'] for s in slots if s['strict_pending_entry_id']], expected)
            self.assertEqual([(s['strict_pending_score'],s['strict_pending_comparison'])
                              for s in slots if s['strict_pending_entry_id']], [('2','vacant')] * len(expected))
            self.assertEqual(self.run_command('queue').count(receipt), len(expected))

        check_exports([])
        review('stock_in_chain')
        registry.refresh(self.home)
        check_exports([])
        review('hooiwagen_only')
        registry.refresh(self.home)
        check_exports([entry['id']])
        original = (self.home / 'Darmstadt-Review.zip').read_bytes()
        registry.refresh(self.home)
        self.assertEqual((self.home / 'Darmstadt-Review.zip').read_bytes(), original)

        self.sync(dict(self.doc, word=[2,-1]))
        opposite = next(r for r in registry.load_rows(self.home/registry.LEDGER) if r['id'] != entry['id'])
        event = dict(id=opposite['id'], hall='Approx-SVP', status='submitted',
                     recorded='2026-01-03', receipt='Local test receipt')
        registry.atomic(self.home/registry.EVENTS, registry.row_bytes([event]))
        registry.refresh(self.home)
        check_exports([])
        self.assertFalse(list((self.home/'ready').glob('rank-*.txt')))

    def test_generator_credit_uses_review_of_the_signed_acquisition(self):
        from strict_campaign import HEADER

        form_note = 'Generator-only input, exact minimum verified.'
        self.sync(dict(self.doc, form_note=form_note))
        entry, = registry.load_rows(self.home / registry.LEDGER)
        receipt = entry['observations'][0]['source_sha']
        registry.atomic(self.home / 'organizer-catalog' / 'generated-inputs.csv', (
            'rank,idx,seed,hnf_sha256,source_url,observed_utc\n'
            f'2,4,1,{entry["hnf_sha"]},https://example.com/generator,2026-01-02T00:00:00Z\n'
        ).encode())
        for status, expected in [('stock_in_chain', ''), ('hooiwagen_only', entry['id'])]:
            with self.subTest(status=status):
                with (self.home / 'acquisition-reviews.tsv').open('w', newline='') as handle:
                    writer = csv.writer(handle, delimiter='\t')
                    writer.writerow(HEADER)
                    writer.writerow([entry['id'], receipt, status, 'Synthetic acquisition review', receipt])
                _, pending = registry.refresh(self.home)
                self.assertEqual(pending, [])
                with (self.home / 'GENERATOR-ONLY.csv').open(newline='') as handle:
                    record, = csv.DictReader(handle)
                self.assertEqual(record['id'], entry['id'])
                self.assertEqual(record['hooiwagen_entry_id'], expected)
                self.assertEqual(record['hooiwagen_end_to_end_reviewed'], '1' if expected else '')
                self.assertEqual(record['hooiwagen_reviewed_form_note'], form_note if expected else '')

        halls = {h: dict(saved_utc='2026-01-02T00:00:00Z') for h in ('Approx', 'SVP')}
        raw = json.dumps(dict(halls=halls, postings=[])).encode()
        registry.atomic(self.home / 'snapshots' / (digest(raw) + '.json.gz'), gzip.compress(raw, mtime=0))
        _, pending = registry.refresh(self.home)
        self.assertEqual(pending, [])
        url = 'https://www.latticechallenge.org/ideallattice-challenge/generator.php'
        registry.atomic(self.home / 'organizer-catalog' / 'generated-inputs.csv', (
            'rank,idx,seed,hnf_sha256,source_url,observed_utc,hall_scope\n'
            f'2,4,1,{entry["hnf_sha"]},{url},2026-01-02T00:00:00Z,online_verified\n'
        ).encode())
        _, pending = registry.refresh(self.home)
        self.assertEqual(pending, [])
        with (self.home / 'STRICT-CAMPAIGN.csv').open(newline='') as handle:
            record, = csv.DictReader(handle)
        self.assertEqual(record['dimension_origin'], 'online_generator')
        self.assertEqual(record['entry_id'], entry['id'])
        self.assertIn(url, record['submission_comment'])
        # Keep the verified example in the archive, outside the organizer queue.
        self.assertEqual(len(self.run_command('queue').splitlines()), 1)
        self.assertIn('0 pending Hooiwagen-only entries across 0 dimension-and-hall slots',
                      (self.home/'WHOLE-LIST.md').read_text())
        for name in ('Darmstadt-Approx-SVP.zip','Darmstadt-Review.zip'):
            with ZipFile(self.home/name) as kit:
                self.assertEqual(json.loads(kit.read('manifest.json'))['entries'], [])
                self.assertFalse(any('rank-' in path for path in kit.namelist()))
        self.assertFalse(list((self.home/'ready').glob('rank-*.txt')))

        # A posting in SVP alone brings this same rank into scope for Approx-SVP.
        payload = '[1 0]\n'
        halls['SVP'].update(sha256='1'*64, url='https://example.com/hall',
                            saved_utc='2026-01-03T00:00:00Z')
        posting = dict(track='SVP', position=1, rank=2, conductor=4, seed=0, score=1, raw_q=1,
                       payload=payload, payload_sha256=digest(payload.encode()), contestant='Test',
                       solution='https://example.com/other', submitted='2026-01-01', structure='no')
        raw = json.dumps(dict(halls=halls, postings=[posting])).encode()
        registry.atomic(self.home / 'snapshots' / (digest(raw) + '.json.gz'), gzip.compress(raw, mtime=0))
        _, pending = registry.refresh(self.home)
        self.assertEqual([(r['id'], r['dimension_origin']) for r in pending], [(entry['id'], 'posted')])
        self.assertIn('1 pending Hooiwagen-only entry across 2 dimension-and-hall slots',
                      (self.home/'WHOLE-LIST.md').read_text())
        for name in ('Darmstadt-Approx-SVP.zip','Darmstadt-Review.zip'):
            with ZipFile(self.home/name) as kit:
                self.assertEqual([e['id'] for e in json.loads(kit.read('manifest.json'))['entries']], [entry['id']])

    def test_review_includes_only_cutoff_comments_on_listed_dimensions(self):
        self.sync(self.doc)
        rows, _ = registry.refresh(self.home)
        with closing(sqlite3.connect(self.home / registry.DATABASE)) as db:
            for rank, scope in enumerate(('listed_dimension', 'online_generated_dimension', 'generator_only'), 1):
                db.execute('INSERT INTO certified_cutoff_comments VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',
                           (str(rank),'SVP',rank,1,2,scope,'1','2','1','proof','url','comment'))
            db.commit()
        registry.write_review_packages(self.home, rows)
        with ZipFile(self.home/'Darmstadt-Review.zip') as kit:
            sheet = kit.read('CERTIFIED-CUTOFF-COMMENTS.csv').decode()
            self.assertEqual([r['scope'] for r in csv.DictReader(io.StringIO(sheet))], ['listed_dimension'])
        with closing(sqlite3.connect(self.home / registry.DATABASE)) as db:
            self.assertEqual(db.execute('SELECT count(*) FROM certified_cutoff_comments').fetchone()[0], 3)

    def test_named_online_checks_apply_only_after_all_inputs_match(self):
        import importlib.util
        import sys
        path = registry.HOME/'organizer-catalog'/'generated_inputs.py'
        spec = importlib.util.spec_from_file_location('generated_inputs', path)
        tool = importlib.util.module_from_spec(spec)
        with patch.object(sys, 'path', sys.path.copy()):
            spec.loader.exec_module(tool)
        tool.BASE = self.home
        tool.RECEIPT = self.home/'organizer-catalog'/'generated-inputs.csv'
        second = self.raw.replace(b'2 4 1', b'2 4 2')
        (self.home/'second').write_bytes(second)
        self.sync(self.doc, dict(self.doc, seed=2, hnf='second'))
        registry.refresh(self.home)
        original = ('rank,idx,seed,hnf_sha256,source_url,observed_utc,hall_scope\n' + ''.join(
            f'2,4,{seed},{digest(raw)},{tool.GENERATOR},2026-01-02T00:00:00Z,archive\n'
            for seed, raw in enumerate((self.raw, second), 1))).encode()
        registry.atomic(tool.RECEIPT, original)

        def request(*options):
            with patch('sys.argv', [str(path), *options]), redirect_stdout(io.StringIO()):
                tool.main()

        with patch.object(tool, 'sample', side_effect=[self.raw, b'mismatch']):
            with self.assertRaisesRegex(ValueError, 'bytes changed'):
                request('--verify-online','4','1','--verify-online','4','2')
        self.assertEqual(tool.RECEIPT.read_bytes(), original)
        with patch.object(tool, 'sample', return_value=second) as fetch:
            with self.assertRaisesRegex(ValueError, 'exactly one receipt'):
                request('--verify-online','4','3')
            request('--verify-online','4','2')
            request()
            fetch.assert_called_once_with(4, 2)
        self.assertEqual(tool.RECEIPT.read_bytes().splitlines()[1], original.splitlines()[1])
        self.assertTrue(tool.RECEIPT.read_bytes().endswith(b',online_verified\n'))
        with patch.object(tool, 'sample', side_effect=[self.raw, second]):
            request('--refresh')
        with tool.RECEIPT.open() as source:
            self.assertEqual([r['hall_scope'] for r in csv.DictReader(source)],
                             ['archive', 'online_verified'])
        self.assertEqual(registry.refresh(self.home)[1], [])

    def test_exact_improvement_with_tied_display_in_both_manual_kits(self):
        from exporter import export_kit, export_review_kit
        # The two-square lengths 9 and 10 both display as 3.
        signed = '[0 3]\n'
        hnf_sha = digest(b'form fixture')
        row = dict(hall='Approx-SVP', rank=2, index=4, seed=1, q='9', cutoff='19', svp_q_max='8',
                   id=registry.entry_id(hnf_sha, digest(signed.encode())), hnf_sha=hnf_sha,
                   vector_text=signed, method='Fixture', ideal_use='yes', note='Fixture note',
                   link='', attribution='Hooiwagen', evidence_note='Fixture review',
                   observed='2026-01-02', snapshot_sha='a'*64, best_q='10', best_score=3,
                   comparison='shorter_exact_display_tied')
        review = self.home/'forms.zip'
        flat = self.home/'flat.zip'
        export_review_kit([row], review)
        export_kit([row], self.home/'ready', flat)
        for path in (review, flat):
            with ZipFile(path) as kit:
                entry, = json.loads(kit.read('manifest.json'))['entries']
                self.assertEqual(entry['comparison'], 'shorter_exact_display_tied')
                self.assertEqual(kit.read(entry['file']).decode(), signed)
                guide = kit.read(entry.get('form_file', 'START-HERE.txt')).decode()
                self.assertIn('rounded score stays tied', guide)
        export_review_kit([dict(row, hall='SVP', svp_q_max='9')], review)
        with ZipFile(review) as kit:
            entry, = json.loads(kit.read('manifest.json'))['entries']
            self.assertIn('integer squared norm for SVP: 9\n', kit.read(entry['form_file']).decode())
        for wrong in (dict(row, best_q='9'), dict(row, best_score=4), dict(row, comparison='strict'),
                      dict(row, hall='SVP'), dict(row, svp_q_max='9')):
            with self.assertRaises(ValueError):
                export_review_kit([wrong], review)

    def test_hall_and_minimum_rebuilds_are_independent(self):
        self.sync(self.doc)
        self.run_command('rebuild')
        self.run_command('verify')
        minimum_db = self.home/'certified-minima.sqlite3'
        self.assertFalse(minimum_db.exists())
        self.run_command('rebuild-minima')
        self.run_command('verify-minima')
        self.assertTrue(minimum_db.is_file())
        # An unreadable proof archive belongs exclusively to the minima commands.
        (self.home/'certified-minima').mkdir()
        self.run_command('rebuild')
        self.run_command('verify')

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
