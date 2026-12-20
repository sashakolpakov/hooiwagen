import gzip
import json
import sqlite3
from contextlib import closing
import unittest

from method_credit import METHOD_AND_STOCK, NATIVE, STOCK, RANK16_EVIDENCE, acquisition, classify_entries
from method_credit import PHASE_ARCHIVE, archive_phase_returns
from method_credit import RANK220_BASIS, RANK220_HNF, RANK220_RECEIPT, rank220_basis
from registry import HOME, entry_id, load_rows, vecfile
from verification import digest, parse_vector, vector_text, wire_bytes


class MethodCreditTest(unittest.TestCase):
    def test_empty_slot_tracks_method_trials_separately_from_stock_and_qualification(self):
        with closing(sqlite3.connect((HOME / 'entries.sqlite3').as_uri() + '?mode=ro', uri=True)) as src:
            with closing(sqlite3.connect(':memory:')) as db:
                src.backup(db)
                rank = db.execute('SELECT max(rank)+2 FROM hall_dimensions').fetchone()[0]
                for hall in ('SVP', 'Approx-SVP'):
                    for group in ('project', 'public_derived'):
                        db.execute("""INSERT INTO hall_dimensions(hall,rank,source_group,posting_count)
                                      VALUES(?,?,?,0)""", (hall, rank, group))
                fields = """SELECT rank_trial_documented,native_entry_id,native_also_stock FROM dimension_standings
                            WHERE rank=? ORDER BY hall"""
                trial = """INSERT INTO benchmark_trials(run,batch,rank,idx,seed,outcome)
                           VALUES('test',?,?,1,0,'cpu_guard')"""
                db.execute(trial, ('listed-164', rank))
                self.assertEqual(db.execute(fields, (rank,)).fetchall(), [(0, None, None)] * 2)
                db.execute(trial, ('hooiwagen-closed-ball', rank))
                self.assertEqual(db.execute(fields, (rank,)).fetchall(), [(1, None, None)] * 2)

    def test_generator_controls_credit_the_emitted_word_and_preserve_stock_cap(self):
        ids = {
            'c78ece39bb1721436e31c5bc1920097de520edcab236d50f5b5edc24098dc4a4': (2636046, 2636046),
            '9b54b6c08619f805b334a8822a3f9bc06b171828e3d1135ccdbd4182859d741e': (3163357, 3134930),
        }
        credits = classify_entries(HOME, only_ids=ids)
        for ident, (stock, minimum) in ids.items():
            with self.subTest(minimum=minimum):
                c = credits[ident]
                self.assertEqual(c['classification'], NATIVE)
                self.assertFalse(c['also_stock'])
                self.assertIn(f'cap {stock}.', c['reason'])
                receipt = json.loads(wire_bytes(HOME / 'evidence' / (c['source_sha'] + '.gz')))
                obs = dict(source_group='project', disposition='research', source=c['source'], source_sha=c['source_sha'])
                row = dict(rank=c['rank'], index=c['idx'], seed=c['seed'], q=minimum, hnf_sha=receipt['original'])
                word = parse_vector((HOME / c['vector_file']).read_text())
                self.assertEqual(word, receipt['one'])
                opposite = [-x for x in word]
                other_id = entry_id(row['hnf_sha'], digest(vector_text(opposite).encode()))
                with self.assertRaisesRegex(ValueError, 'signed archived output'):
                    acquisition(HOME, dict(row, id=other_id), obs, lambda _: receipt, opposite, {})

    def test_archived_phase_rows_bind_matrix_sign_operation_and_identity(self):
        path = HOME / PHASE_ARCHIVE.parent / 'fixture-results/54-81-0.json.gz'
        raw = path.read_bytes()
        sha = digest(raw)
        receipt = json.loads(gzip.decompress(raw))
        basis, checked = archive_phase_returns(HOME, sha, receipt)
        item = next(r for r in receipt['results'] if r['recipe'][0] == 'two rotations')
        word = item['word']
        row = dict(rank=basis.rank, index=basis.index, seed=basis.seed, hnf_sha=basis.sha,
                   q=str(item['out_q']), id=entry_id(basis.sha, digest(vector_text(word).encode())))
        obs = dict(source_group='project', disposition='research', source_sha=sha,
                   source='/archive-row-phase/fixture-results/54-81-0.json.gz')
        self.assertEqual(checked[tuple(word)][0], NATIVE)
        self.assertEqual(acquisition(HOME, row, obs, lambda _: receipt, word, {})[0], NATIVE)
        stock = next(r for r in receipt['results'] if r['out_q'] == r['q'])
        self.assertEqual(checked[tuple(stock['word'])][0], STOCK)
        with self.assertRaisesRegex(ValueError, 'signed output'):
            acquisition(HOME, dict(row, id='0'*64), obs, lambda _: receipt, word, {})
        item['recipe'][2] *= -1
        with self.assertRaisesRegex(ValueError, 'two-rotation identity'):
            archive_phase_returns(HOME, sha, receipt)
        item['recipe'][2] *= -1
        item['sources'][0]['row_sign'] *= -1
        with self.assertRaisesRegex(ValueError, 'donor matrix digest mismatch'):
            archive_phase_returns(HOME, sha, receipt)

    def test_rank220_returns_bind_donor_rotation_and_stock_comparison(self):
        receipt = json.loads(wire_bytes(HOME/'evidence'/(RANK220_RECEIPT+'.gz')))
        matrix = rank220_basis(HOME,wire_bytes(HOME/'evidence'/(RANK220_BASIS+'.gz')))
        raw = {RANK220_RECEIPT: receipt, RANK220_BASIS: matrix}
        obs = dict(source='archived',source_group='project',disposition='research',source_sha=RANK220_RECEIPT)
        input_row = dict(rank=220,index=253,seed=0,hnf_sha=RANK220_HNF)
        entries = receipt['strict_eligible_returns']
        self.assertEqual(len(entries),68)
        for item in entries:
            r = dict(input_row,q=item['q'])
            credit,_ = acquisition(HOME,r,obs,raw.__getitem__,item['word'],{})
            self.assertEqual(credit,NATIVE)
        self.assertEqual((min(matrix[2]),min(i['q'] for i in entries)),(7394869175,8056569317))

        item = entries[0]
        r = dict(input_row,q=item['q'])
        for changed in (dict(item,row=-1),dict(item,recipe=['rotate',0]),
                        dict(item,incoming_up_to_sign=True),dict(item,donor_q=item['donor_q']+1)):
            raw[RANK220_RECEIPT] = dict(receipt,strict_eligible_returns=[changed])
            with self.subTest(field=next(k for k in item if item[k]!=changed[k])), self.assertRaises(ValueError):
                acquisition(HOME,r,obs,raw.__getitem__,item['word'],{})
        raw[RANK220_RECEIPT] = dict(receipt,routine_sha256='0'*64)
        with self.assertRaisesRegex(ValueError,'fixture'):
            acquisition(HOME,r,obs,raw.__getitem__,item['word'],{})

    def test_incomplete_run_credits_only_the_emitted_sign(self):
        sha = '51a12d0fdcc1dfe461f469405cface6725bfc5b75590cbc13e87390614e2f3c1'
        raw = wire_bytes(HOME/'evidence'/(sha+'.gz'))
        self.assertEqual(digest(raw), sha)
        receipt = json.loads(raw)
        record = next(item for item in receipt['records'] if item['line'] == 6)
        row = {k: receipt[k] for k in ('rank', 'index', 'seed', 'hnf_sha')}
        row.update(id=record['entry_id'], q=str(record['q']))
        obs = dict(disposition='research', source_group='project', source='archived', source_sha=sha)
        word = record['word']
        self.assertEqual(acquisition(HOME, row, obs, lambda _: receipt, word, {})[0], METHOD_AND_STOCK)
        opposite = [-v for v in word]
        row['id'] = entry_id(row['hnf_sha'], digest(vector_text(opposite).encode()))
        with self.assertRaisesRegex(ValueError, 'incomplete run'):
            acquisition(HOME, row, obs, lambda _: receipt, opposite, {})

    def test_released_ball_method_requires_the_recorded_signed_coordinates(self):
        sha = '6d1ac6bb1860d8aabe1db412870ecce5b639b9bddd19b954cdb2da26ee0e854d'
        data = wire_bytes(HOME/'evidence'/(sha+'.gz'))
        self.assertEqual(digest(data),sha)
        receipt = json.loads(data)
        word = receipt['words'][0]
        row = {k:receipt[k] for k in ('rank','index','seed','hnf_sha')}
        row['q'] = str(sum(x*x for x in word))
        obs = dict(disposition='research',source_group='project',source='archived',source_sha=sha)
        self.assertEqual(acquisition(HOME,row,obs,lambda _:receipt,word,{})[0],NATIVE)
        altered = word[::-1]
        self.assertNotIn(altered,receipt['words'])
        with self.assertRaisesRegex(ValueError,'closed-ball return'):
            acquisition(HOME,row,obs,lambda _:receipt,altered,{})

    def test_rank16_credit_requires_membership_in_actual_shell(self):
        raw = wire_bytes(HOME/'evidence'/(RANK16_EVIDENCE+'.gz'))
        self.assertEqual(digest(raw), RANK16_EVIDENCE)
        receipt = json.loads(raw)
        verified = json.loads(receipt['files']['verified.json'])
        words = json.loads(receipt['files']['signed-ball.json'])
        self.assertEqual((len(words),len(set(map(tuple,words)))),(32,32))
        ident = entry_id(verified['input_sha256'],digest(vector_text(words[0]).encode()))
        c = classify_entries(HOME,only_ids=[ident])[ident]
        self.assertEqual(c['classification'],NATIVE)
        self.assertTrue(c['also_stock'])
        row = dict(id=ident,rank=16,index=32,seed=0,q=verified['squared_minimum'],hnf_sha=verified['input_sha256'])
        obs = dict(disposition='research',source_group='project',source=c['source'],source_sha=RANK16_EVIDENCE)
        wrong = list(words[0]); wrong[0],wrong[1] = wrong[1],wrong[0]
        self.assertNotIn(wrong,words)
        with self.assertRaisesRegex(ValueError,'trial outputs'):
            acquisition(HOME,row,obs,lambda _:receipt,wrong,{})

    def test_stock_antipodes_in_single_entry_preflight(self):
        rows = load_rows(HOME / 'catalog.jsonl')
        by_id = {r['id']: r for r in rows}
        # In each pair stock acquired one sign, and a documented method returned the opposite sign.
        pairs = [
            ('4ba59ebbfb2aafa9fb639c5ed9ca9ebdc95999d59a6b328a03ced63d397f5ccb',
             '77c6434b63d78cb0f70b6507c06af146e50350dc9f9d231681f95f0293c3d4df'),
            ('0dee2f977eaa703b0781a2ce6ca3c20f0347cf9731905d59ed39c5fdaa75eeeb',
             '54402711c1f144a58fe26077a26c3f41195517772c93c2f0d0ba853db27f7a22'),
        ]
        for stock, method in pairs:
            with self.subTest(entry=method):
                words = [parse_vector((HOME / vecfile(by_id[k])).read_text()) for k in (stock, method)]
                self.assertEqual(by_id[stock]['hnf_sha'], by_id[method]['hnf_sha'])
                self.assertEqual(words[0], [-x for x in words[1]])
                together = classify_entries(HOME, rows=rows, only_ids=[stock, method])
                self.assertEqual(set(together), {stock, method})
                self.assertEqual(together[stock]['classification'], STOCK)
                self.assertEqual(together[method]['classification'], NATIVE)
                self.assertTrue(together[stock]['also_stock'])
                self.assertTrue(together[method]['also_stock'])
                self.assertEqual(classify_entries(HOME, rows=rows, only_ids=[method]),
                                 {method: together[method]})
                # With only the method sign available, the signed receipt alone has no stock observation.
                without_stock = [r for r in rows if r['id'] != stock]
                self.assertFalse(classify_entries(HOME, rows=without_stock, only_ids=[method])[method]['also_stock'])
