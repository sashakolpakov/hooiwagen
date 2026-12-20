import csv
import gzip
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest

from registry import entry_id, SCHEMA
from strict_campaign import add_posting_campaign, add_strict_campaign, HEADER, strict_observation
from verification import digest, vector_text


class StrictCampaignTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.home = Path(folder.name)
        (self.home/'evidence').mkdir()
        self.db = sqlite3.connect(':memory:')
        self.addCleanup(self.db.close)
        self.db.execute('PRAGMA foreign_keys=ON')
        self.db.executescript(SCHEMA)
        self.db.executescript("""
            CREATE TABLE routed_entries(entry_id,source_group,hall);
            CREATE TABLE organizer_postings(hall,snapshot_sha,idx,seed,vector_sha,q);
            CREATE TABLE active_captures(hall,snapshot_sha);
            CREATE TABLE hall_dimensions(hall,rank,source_group,posting_count,public_q,public_score);
            CREATE TABLE generator_samples(hnf_sha,hall_scope);
            CREATE TABLE test_dimension_origins(rank PRIMARY KEY, origin);
            CREATE VIEW dimension_opportunities AS
                SELECT d.hall,d.rank,d.public_q,d.public_score,
                       coalesce(o.origin,'download') AS dimension_origin
                FROM hall_dimensions d LEFT JOIN test_dimension_origins o USING(rank)
                WHERE d.source_group='project';
            INSERT INTO active_captures VALUES('Approx-SVP','snapshot'),('SVP','snapshot');
            INSERT INTO hall_dimensions VALUES('Approx-SVP',2,'project',1,'20',4),
                                              ('SVP',2,'project',0,NULL,NULL);
        """)
        self.rows = []
        self.review = []
        self.support = self.receipt(b'Signed review of the producing route')

    def receipt(self, raw):
        sha = digest(raw)
        (self.home/'evidence'/f'{sha}.gz').write_bytes(gzip.compress(raw))
        return sha

    def add_word(self, word, seed, hall='Approx-SVP'):
        text = vector_text(word)
        vsha = digest(text.encode())
        basis = digest(f'fixture {seed}'.encode())
        ident = entry_id(basis, vsha)
        self.db.execute('INSERT OR IGNORE INTO inputs VALUES(?,?,?,?,?,?)',
                        (basis,4,seed,2,'100','unused'))
        path = f'{ident}.txt'
        (self.home/path).write_text(text)
        q = str(sum(x*x for x in word))
        self.db.execute('INSERT INTO entries VALUES(?,?,?,?,?,?,?)',
                        (ident,basis,q,vsha,path,'0',1))
        self.db.execute("INSERT INTO routed_entries VALUES(?,'project',?)", (ident,hall))
        row = dict(id=ident,q=q,hnf_sha=basis,vector_sha=vsha,observations=[])
        self.rows.append(row)
        return row

    def observe(self, row, name, status=None, source_group='project', ideal_use='yes'):
        sha = self.receipt(name.encode())
        row['observations'].append(dict(method=name, ideal_use=ideal_use, attribution='Project',
                                        source=name, source_sha=sha, source_group=source_group,
                                        disposition='research'))
        if status:
            self.review.append([row['id'],sha,status,'Checked production route',self.support])
        return sha

    def install(self):
        if self.review:
            with (self.home/'acquisition-reviews.tsv').open('w',newline='',encoding='utf-8') as out:
                writer = csv.writer(out, delimiter='\t', lineterminator='\n')
                writer.writerow(HEADER)
                writer.writerows(self.review)
        add_strict_campaign(self.db,self.home,self.rows)

    def test_online_only_dimension_requires_the_exact_served_input(self):
        self.db.execute("INSERT INTO test_dimension_origins VALUES(2,'online_generator')")
        served = self.add_word([2, 2], 1)
        other = self.add_word([2, 1], 2)
        self.observe(served, 'Served original', 'hooiwagen_only')
        self.observe(other, 'Locally generated original', 'hooiwagen_only')
        self.db.execute("INSERT INTO generator_samples VALUES(?,'online_verified')", (served['hnf_sha'],))
        self.install()
        self.assertEqual(self.db.execute("SELECT entry_id FROM strict_pending").fetchall(), [(served['id'],)])

    def test_routes_and_evidence_scoped_to_acquisition(self):
        word = self.add_word([2,2],1)
        self.observe(word,'stock producing path','stock_in_chain',ideal_use='no')
        pure = self.observe(word,'independent path','hooiwagen_only')
        small = self.add_word([0,1],2)
        self.observe(small,'promising label but no chain review')
        undeclared = self.add_word([1,1],3)
        self.observe(undeclared,'unknown form field','hooiwagen_only',ideal_use='unknown')
        self.install()
        self.assertEqual(self.db.execute('SELECT entry_id,source_sha,comparison FROM strict_pending').fetchall(),
                         [(word['id'],pure,'strict')])
        self.assertEqual(strict_observation(word,pure)['ideal_use'],'yes')
        self.assertEqual(self.db.execute('SELECT status FROM acquisition_reviews WHERE entry_id=?',
                                         (small['id'],)).fetchone(),('unreviewed',))
        self.assertEqual(self.db.execute("SELECT reviewed_qualifiers FROM strict_slot_status WHERE hall='SVP'").fetchone(), (0,))

    def test_excludes_prior_signed_actions_but_keeps_a_distinct_other_hall_same_fixture(self):
        listed_sign = self.add_word([0,1],1)
        opposite = digest(vector_text([0,-1]).encode())
        self.db.execute("INSERT INTO organizer_postings VALUES('SVP','past',4,1,?,'1')",(opposite,))
        historical = self.add_word([1,1],2)
        previously_submitted = self.add_word([-1,-1],2)
        self.db.execute("INSERT INTO submission_events VALUES(?,'Approx-SVP','withdrawn','date','receipt')",
                        (previously_submitted['id'],))
        same_fixture = self.add_word([1,2],3)
        self.db.execute("INSERT INTO organizer_postings VALUES('SVP','snapshot',4,3,'else','4')")
        display_tie = self.add_word([4,1],5)
        winner = self.add_word([2,2],6)
        other = self.add_word([3,1],7)
        vacant = self.add_word([3,2],8,'SVP')
        for i,r in enumerate(self.rows):
            self.observe(r,str(i),'hooiwagen_only')
        self.install()
        selected = self.db.execute('SELECT entry_id,comparison FROM strict_pending ORDER BY hall').fetchall()
        self.assertEqual(selected,[(same_fixture['id'],'strict'),(vacant['id'],'vacant')])
        statuses = dict(self.db.execute('SELECT entry_id,eligibility FROM strict_qualified'))
        self.assertEqual(statuses[listed_sign['id']], 'submitted or published')
        self.assertEqual(statuses[historical['id']], 'submitted or published')
        self.assertEqual(statuses[same_fixture['id']], 'eligible')
        self.assertEqual(statuses[display_tie['id']], 'eligible')
        self.assertEqual(statuses[winner['id']], 'eligible')
        self.assertEqual(statuses[other['id']], 'eligible')

    def test_selects_exact_improvement_with_same_display_beyond_64_bits(self):
        base = 10**12
        self.db.execute("UPDATE hall_dimensions SET public_q=?,public_score=? WHERE hall='Approx-SVP'",
                        (str(base*base + 4), base))
        gain = self.add_word([base,1],1)
        tied = self.add_word([base,2],2)
        longer = self.add_word([base,3],3)
        for row in (gain,tied,longer):
            self.observe(row,row['id'],'hooiwagen_only')
        self.install()
        self.assertEqual(self.db.execute('SELECT entry_id,score,comparison FROM strict_pending').fetchall(),
                         [(gain['id'],base,'shorter_exact_display_tied')])
        self.assertEqual(self.db.execute("SELECT count(*) FROM strict_qualified WHERE eligibility='eligible'").fetchone(),(1,))

    def test_declared_route_must_be_a_project_observation_on_named_word(self):
        one = self.add_word([1,1],1)
        two = self.add_word([0,1],2)
        sha = self.observe(one,'produced for another entry')
        self.observe(two,'produced for another entry',source_group='public_derived')
        self.review.append([two['id'],sha,'hooiwagen_only','Checked',self.support])
        with self.assertRaisesRegex(ValueError,'not a project source'):
            self.install()

    def test_rejects_tampered_supporting_receipt(self):
        one = self.add_word([1,1],1)
        self.observe(one,'actual source','stock_in_chain')
        (self.home/'evidence'/f'{self.support}.gz').write_bytes(gzip.compress(b'wrong'))
        with self.assertRaisesRegex(ValueError,'damaged archived receipt'):
            self.install()

    def test_missing_review_file_is_unreviewed(self):
        one = self.add_word([1,1],1)
        self.observe(one,'eligible, no evidence of production chain')
        self.install()
        self.assertEqual(self.db.execute('SELECT status FROM acquisition_reviews').fetchone(),('unreviewed',))
        self.assertEqual(self.db.execute('SELECT * FROM strict_pending').fetchall(),[])

    def test_every_public_row_gets_distinct_input_and_dimension_comparisons(self):
        base = 10**12
        leader = self.add_word([base, 2], 1)
        previous = self.add_word([base, 3], 1)
        for name in ('first receipt', 'second receipt'):
            self.observe(leader, name, 'hooiwagen_only')
        self.observe(self.add_word([1, 0], 1), 'excluded', 'stock_in_chain')
        self.observe(self.add_word([0, 1], 1), 'unreviewed')
        self.observe(self.add_word([2, 0], 1, 'SVP'), 'other hall', 'hooiwagen_only')
        other = self.add_word([base, 1], 2)
        self.observe(other, 'other seed', 'hooiwagen_only')
        self.db.execute("UPDATE hall_dimensions SET public_q=?, public_score=? WHERE hall='Approx-SVP'",
                        (leader['q'], base))
        self.install()
        self.db.executescript("""
            CREATE TABLE posting_standings(hall,position,rank,public_entry_id,public_q);
            CREATE VIEW reader_posting_coverage AS
                SELECT hall, position, 'checked' AS status, 1 AS row_calls,
                       1 AS completed_row_calls, 0 AS output_count FROM posting_standings;
        """)
        self.db.executemany("INSERT INTO posting_standings VALUES ('Approx-SVP',?,2,?,?)", [
            (1, leader['id'], leader['q']), (2, previous['id'], previous['q']),
            (3, None, str(base**2 + 25))])
        add_posting_campaign(self.db)
        rows = self.db.execute("""
            SELECT strict_same_input_entry_id, strict_same_input_verdict, strict_dimension_entry_id,
                   strict_dimension_verdict, strict_pending_entry_id, strict_pending_comparison
            FROM posting_campaign_standings ORDER BY position""").fetchall()
        expected = (other['id'], 'shorter', other['id'], 'shorter_exact_display_tied')
        self.assertEqual(rows, [(leader['id'], 'equal squared length', *expected),
                                (leader['id'], 'shorter', *expected),
                                (None, 'awaiting HNF', *expected)])


if __name__ == '__main__':
    unittest.main()
