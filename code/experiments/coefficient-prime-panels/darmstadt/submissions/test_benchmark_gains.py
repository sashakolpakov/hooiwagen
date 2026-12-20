import sqlite3
import unittest

from benchmark_gains import format_gains


class SameInputGainsTest(unittest.TestCase):
    def test_best_public_word_per_hall_and_exact_input(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.executescript("""
            CREATE TABLE active_captures(hall, snapshot_sha);
            CREATE TABLE organizer_postings(hall, snapshot_sha, rank, idx, seed,
                                           position, q, matched_entry_id);
            CREATE TABLE entries(id, hnf_sha, q);
            CREATE TABLE strict_qualified(hall, entry_id);
            CREATE TABLE strict_pending(hall, rank, idx, seed, entry_id, comparison);
            INSERT INTO active_captures VALUES ('SVP','now'), ('Approx-SVP','now');
            INSERT INTO entries VALUES ('first','A','100'), ('longer-public','A','900'),
                ('gain','A','64'), ('other-seed','B','60'), ('other-hall','B','4'), ('new','C','49');
            INSERT INTO organizer_postings VALUES
                ('SVP','now',128,256,0,1,'900','longer-public'),
                ('SVP','now',128,256,0,2,'100','first'),
                ('SVP','now',128,256,1,3,'60','other-seed'),
                ('SVP','old',128,256,0,1,'25','first'),
                ('Approx-SVP','now',128,256,1,1,'4','other-hall');
            INSERT INTO strict_qualified VALUES ('SVP','gain'), ('SVP','gain'),
                ('Approx-SVP','other-hall'), ('SVP','new');
            INSERT INTO strict_pending VALUES ('SVP',128,256,2,'new','strict'),
                ('SVP',30,32,0,'local-32','shorter_exact_display_tied');
        """)
        # Two improvements separated by less than a double ULP must still sort
        # in the right order, even though both percentages display as <0.01%.
        q = 10 ** 30
        for index, gap in ((31, 1), (32, 2)):
            hnf = f"hnf-{index}"
            db.executemany("INSERT INTO entries VALUES (?,?,?)", [
                (f"baseline-{index}", hnf, str(q)),
                (f"local-{index}", hnf, str(q-gap)),
            ])
            db.execute("INSERT INTO organizer_postings VALUES ('SVP','now',30,?,0,?,?,?)",
                       (index, index, str(q), f"baseline-{index}"))
            db.execute("INSERT INTO strict_qualified VALUES ('SVP',?)", (f"local-{index}",))
        tables = []

        def capture(headers, rows):
            tables.append(list(rows))
            return ""

        format_gains(db, capture)
        self.assertEqual(tables[0], [("SVP", 4, 3, 3, 0, 0, 1),
                                     ("Approx-SVP", 1, 1, 0, 1, 0, 0)])
        self.assertEqual(tables[1][0], ("SVP", 128, 256, 0, 100, 64, "36.00%", "20.00%", "longer"))
        self.assertEqual([r[2] for r in tables[1][1:]], [32, 31])
        self.assertEqual(tables[1][1][-2:], ("<0.01%", "beats on same input"))
        self.assertEqual([(r[4], r[5], r[-1]) for r in tables[2]],
                         [(60, 49, "no verified match"), (q, q-2, "yes")])
