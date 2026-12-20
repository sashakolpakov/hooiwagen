from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile
import unittest

from profile_generator import DATABASE, REPORT, compare, sample


class GeneratorProfileTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.home = Path(folder.name).resolve()
        with closing(sqlite3.connect(self.home / DATABASE)) as db:
            db.executescript("""
                CREATE TABLE submission_events(entry_id TEXT);
                CREATE TABLE catalog(id TEXT, hall TEXT, rank INTEGER);
                INSERT INTO catalog VALUES ('a','A',1),('b','B',2),('c','C',3);
                INSERT INTO submission_events VALUES ('c'),('c');
                CREATE VIEW generator_only_results AS SELECT * FROM catalog c
                    WHERE NOT EXISTS (SELECT 1 FROM submission_events s WHERE s.entry_id=c.id);
                CREATE VIEW generator_standings AS SELECT * FROM generator_only_results;
            """)
        (self.home / REPORT).write_bytes(b'id,hall,rank\nb,B,2\na,A,1\n')

    def test_pair_order_index_lifetime_and_byte_equality(self):
        before = (self.home / DATABASE).read_bytes()
        result = compare(self.home, 2)
        self.assertEqual([s['version'] for s in result['samples']],
                         ['published', 'indexed', 'indexed', 'published'])
        for s in result['samples']:
            self.assertEqual(s['rows'], 2)
            self.assertEqual('build_index' in s['stages'], s['version'] == 'indexed')
        self.assertEqual(before, (self.home / DATABASE).read_bytes())
        self.assertEqual(set(result['plans']), {'published', 'indexed'})

    def test_changed_csv_and_inconsistent_count_are_rejected(self):
        path = self.home / REPORT
        expected = path.read_bytes()
        path.write_bytes(expected.replace(b'B', b'X'))
        with self.assertRaisesRegex(ValueError, 'differs'):
            sample(self.home, False)
        path.write_bytes(expected)
        with closing(sqlite3.connect(self.home / DATABASE)) as db:
            db.executescript("""
                DROP VIEW generator_standings;
                CREATE VIEW generator_standings AS SELECT * FROM catalog WHERE id != 'c';
                DELETE FROM submission_events;
            """)
        with self.assertRaisesRegex(ValueError, 'differs'):
            sample(self.home, True)
