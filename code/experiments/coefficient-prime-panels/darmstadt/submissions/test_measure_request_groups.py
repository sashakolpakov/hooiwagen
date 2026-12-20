import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from measure_request_groups import measure


HEADER = 'start_s,finish_s\n'


class RequestGroupTest(unittest.TestCase):
    def test_decimal_limit_inclusive_and_last_group_counted(self):
        source = io.StringIO(HEADER + '0,0.2\n0.3,1.3\n1.4,2\n2,3\n3.10001,4\n')
        result = measure(source, '0.1')
        self.assertEqual(result, dict(idle_seconds='0.1', requests=5, overlapping_requests=0,
                                      groups=2, group_size_counts={1: 1, 4: 1}, singletons=1,
                                      groups_ge_4=1, requests_in_groups_ge_4=4))

    def test_nested_and_extending_overlaps_split_groups(self):
        source = io.StringIO(HEADER + '0,1\n1,2\n2,10\n3,4\n5,11\n10,12\n12,13\n')
        result = measure(source, '100')
        self.assertEqual(result['overlapping_requests'], 4)
        self.assertEqual(result['group_size_counts'], {2: 1, 1: 1})
        self.assertEqual(result['groups_ge_4'], 0)

    def test_simultaneous_starts_can_exclude_every_request(self):
        result = measure(io.StringIO(HEADER + '0,2\n0,1\n'), '0')
        self.assertEqual(result['overlapping_requests'], 2)
        self.assertEqual(result['groups'], 0)
        self.assertEqual(result['group_size_counts'], {})

    def test_invalid_intervals_and_limits(self):
        for text in ['', 'start,end\n1,2', HEADER, HEADER + '0,1,2', HEADER + '2,1',
                     HEADER + '2,5\n1,3', HEADER + '0,NaN', HEADER + 'Infinity,2',
                     HEADER + '-1,0', HEADER + 'unknown,1']:
            with self.subTest(text=text), self.assertRaises(ValueError):
                measure(io.StringIO(text), '1')
        for limit in ['-1', 'NaN', 'Infinity', 'invalid']:
            with self.subTest(limit=limit), self.assertRaises(ValueError):
                measure(io.StringIO(HEADER + '0,1'), limit)

    def test_cli_zero_gap_and_aggregate_output_only(self):
        with tempfile.TemporaryDirectory() as temp:
            stream = Path(temp) / 'stream.csv'
            data = HEADER + ''.join(f'{i},{i+1}\n' for i in range(1000, 1005))
            stream.write_text(data, encoding='utf-8')
            script = Path(__file__).with_name('measure_request_groups.py')
            args = [sys.executable, '-B', str(script), '--idle-seconds', '0', str(stream)]
            output = subprocess.check_output(args, text=True)
            self.assertEqual(stream.read_text(encoding='utf-8'), data)
            self.assertNotIn('1000', output)
            result = json.loads(output)
            self.assertEqual(result['group_size_counts'], {'5': 1})
            self.assertEqual(result['groups_ge_4'], 1)
            self.assertEqual(result['requests_in_groups_ge_4'], 5)
