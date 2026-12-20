import importlib.util
from pathlib import Path
import unittest


SCORER = Path(__file__).parent / 'benchmark-runs/2026-12-17/stock-free-hall/batch_phase_readback.py'


@unittest.skipUnless(importlib.util.find_spec('flint') and importlib.util.find_spec('numpy'),
                     'The batch scorer uses FLINT and NumPy')
class BatchPhaseTest(unittest.TestCase):
    def test_split_integer_norms_and_exact_range_fallback(self):
        from flint import fmpz_poly
        import numpy as np

        spec = importlib.util.spec_from_file_location('batch_phase_readback', SCORER)
        scorer = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(scorer)

        largest = (1 << 31) - 1
        cases = [
            (3, [[65535, 65535], [largest, -largest], [np.int64(-(1 << 63)), 0], [1 << 140, 1]], 5, 20),
            (5, [[largest] * 4, [4, 5, 0, 0], [6, 0, 0, 0]], 41, 61),
            (5, [[largest] * 4], 41, (1 << 63) - 1),
        ]
        for period, rows, svp, approx in cases:
            with self.subTest(period=period):
                polynomial = fmpz_poly([1] * period)
                expected = {}
                for i, row in enumerate(rows):
                    for shift in range(period):
                        residue = fmpz_poly(list(map(int, row))).left_shift(shift) % polynomial
                        grade = sum(int(residue[j]) ** 2 for j in range(period - 1))
                        band = 'SVP' if grade <= svp else 'Approx-SVP' if grade <= approx else 'outside'
                        observed = (grade, i, shift)
                        if band not in expected or observed < expected[band]:
                            expected[band] = observed
                actual, split, fallback = scorer.score(rows, polynomial, period, svp, approx)
                self.assertEqual(actual, expected)
                self.assertGreater(split, 0)
                self.assertEqual(split + fallback, len(rows) * period)
                if period == 3:
                    self.assertGreater(fallback, 2 * period)
                else:
                    self.assertEqual(fallback, 0)
                    if approx == (1 << 63) - 1:
                        self.assertGreater(actual['outside'][0], (1 << 63) - 1)


if __name__ == '__main__':
    unittest.main()
