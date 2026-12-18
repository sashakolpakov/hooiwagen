import importlib.util
from pathlib import Path
from types import SimpleNamespace
import unittest


@unittest.skipUnless(importlib.util.find_spec("flint"), "Hooiwagen benchmark worker requires python-flint")
class BenchmarkPhaseTest(unittest.TestCase):
    def test_prime_cycles_keep_first_signed_representative_at_each_grade(self):
        source = Path(__file__).parent / "benchmark-runs/2026-12-17/stock-free-hall/benchmark.py"
        spec = importlib.util.spec_from_file_location("benchmark_phase_test", source)
        benchmark = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(benchmark)

        for index, polynomial in ((5, [1, 1, 1, 1, 1]), (10, [1, -1, 1, -1, 1])):
            with self.subTest(index=index):
                word = [-7, 2, -1, 5]
                donor = dict(word=word, q=sum(c*c for c in word), row=4, tour=1, window=8)
                basis = SimpleNamespace(index=index, verify=lambda row, q: (sum(c*c for c in row), 0))
                first = {}
                current = word
                for turn in range(index):
                    q = sum(c*c for c in current)
                    first.setdefault(q, (turn, current))
                    tail = current[-1]
                    current = [a - tail*b for a, b in zip([0, *current[:-1]], polynomial)]
                self.assertEqual(current, word)
                caps = {q: (q-1, q) for q in first}
                picks = benchmark.read_phases(donor, polynomial, basis, caps)
                self.assertEqual({q: (r["rotation"], r["word"]) for q, r in picks.items()}, first)


if __name__ == "__main__":
    unittest.main()
