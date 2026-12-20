import importlib.util
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch


@unittest.skipUnless(importlib.util.find_spec("flint"), "Hooiwagen benchmark worker requires python-flint")
class BenchmarkPhaseTest(unittest.TestCase):
    def setUp(self):
        source = Path(__file__).parent / "benchmark-runs/2026-12-17/stock-free-hall/benchmark.py"
        spec = importlib.util.spec_from_file_location("benchmark_phase_test", source)
        self.benchmark = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.benchmark)

    def test_prime_cycles_keep_first_signed_representative_at_each_grade(self):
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
                picks = self.benchmark.read_phases(donor, polynomial, basis, caps)
                self.assertEqual({q: (r["rotation"], r["word"]) for q, r in picks.items()}, first)

    def test_live_phase_layout_checks_the_literal_cyclotomic_shape(self):
        for index, expected in ((5, (5, 1)), (12, (-6, 2)), (18, (-9, 3)), (25, (25, 5)),
                                (686, (-343, 49)), (529, (529, 23)),
                                (856, (-428, 4)), (908, (-454, 2)),
                                (1024, None), (635, None)):
            with self.subTest(index=index):
                polynomial = self.benchmark.cyclotomic(index)
                self.assertEqual(self.benchmark.live_phase_layout(index, polynomial), expected)
        polynomial = list(self.benchmark.cyclotomic(25))
        polynomial[1] = 1
        self.assertIsNone(self.benchmark.live_phase_layout(25, polynomial))

    def test_shared_search_continues_after_first_hall_qualifies(self):
        benchmark = self.benchmark
        basis = benchmark.Basis(4, 5, 0, "fixture", (11, 8, 2, 6), 1 << 65)
        frame = b"11 0 0 0\n8 1 0 0\n2 0 1 0\n6 0 0 1\n"
        stages = [(0, frame, b"physical 0 1 input 1 65 .1 .1 1 8 1 0 0\n", .2, .2),
                  (0, frame, b"physical 1 2 inserted 0 5 .1 .1 2 2 0 1 0\n", .2, .2)]
        report = dict(organizer_svp_q_max=10, targets={"svp": (0, 10), "approx": (10, 100)})
        with TemporaryDirectory() as directory:
            args = SimpleNamespace(support=4, wide_search=True, widths=[2, 3], native_metric=0,
                                   tours=1, nodes=100, output=Path(directory), centered_cycle=None,
                                   progress=False, window_order="spread", live_prime_phase=True)
            with patch.object(benchmark, "execute", side_effect=stages) as worker:
                benchmark.search_both_wide(args, basis, [1]*5, frame, "observe",
                                           benchmark.time.monotonic()+10, report)
            self.assertEqual(worker.call_count, 2)
            self.assertTrue((args.output/"shared/width-2/terminal.basis").is_file())
            self.assertEqual(worker.call_args_list[0].args[0][2:], ["0", "5", "1", "spread"])
            native_header = worker.call_args_list[0].args[2].splitlines()[0].split()
            self.assertEqual(int(native_header[-1]), (1 << 62)-1)
        self.assertEqual(report["halls"]["svp"]["qualifier"]["q"], 4)
        self.assertEqual(report["halls"]["approx"]["qualifier"]["q"], 13)
        self.assertEqual(len(report["shared_search"]["stages"]), 2)
        self.assertEqual(report["shared_search"]["stages"][0]["window_order"], "spread")
        self.assertIsNone(report["halls"]["svp"]["total_cpu"])

    def test_wide_timeout_retains_last_complete_verified_tour(self):
        benchmark = self.benchmark
        basis = benchmark.Basis(4, 5, 0, "fixture", (11, 8, 2, 6), 100)
        frame = b"11 0 0 0\n8 1 0 0\n2 0 1 0\n6 0 0 1\n"
        report = dict(target=(10, 100), stages=[], qualifier=None)

        def timeout(command, deadline, payload, trace_path):
            (trace_path.parent/"tour-1.basis").write_bytes(frame)
            (trace_path.parent/"tour-2.basis.tmp").write_bytes(b"partial write")
            return None, b"", b"", 1.0, 1.0

        with TemporaryDirectory() as directory:
            args = SimpleNamespace(support=4, wide_search=True, widths=[2], native_metric=0,
                                   tours=1 << 31, nodes=100, output=Path(directory), centered_cycle=None,
                                   progress=False)
            with patch.object(benchmark, "execute", side_effect=timeout):
                outcome = benchmark.search(args, basis, [1]*5, frame, "observe",
                                           benchmark.time.monotonic()+10, report)
        self.assertEqual(outcome, "wall limit during search")
        self.assertEqual(report["stages"][0]["guard_checkpoint"],
                         dict(tour=1, file="tour-1.basis", sha256=benchmark.digest(frame)))

    def test_wide_phase_callback_can_leave_the_selected_prefix(self):
        benchmark = self.benchmark
        basis = benchmark.Basis(4, 5, 0, "fixture", (11, 8, 2, 6), 100)
        line = b"phase 1 0 inserted 5 .1 .1 0 1 1 1 0 2 0 1\n"
        event, = benchmark.native_events(line, basis, columns=3)
        self.assertEqual(event["word"], [0, 2, 0, 1])
        self.assertEqual(event["rotation"], 1)
        self.assertEqual(event["q"], 5)


if __name__ == "__main__":
    unittest.main()
