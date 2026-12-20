import gzip
import json
import tempfile
import unittest
from pathlib import Path

from archive_controls import control_documents
from verification import digest


class CampaignControlTest(unittest.TestCase):
    def test_optional_controls_and_guarded_stage(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            self.assertEqual(list(control_documents(folder)), [])
            raw = b"[[5 0]\n[3 1]\n]\n2 4 0\n[1 0 1]\n"
            (folder / "originals").mkdir()
            (folder / "originals/2-4-0.hnf.gz").write_bytes(gzip.compress(raw))
            hit = {"word": [3, 1], "q": 10, "hnf_t0": 0}
            run = {"instance": [2, 4, 0], "wire_sha256": digest(raw), "arms": [
                {"source": "original flatter", "reduce_and_verify_cpu": 1, "postprocess_cpu": 2,
                 "wall": 4, "raw": hit, "phase": hit, "phase_recipe": [0, ["rotate", 0]]}],
                   "total_cpu": 3, "total_wall": 4}
            trial = folder / "2-4-0-trial.json"
            trial.write_text(json.dumps(run))
            svp = {"key": [2, 4, 0], "hnf_sha256": digest(raw), "stages": [
                {"name": "bkz", "exit": 8, "best": hit, "cap": 10, "cpu": 1, "wall": 2},
                {"name": "svp", "exit": -24, "cap": 65, "cpu": 65, "wall": 90}]}
            (folder / "2-4-0-svp.json").write_text(json.dumps(svp))
            docs = [d for d, _, _ in control_documents(folder)]
            self.assertEqual(len(docs), 3)
            self.assertEqual({d["disposition"] for d in docs}, {"research"})
            self.assertEqual(len({d["method"] for d in docs}), 3)
            self.assertEqual({d["ideal_use"] for d in docs}, {"yes", "no"})
            self.assertIn("svp: exit -24, 65 CPU s (limit 65), 90 wall s, no signed result", docs[0]["note"])
            run["wire_sha256"] = "0" * 64
            trial.write_text(json.dumps(run))
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                list(control_documents(folder))


if __name__ == "__main__":
    unittest.main()
