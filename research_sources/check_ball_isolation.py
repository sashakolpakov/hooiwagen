"""Check the full Haar-volume isolation proof with the read-only pinned setup."""
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess


def main():
    directory = Path(__file__).resolve().parent
    project = directory/"formal-math/lattices"
    source = directory/"BallIsolation.lean"
    expected_pin = "487d55985d80f85f6b749248c513ec43eae38336"
    assert subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=project,
                                   text=True).strip() == expected_pin
    assert not subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=no"], cwd=project, text=True)
    env = dict(os.environ)
    env["LEAN_PATH"] = str(directory)
    result = subprocess.run(
        ["lake", "env", "lean", "--root="+str(directory), "-DwarningAsError=true",
         "-o", str(directory/"BallIsolation.olean"), str(source)],
        cwd=project, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (directory/"BallIsolation.check.log").write_text(result.stdout)
    assert result.returncode == 0, "Lean failed; see research_sources/BallIsolation.check.log"
    pattern = r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)"
    axioms = {m.group(1): [a.strip() for a in (m.group(2) or "").split(",") if a.strip()]
              for m in re.finditer(pattern, result.stdout, re.S)}
    assert len(axioms) == 13
    assert all(set(a) <= {"propext", "Classical.choice", "Quot.sound"} for a in axioms.values())
    report = {"all_proofs_passed_with_warnings_as_errors": True,
              "pinned_setup_commit": expected_pin,
              "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
              "toolchain": (project/"lean-toolchain").read_text().strip(),
              "axioms": axioms, "Haar_volume_isolation_bound_formalized": True,
              "normalized_moment_oracle_implemented": False,
              "quasipolynomial_exact_svp_proved": False}
    (directory/"ball_isolation_audit.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({"checked_named_theorems": len(axioms),
                      "Haar_volume_isolation_bound_formalized": True,
                      "all_axioms_standard": True}))


if __name__ == "__main__":
    main()
