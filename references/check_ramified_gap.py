"""Replay our coordinate determinant-gap proofs using the pinned Lean 4.34.1 setup.

The existing formalization/Ramified.lean is compiled to a separate 4.34.1 object here;
the workspace's Lean 4.35.0 build directory and published source stay unchanged.
This checks the matrix determinant gap, not a relative optimizer or exact SVP.
"""
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess


PIN = "487d55985d80f85f6b749248c513ec43eae38336"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def main():
    sources = Path(__file__).resolve().parent
    root = sources.parent
    repo = sources/"formal-math"
    project = repo/"lattices"
    assert subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip() == PIN
    assert not subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=no"],
        cwd=repo, text=True)
    env = dict(os.environ)
    env["LEAN_PATH"] = str(sources)
    inputs = [root/"formalization/Ramified.lean", sources/"UnimodularProjection.lean",
              sources/"RamifiedGramGap.lean"]
    combined = ""
    for source in inputs:
        command = ["lake", "env", "lean", "--root="+str(source.parent),
                   "-DwarningAsError=true", "-o",
                   str(sources/(source.stem+".olean")), str(source)]
        run = subprocess.run(command, cwd=project, env=env, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log = sources/(source.stem+".check.log")
        log.write_text(run.stdout)
        assert run.returncode == 0, f"Lean check failed; see {log}"
        combined += run.stdout+"\n"
    pattern = r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]"
    dependencies = {m.group(1): [a.strip() for a in m.group(2).split(",")
                                if a.strip()]
                    for m in re.finditer(pattern, combined, re.S)}
    assert len(dependencies) == 9
    assert all(set(axioms) <= ALLOWED for axioms in dependencies.values())
    assert "Rumor.RamifiedGramGap.kernel_gram_gap" in dependencies
    report = {
        "pinned_setup_commit": PIN,
        "toolchain": (project/"lean-toolchain").read_text().strip(),
        "source_sha256": {str(p.relative_to(root)):
                          hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        "axioms": dependencies,
        "all_proofs_passed_with_warnings_as_errors": True,
        "universal_coordinate_kernel_gap_checked": True,
        "full_number_field_module_instantiation_checked": False,
        "relative_determinant_optimizer_implemented": False,
        "universal_exact_svp_verified": False,
    }
    (sources/"ramified_gram_gap_audit.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({"checked_named_theorems": len(dependencies),
                      "universal_coordinate_kernel_gap_checked": True,
                      "all_axioms_standard": True,
                      "universal_exact_svp_verified": False}))


if __name__ == "__main__":
    main()
