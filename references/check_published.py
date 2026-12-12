"""Replay the pinned paper-1 and machine axiom audits after their Lake build.

Build first, in formal-math/lattices:
    env LEAN_NUM_THREADS=6 lake build Solution.Paper1 Solution.Machine
Then, from the workspace:
    python3 research_sources/check_published.py

This verifies the named Lean proofs with the local Lean kernel and audits
their axioms. It is not the independent Comparator/nanoda check, and it
does not turn the paper's approximate SVP theorem into exact SVP.
"""
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess


EXPECTED_COMMIT = "487d55985d80f85f6b749248c513ec43eae38336"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def main():
    sources = Path(__file__).resolve().parent
    repo = sources/"formal-math"
    project = repo/"lattices"
    commit = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip()
    assert commit == EXPECTED_COMMIT
    modified = subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=no"],
        cwd=repo, text=True)
    assert not modified, "The pinned tracked source has changed"
    configurations = ["comparator-paper1.json", "comparator-machine.json"]
    names, imports, configuration_hashes = [], [], {}
    for filename in configurations:
        raw = (project/filename).read_bytes()
        configuration = json.loads(raw)
        imports.append(configuration["solution_module"])
        names.extend(configuration["theorem_names"])
        configuration_hashes[filename] = hashlib.sha256(raw).hexdigest()
    assert len(names) == len(set(names))
    assert "QL.P01.theorem_Bb" in names
    assert "QL.Minimal.unitVectorsFromGram" in names
    audit = sources/"PublishedPaper1Audit.lean"
    audit.write_text(
        "-- Generated from the pinned comparator theorem lists.\n" +
        "\n".join("import "+module for module in imports) + "\n\n" +
        "\n".join("#print axioms "+name for name in names) + "\n")
    env = dict(os.environ)
    env["LEAN_NUM_THREADS"] = "6"
    run = subprocess.run(
        ["lake", "env", "lean", "--root="+str(sources),
         "-DwarningAsError=true", str(audit)],
        cwd=project, env=env, text=True, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT)
    log = sources/"published_axioms.log"
    log.write_text(run.stdout)
    assert run.returncode == 0, f"Lean audit failed; see {log}"
    dependencies = {}
    pattern = (r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]"
               r"|(does not depend on any axioms))")
    for match in re.finditer(pattern, run.stdout, re.S):
        name, axiom_text, _ = match.groups()
        axioms = [word.strip() for word in (axiom_text or "").split(",")
                  if word.strip()]
        assert name not in dependencies
        assert set(axioms) <= ALLOWED_AXIOMS, (name, axioms)
        dependencies[name] = axioms
    assert set(dependencies) == set(names), "Missing or unexpected theorem audit"
    report = {
        "source_commit": commit,
        "lean_toolchain": (project/"lean-toolchain").read_text().strip(),
        "configurations_sha256": configuration_hashes,
        "named_theorems": len(names),
        "axioms": dependencies,
        "all_named_proofs_passed_local_lean_kernel_and_axiom_audit": True,
        "independent_comparator_nanoda_replay_performed": False,
        "universal_worst_case_exact_svp_verified": False,
        "scope": "Released paper 1 and its machine consistency proofs",
    }
    (sources/"published_audit.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({
        "all_named_proofs_passed_local_lean_kernel_and_axiom_audit": True,
        "named_theorems": len(names),
        "source_commit": commit,
        "universal_worst_case_exact_svp_verified": False,
    }))


if __name__ == "__main__":
    main()
