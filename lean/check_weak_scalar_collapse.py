"""Focused proof and axiom check for the exact weak-edge SVP collapse."""
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess
import sys


def main():
    directory = Path(__file__).resolve().parent
    source = directory / "WeakScalarCollapse.lean"
    content = source.read_text()
    names = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", content, re.M)
    assert names and len(names) == len(set(names))
    assert not re.search(r"^\s*(?:axiom|sorry|admit)\b", content, re.M)
    outputs = []

    def check(path):
        result = subprocess.run([sys.executable, str(directory / "check.py"), str(path)],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        outputs.append(result.stdout)
        (directory / "weak_scalar_collapse_check.log").write_text("\n".join(outputs))
        assert result.returncode == 0, result.stdout
        return result.stdout

    check(source)
    generated = directory / "build/WeakScalarCollapseAudit.lean"
    generated.write_text("import WeakScalarCollapse\n\n" + "".join(
        "#print axioms Rumor.WeakScalarCollapse." + name + "\n" for name in names))
    output = check(generated)
    pattern = r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)"
    axioms = {m.group(1): [a.strip() for a in (m.group(2) or "").split(",") if a.strip()]
              for m in re.finditer(pattern, output, re.S)}
    assert set(axioms) == {"Rumor.WeakScalarCollapse." + name for name in names}
    assert all(set(a) <= {"propext", "Classical.choice", "Quot.sound"} for a in axioms.values())
    setup = Path(os.environ.get("RUMOR_SETUP_ROOT", str(directory.parent.parent / "rumor")))
    lean = Path(os.environ.get("RUMOR_LEAN_BIN", str(
        setup / "round13_sources/lean-4.35.0-darwin_aarch64/bin/lean")))
    report = {
        "all_proofs_passed_with_warnings_as_errors": True,
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "lean_version": subprocess.check_output([str(lean), "--version"], text=True).strip(),
        "axioms": axioms,
        "formalized_scope": [
            "Actual finite-matrix block quadratic energy on integer vectors",
            "Real PSD hypothesis implies the half-block lower bound",
            "Every nonzero parent has a nonzero component of no greater energy",
            "Exact homogeneous bounded-SVP equivalence at every real threshold",
            "Global child minimizer lifts and all nonzero lower bounds transport",
        ],
        "minimum_existence_assumed_for_decision_equivalence": False,
        "recursive_matrix_certificate_implementation_formalized": False,
        "leaf_lll_enumeration_runtime_formalized": False,
        "universal_normalization_or_quantum_svp_proved": False,
        "global_audit_modified": False,
    }
    (directory / "weak_scalar_collapse_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"all_proofs_passed": True, "all_axioms_standard": True,
                      "exact_block_svp_equivalence": True,
                      "general_quantum_svp_proved": False}))


if __name__ == "__main__":
    main()
