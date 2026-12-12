"""Focused Lean check and complete axiom audit for QuarticResponse.

Uses the existing configurable read-only setup through check.py. Does not
modify the global audit or assert growing-degree/quantum optimization.
"""
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess
import sys


def main():
    directory = Path(__file__).resolve().parent
    source = directory / "QuarticResponse.lean"
    content = source.read_text()
    names = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", content, re.M)
    assert names and len(names) == len(set(names))
    assert not re.search(r"^\s*(?:axiom|sorry|admit)\b", content, re.M)
    outputs = []

    def check(path):
        result = subprocess.run([sys.executable, str(directory / "check.py"), str(path)],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        outputs.append(result.stdout)
        (directory / "quartic_response_check.log").write_text("\n".join(outputs))
        assert result.returncode == 0, "Lean failed: see lean/quartic_response_check.log"
        return result.stdout

    check(source)
    generated = directory / "build/QuarticResponseAudit.lean"
    generated.write_text("import QuarticResponse\n\n" + "".join(
        "#print axioms Rumor.QuarticResponse." + name + "\n" for name in names))
    audit_output = check(generated)
    pattern = r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)"
    axioms = {m.group(1): [a.strip() for a in (m.group(2) or "").split(",") if a.strip()]
              for m in re.finditer(pattern, audit_output, re.S)}
    assert set(axioms) == {"Rumor.QuarticResponse." + name for name in names}
    assert all(set(a) <= {"propext", "Classical.choice", "Quot.sound"} for a in axioms.values())
    setup = Path(os.environ.get("RUMOR_SETUP_ROOT", str(directory.parent.parent / "rumor")))
    lean = Path(os.environ.get("RUMOR_LEAN_BIN", str(
        setup / "round13_sources/lean-4.35.0-darwin_aarch64/bin/lean")))
    version = subprocess.check_output([str(lean), "--version"], text=True).strip()
    report = {
        "all_proofs_passed_with_warnings_as_errors": True,
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "lean_version": version,
        "axioms": axioms,
        "formalized_scope": [
            "Actual quartic real displacement energy, not an abstract promised quadratic",
            "Proved rational spectral sandwich for that actual energy",
            "Actual half-up coordinate rounding and either-parity radius-one witness",
            "Strict improvement of every integer point outside the 625-point window",
            "Global parity-CVP bounded decision iff finite-window decision at every threshold",
            "Exact finite-window cardinality 625",
            "Finite argmin gives a global parity-restricted closest point",
            "Every global parity-restricted minimizer lies in the window",
        ],
        "explicit_mathematical_hypotheses": [
            "Real quartic metric parameters c,a with c>0 and 2*abs(a)<=c",
            "Arbitrary real four-coordinate target and integer parity parameter",
        ],
        "closest_point_existence_assumed": False,
        "covering_or_spectral_bounds_assumed": False,
        "unit_preprocessing_formalized_in_this_file": False,
        "growing_degree_or_quantum_optimizer_formalized": False,
        "global_audit_modified": False,
    }
    (directory / "quartic_response_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"all_proofs_passed": True, "all_axioms_standard": True,
                      "global_window_decision_and_minimizer_proved": True,
                      "growing_degree_quantum_svp_proved": False}))


if __name__ == "__main__":
    main()
