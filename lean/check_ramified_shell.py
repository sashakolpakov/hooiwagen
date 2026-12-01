"""Focused Lean replay and complete axiom audit for RamifiedShell.

Uses check.py's configurable read-only Lean setup. Does not alter global
audits or formalize binary-syndrome witness construction/conditioning.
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
    source = directory / "RamifiedShell.lean"
    text = source.read_text()
    names = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", text, re.M)
    assert names and len(names) == len(set(names))
    assert not re.search(r"^\s*(?:axiom|sorry|admit)\b", text, re.M)
    outputs = []

    def check(path):
        result = subprocess.run([sys.executable, str(directory / "check.py"), str(path)],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        outputs.append(result.stdout)
        (directory / "ramified_shell_check.log").write_text("\n".join(outputs))
        assert result.returncode == 0, "Lean failed: see lean/ramified_shell_check.log"
        return result.stdout

    check(source)
    generated = directory / "build/RamifiedShellAudit.lean"
    generated.write_text("import RamifiedShell\n\n" + "".join(
        "#print axioms Rumor.RamifiedShell." + name + "\n" for name in names))
    audit_output = check(generated)
    pattern = r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)"
    axioms = {m.group(1): [a.strip() for a in (m.group(2) or "").split(",") if a.strip()]
              for m in re.finditer(pattern, audit_output, re.S)}
    assert set(axioms) == {"Rumor.RamifiedShell." + name for name in names}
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
            "Actual integer-linear P=1+J, pi=1-J, S=1-J^2 affine transport",
            "Explicit finite real-matrix q_H and original energy defined as q_H(Px)",
            "Original integral coset decision iff actual integral affine-image decision",
            "Verified feasible binary witness and exact real spectral/radius certificates",
            "Strict witness domination of every out-of-radius point",
            "Integral squared-norm levels: K<norm(y)^2 implies K+1<=norm(y)^2",
            "Sharp floor-compatible cutoff from actual witness energy E(w)<a*(K+1)",
            "Global bounded decision iff bounded integral image ball at every threshold",
            "Sharp original-coset bounded decision iff the implemented integer-radius image ball",
            "Every global image minimizer lies inside the sharp witness-energy radius",
            "An actual finite integer grid containing that image ball",
            "Finite argmin yields a global image minimizer without assuming one",
        ],
        "explicit_verification_hypotheses": [
            "Integer-linear scalar action J and the supplied integral anchor delta",
            "a*norm(y)^2 <= q_H(y) <= b*norm(y)^2 for all real y",
            "a>0, b>=0, and b*k<=a*K for integer radii k,K",
            "Alternatively, a>0 and the sharp actual-energy bound E(w)<a*(K+1)",
            "A supplied binary y0 in P*delta+S*Z^d with norm(y0)^2<=k",
        ],
        "binary_syndrome_witness_construction_formalized": False,
        "universal_conditioning_formalized": False,
        "closest_vector_or_minimum_existence_oracle_assumed": False,
        "quasipolynomial_radius_search_or_quantum_factory_formalized": False,
        "global_audit_modified": False,
    }
    (directory / "ramified_shell_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"all_proofs_passed": True, "all_axioms_standard": True,
                      "original_coset_iff_bounded_image_ball_proved": True,
                      "sharp_witness_energy_floor_cutoff_proved": True,
                      "minimum_existence_derived_from_finite_grid": True,
                      "full_quasipolynomial_quantum_svp_proved": False}))


if __name__ == "__main__":
    main()
