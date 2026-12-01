"""Replay the current proof additions and record the complete local axiom audit."""
from pathlib import Path
import hashlib
import json
import re
import subprocess
import sys


def main():
    directory = Path(__file__).resolve().parent
    root = directory.parent
    names = ["SmallModulusRecovery.lean", "GibbsCooling.lean", "BinaryRamified.lean",
             "OddDualCertificate.lean", "GeometricIsolation.lean", "Audit.lean"]
    result = subprocess.run(
        [sys.executable, str(directory/"check.py"), *names], cwd=root,
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (directory/"audit_current.log").write_text(result.stdout)
    assert result.returncode == 0, "Lean failed; see lean/audit_current.log"
    dependencies = {}
    pattern = r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)"
    for match in re.finditer(pattern, result.stdout, re.S):
        dependencies[match.group(1)] = [
            a.strip() for a in (match.group(2) or "").split(",") if a.strip()]
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    assert dependencies
    assert all(set(a) <= allowed for a in dependencies.values())
    groups = [("SmallModulusRecovery", 16, "small_modulus_audit.json"),
              ("GibbsCooling", 7, "cooling_audit.json"),
              ("BinaryRamified", 4, "binary_ramified_audit.json"),
              ("OddDualCertificate", 13, "odd_dual_audit.json"),
              ("GeometricIsolation", 14, "geometric_isolation_audit.json"),
              ("NonfreeCharacteristic", 3, "nonfree_characteristic_audit.json",
               "NonfreeCharacteristicData.lean")]
    for group, count, filename, *custom_sources in groups:
        new = {n: a for n, a in dependencies.items()
               if n.startswith(f"Rumor.{group}.")}
        assert len(new) == count
        sources = (custom_sources or [group+".lean"])+["Audit.lean"]
        report = {
            "local_lean_check_passed": True,
            "warning_as_error": True,
            "checked_sources_sha256": {
                str((directory/n).relative_to(root)):
                hashlib.sha256((directory/n).read_bytes()).hexdigest() for n in sources},
            "new_named_theorems": new,
            "total_audited_theorems": len(dependencies),
            "full_number_field_and_lattice_instantiation_formalized": False,
            "published_decoder_executed": False,
            "metric_dependent_phase_factory_implemented": False,
            "quasipolynomial_exact_svp_proved": False,
        }
        (directory/filename).write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({"new_named_theorems_checked": sum(g[1] for g in groups),
                      "total_named_theorems_audited": len(dependencies),
                      "all_axioms_standard": True}))


if __name__ == "__main__":
    main()
