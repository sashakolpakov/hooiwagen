"""Focused Lean replay and complete theorem-axiom audit for CanonicalCode.

Uses the configurable local setup in check.py. It does not modify the
global audit or claim the analytic normal form or optimizer is formalized.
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
    source = directory/'CanonicalCode.lean'
    text = source.read_text()
    names = re.findall(r'^theorem\s+([A-Za-z0-9_]+)', text, re.M)
    assert names and len(names) == len(set(names))
    assert not re.search(r'^\s*(?:axiom|sorry|admit)\b', text, re.M)
    outputs = []

    def check(path):
        result = subprocess.run([sys.executable, str(directory/'check.py'), str(path)],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        outputs.append(result.stdout)
        (directory/'canonical_code_check.log').write_text('\n'.join(outputs))
        assert result.returncode == 0, 'Lean failed: see lean/canonical_code_check.log'
        return result.stdout

    check(source)
    generated = directory/'build/CanonicalCodeAudit.lean'
    generated.write_text('import CanonicalCode\n\n'+''.join(
        '#print axioms Rumor.CanonicalCode.'+name+'\n' for name in names))
    audit_output = check(generated)
    pattern = r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)"
    axioms = {m.group(1): [a.strip() for a in (m.group(2) or '').split(',') if a.strip()]
              for m in re.finditer(pattern, audit_output, re.S)}
    assert set(axioms) == {'Rumor.CanonicalCode.'+name for name in names}
    assert all(set(a) <= {'propext', 'Classical.choice', 'Quot.sound'} for a in axioms.values())
    setup = Path(os.environ.get('RUMOR_SETUP_ROOT', str(directory.parent.parent/'rumor')))
    lean = Path(os.environ.get('RUMOR_LEAN_BIN', str(
        setup/'round13_sources/lean-4.35.0-darwin_aarch64/bin/lean')))
    version = subprocess.check_output([str(lean), '--version'], text=True).strip()
    report = {
        'all_proofs_passed_with_warnings_as_errors': True,
        'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
        'lean_version': version, 'axioms': axioms,
        'formalized_scope': [
            'Actual geometric endomorphism with pi*S=S*pi=2 under J^n=-1',
            'All-odd integer coefficient class as an ambient doubled coset',
            'Exact scalar image of the primitive coset on a twice-saturated J-stable subgroup',
            'Transported bounded decision predicate and strict even-kernel gap',
            'Integral coefficient inverse characterized by pi*y=2*x',
        ],
        'explicit_interface_hypotheses': [
            'I is a twice-saturated additive subgroup of the coefficient lattice',
            'I is stable under the supplied integral action J',
            'The supplied primitive anchor delta has all-odd S*delta',
        ],
        'analytic_frame_or_condition_number_formalized': False,
        'rational_subspace_intersection_instantiation_formalized': False,
        'optimizer_or_quantum_runtime_formalized': False,
        'global_audit_modified': False,
    }
    (directory/'canonical_code_audit.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({'all_proofs_passed': True, 'audited_theorems': len(axioms),
                      'all_axioms_standard': True, 'quasipolynomial_exact_svp_proved': False}))


if __name__ == '__main__':
    main()
