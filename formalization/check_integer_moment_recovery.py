"""Focused Lean and exact arithmetic audit for uniform integer moments.

Uses the existing read-only Lean 4.35/mathlib setup through check.py.
Writes only its new JSON report; does not change the global audit.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess
import sys


def bounded_reconstruction(z, denominator_bound, radius):
    """Enumerate bounded denominators near z, using exact rational arithmetic."""
    candidates = set()
    for denominator in range(1, denominator_bound + 1):
        center = (denominator * z).__floor__()
        for numerator in (center - 1, center, center + 1):
            candidate = Q(numerator, denominator)
            if abs(candidate - z) < radius:
                candidates.add(candidate)
    return candidates


def exact_checks():
    fraction_pairs = approximation_cases = tensor_entries = 0
    for bound in range(1, 10):
        values = sorted({Q(a, p) for p in range(1, bound + 1)
                         for a in range(-9, 10)})
        separation = Q(1, bound * bound)
        for x, y in combinations(values, 2):
            assert abs(x - y) >= separation
            fraction_pairs += 1
        radius = separation / 4
        for index, value in enumerate(values):
            approximation = value + (-1 if index % 2 else 1) * radius / 3
            assert bounded_reconstruction(approximation, bound, radius) == {value}
            approximation_cases += 1

    feature_cases = []
    for dimension in (1, 2, 4, 8):
        # Actual antipodal finite integer shells, with cardinality at most 2D.
        # Orthogonality or a shortest-vector promise is unnecessary for this gate.
        vectors = []
        for j in range(dimension):
            vector = tuple((i + 2) if i == j else (1 if i == j + 1 else 0)
                           for i in range(dimension))
            vectors.extend((vector, tuple(-x for x in vector)))
        shell = set(vectors)
        assert 1 <= len(shell) <= 2 * dimension
        radius = Q(1, 16 * dimension * dimension)
        counts = {}
        for degree in (2, 4):
            count = 0
            for indices in product(range(dimension), repeat=degree):
                total = 0
                for vector in shell:
                    value = 1
                    for index in indices:
                        value *= vector[index]
                    total += value
                moment = Q(total, len(shell))
                approximation = moment + radius / 2
                assert bounded_reconstruction(approximation, 2 * dimension, radius) == {moment}
                tensor_entries += 1
                count += 1
            counts[str(degree)] = count
        feature_cases.append({"dimension": dimension, "shell_size": len(shell),
                              "integer_tensor_entries_checked": counts})

    # Coefficient height affects integer bit arithmetic, not this denominator radius.
    huge = 2 ** 2048 + 17
    shell = {(huge, 0), (-huge, 0), (0, huge + 1), (0, -huge - 1)}
    radius = Q(1, 16 * 2 * 2)
    height_bits = []
    for degree in (2, 4):
        moment = Q(sum(v[0] ** degree for v in shell), len(shell))
        approximation = moment - radius / 3
        assert bounded_reconstruction(approximation, 4, radius) == {moment}
        height_bits.append(moment.numerator.bit_length())
    return {"distinct_fraction_pairs_checked": fraction_pairs,
            "bounded_denominator_approximation_cases": approximation_cases,
            "actual_integer_feature_tensor_entries_checked": tensor_entries,
            "feature_shell_cases": feature_cases,
            "large_coordinate_bit_length": huge.bit_length(),
            "large_feature_numerator_bit_lengths": height_bits,
            "arithmetic": "integer and Fraction only"}


def main():
    directory = Path(__file__).resolve().parent
    source = directory / "IntegerMomentRecovery.lean"
    content = source.read_text()
    names = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", content, re.M)
    assert names and len(names) == len(set(names))
    assert not re.search(r"^\s*(?:axiom|sorry|admit)\b", content, re.M)
    checked = subprocess.run([sys.executable, str(directory / "check.py"), str(source)],
                             text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if checked.returncode:
        print(checked.stdout)
        raise SystemExit(checked.returncode)
    pattern = r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)"
    axioms = {m.group(1): [a.strip() for a in (m.group(2) or "").split(",") if a.strip()]
              for m in re.finditer(pattern, checked.stdout, re.S)}
    assert set(axioms) == {"Rumor.IntegerMomentRecovery." + name for name in names}
    assert all(set(a) <= {"propext", "Classical.choice", "Quot.sound"} for a in axioms.values())
    setup = Path(os.environ.get("RUMOR_SETUP_ROOT", str(directory.parent.parent / "rumor")))
    lean = Path(os.environ.get("RUMOR_LEAN_BIN", str(
        setup / "round13_sources/lean-4.35.0-darwin_aarch64/bin/lean")))
    version = subprocess.check_output([str(lean), "--version"], text=True).strip()
    report = {"all_proofs_passed_with_warnings_as_errors": True,
              "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
              "lean_version": version,
              "axioms": axioms,
              "formalized_scope": [
                  "Distinct integer fractions with denominators 1..N differ by at least 1/N^2",
                  "Two bounded fractions within 1/(4N^2) of one rational approximation are equal",
                  "Actual uniform integer-feature averages on finite nonempty shells",
                  "The cardinality bound 2D gives uniqueness radius 1/(16D^2)",
                  "Actual degree-two and degree-four integer coordinate-product moments"],
              "assumptions": ["Finite nonempty shells", "Stated shell cardinality bounds",
                              "Integer-valued features", "Stated strict absolute approximation errors"],
              "shell_or_minimum_factory_constructed": False,
              "approximate_moments_supplied_by_quantum_algorithm": False,
              "physical_to_coordinate_error_conversion_formalized": False,
              "global_audit_modified": False,
              "exact_arithmetic_checks": exact_checks()}
    output = directory / "check_integer_moment_recovery.json"
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"all_proofs_passed": True, "all_axioms_standard": True,
                      "uniform_integer_moment_precision_gate_verified": True,
                      "theorems_audited": len(names),
                      "exact_tensor_entries_checked": report["exact_arithmetic_checks"][
                          "actual_integer_feature_tensor_entries_checked"],
                      "moment_factory_constructed": False}))


if __name__ == "__main__":
    main()
