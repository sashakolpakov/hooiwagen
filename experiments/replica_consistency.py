"""Check shared and independent Gibbs secrets through the actual fusion unitary.

All density matrices lie in Q(i). The circuit is the degree-one specialization
of the verified deterministic phase-tower permutation, not an arbitrary matrix.
"""
from fractions import Fraction
from pathlib import Path
import json

from coherent_sectors import ZERO, ONE, ROOTS, add, mul, conjugate, scale
from phase_tower import deterministic_permutation, geometric, twist


def weighted_sum(matrices):
    out = [[ZERO for _ in matrices[0][1]] for _ in matrices[0][1]]
    for weight, matrix in matrices:
        for i in range(len(out)):
            for j in range(len(out)):
                out[i][j] = add(out[i][j], mul((weight, Fraction(0)), matrix[i][j]))
    return out


def pure_phase_density(exponents):
    n = len(exponents)
    return [[scale(ROOTS[(a - b) % 4], n) for b in exponents] for a in exponents]


def tensor(a, b):
    return [[mul(a[i // 2][j // 2], b[i % 2][j % 2]) for j in range(4)] for i in range(4)]


def fuse(matrix):
    permutation = [deterministic_permutation(2, a, b) for a in range(2) for b in range(2)]
    out = [[ZERO for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(4):
            out[permutation[i]][permutation[j]] = matrix[i][j]
    return out


def main():
    records, entry_checks = [], 0
    for t in (Fraction(1, 2), Fraction(1, 4), Fraction(1, 8)):
        probabilities = {s: t ** (s * s) / (1 + 2 * t) for s in (-1, 0, 1)}
        assert sum(probabilities.values()) == 1
        for y in range(4):
            for z in range(4):
                a = weighted_sum([(p, pure_phase_density((0, y * s))) for s, p in probabilities.items()])
                b = weighted_sum([(p, pure_phase_density((0, z * s))) for s, p in probabilities.items()])
                independent = fuse(tensor(a, b))
                shared = fuse(weighted_sum([(p, tensor(pure_phase_density((0, y * s)),
                                                        pure_phase_density((0, z * s))))
                                            for s, p in probabilities.items()]))
                target_samples = []
                for s, p in probabilities.items():
                    trajectory = geometric(lambda x: twist(lambda v: tuple(-a for a in v), x),
                                           4, (s, 0))
                    exponents = [z * v[0] + y * v[1] for v in trajectory[:4]]
                    target_samples.append((p, pure_phase_density(exponents)))
                assert shared == weighted_sum(target_samples)
                for matrix in (independent, shared):
                    assert sum(row[i][0] for i, row in enumerate(matrix)) == 1
                    assert all(matrix[i][j] == conjugate(matrix[j][i]) for i in range(4) for j in range(4))
                entry_checks += 16
                if y == z == 1:
                    assert independent[1][3] == (1 / (4 * (1 + 2 * t) ** 2), 0)
                    assert shared[1][3] == (Fraction(1, 4), 0)
                    assert independent != shared
                    records.append({"gibbs_parameter": str(t),
                                    "independent_entry_1_3": str(independent[1][3][0]),
                                    "shared_entry_1_3": str(shared[1][3][0]),
                                    "independent_output_matrix": [[[str(a), str(b)] for a, b in row]
                                                                  for row in independent],
                                    "shared_output_matrix": [[[str(a), str(b)] for a, b in row]
                                                             for row in shared]})
    result = {"exact_matrix_entries_checked": entry_checks, "counterexamples": records,
              "uses_actual_phase_tower_permutation": True,
              "all_checks_passed": True,
              "universal_quantum_svp_algorithm_refuted": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"entry_checks": entry_checks,
                      "counterexamples": [{k: v for k, v in r.items() if "matrix" not in k} for r in records],
                      "results": str(target)}), flush=True)


if __name__ == "__main__":
    main()
