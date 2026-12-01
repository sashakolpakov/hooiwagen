"""Check the arbitrary-kernel CVP graph reduction over exact integers.

The CVP comparator enumerates lattice points and may take exponential time.
This is a check of a reduction, not a relative determinant optimizer and not
an independent check of a cited NP-hardness theorem.
"""
from fractions import Fraction
from pathlib import Path
import json

from integral_mixing import block, diagonal
from scalar_schur import (
    add, congruence, energy, identity, inverse, matmul, matrix_vector,
    scale, shift_matrix, transpose,
)
from small_modulus_recovery import bounded_cvp
from sunit_probe import determinant, multiplication_matrix
from trace_norm_lift import orbit


def integral(x):
    assert all(Fraction(a).denominator == 1 for a in x)
    return tuple(map(int, x))


def run_case(n, coefficients):
    eye, j = identity(n), shift_matrix(n)
    cg = multiplication_matrix(coefficients)
    cginv = inverse(cg)
    norm_g = abs(determinant(cg))
    assert norm_g > 2 and norm_g % 2 == 1
    target = (1,)*n
    center = matrix_vector(cginv, target)
    assert any(a.denominator != 1 for a in center)
    rounded = tuple(round(a) for a in center)
    residual = tuple(a-b for a, b in zip(target, matrix_vector(cg, rounded)))
    upper = sum(a*a for a in residual)
    points, nodes = bounded_cvp(congruence(eye, cg), center, upper)
    assert points
    residuals = [tuple(a-b for a, b in zip(target, matrix_vector(cg, z))) for z in points]
    minimum = min(sum(a*a for a in v) for v in residuals)
    short = next(v for v in residuals if sum(a*a for a in v) == minimum)
    assert minimum >= 1
    # These nonzero target classes are not fixed by J modulo the kernel ideal.
    pi_target = matrix_vector(add(eye, scale(-1, j)), target)
    assert any(a.denominator != 1 for a in matrix_vector(cginv, pi_target))

    records = []
    for bound in sorted({max(1, minimum-1), minimum, minimum+1}):
        tau = 16*(n*bound)**2
        threshold = tau**(n-1)*(tau+2*n*bound+1)
        assert tau**n < threshold < 2*tau**n
        ct = multiplication_matrix(target)
        kernel_g = scale(2, congruence(eye, cg))
        cross = scale(2, matmul(transpose(cg), ct))
        last = add(scale(2, congruence(eye, ct)), scale(tau, eye))
        lifted_g = block(kernel_g, cross, transpose(cross), last)
        lifted_j = diagonal(j, j)
        assert congruence(lifted_g, lifted_j) == lifted_g
        assert determinant(kernel_g) == 2**n*norm_g**2
        assert determinant(lifted_g) == 2**n*tau**n*norm_g**2
        assert determinant(lifted_g) > threshold

        far = tuple(a+5*b for a, b in zip(short, matrix_vector(cg, (1,)+(0,)*(n-1))))
        for v in (short, far):
            difference = tuple(a-b for a, b in zip(v, target))
            z = integral(matrix_vector(cginv, difference))
            graph_coordinates = orbit(lifted_j, z+(1,)+(0,)*(n-1), n)
            graph_g = congruence(lifted_g, graph_coordinates)
            cv = multiplication_matrix(v)
            assert graph_g == add(scale(2, matmul(transpose(cv), cv)), scale(tau, eye))
            graph_det = determinant(graph_g)
            q0 = sum(a*a for a in v)
            assert (graph_det < threshold) == (q0 <= bound)
            # Proper last-projection ideal: multiply the whole graph by pi.
            pi = add(eye, scale(-1, j))
            nonunit_projection = matmul(graph_coordinates, pi)
            proper_det = determinant(congruence(lifted_g, nonunit_projection))
            assert proper_det == 4*graph_det >= 4*tau**n > threshold
            records.append({
                "degree": n, "generator": coefficients,
                "kernel_index_in_R": norm_g,
                "target_is_J_fixed_mod_kernel": False,
                "exact_CVP_minimum_squared": minimum,
                "CVP_comparator_nodes": nodes,
                "threshold_energy": bound, "candidate_energy": q0,
                "graph_qualifies": graph_det < threshold,
                "graph_equivalence_checked": True,
                "proper_projection_rejected": True,
                "whole_module_with_kernel_intersection_rejected": True,
            })
    return records


def main():
    records = []
    for n in (2, 4, 8):
        for coefficients in ((3,)+(0,)*(n-1), (2, 1)+(0,)*(n-2)):
            records.extend(run_case(n, coefficients))
    output = {
        "all_checks_passed": True,
        "records": records,
        "checked_candidate_graphs": len(records),
        "qualifying_graphs": sum(r["graph_qualifies"] for r in records),
        "arbitrary_kernel_reduction_checked_on_examples": True,
        "NP_hardness_theorem_independently_verified": False,
        "relative_optimizer_implemented": False,
        "universal_exact_svp_proved": False,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({k: output[k] for k in (
        "all_checks_passed", "checked_candidate_graphs", "qualifying_graphs")}))


if __name__ == "__main__":
    main()
