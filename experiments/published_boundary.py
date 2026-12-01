"""Exact comparison of the published decoding scale with our primitive task.

Theorem B(a) guarantees a radius nd_min(M)/gamma, gamma>1. These
certificates compare the actual primitive distance with nd(M), which is
an upper bound for nd_min(M). They make no assertion that a program
cannot happen to return points beyond its guaranteed radius.
"""
from math import isqrt
from pathlib import Path
import json

from scalar_schur import add, congruence, energy, identity, scale, shift_matrix
from sunit_probe import determinant, multiplication_matrix
from correlation_search import relative_norm


def compare(name, g, j, vector, norm_allocation_squared):
    n = len(g)
    assert congruence(g, j) == g
    pi = add(identity(n), scale(-1, j))
    assert abs(determinant(pi)) == 2
    det_g = determinant(g)
    kernel_det = determinant(congruence(g, pi))
    assert kernel_det == 4*det_g
    m = energy(g, vector)
    allocation_norm = isqrt(norm_allocation_squared)
    assert allocation_norm**2 == norm_allocation_squared
    assert allocation_norm >= 2*n+1
    assert m**n >= det_g*norm_allocation_squared > kernel_det
    return {
        "name": name, "field_degree": n, "ring_rank": 1,
        "squared_primitive_distance": m, "gram_determinant": str(det_g),
        "kernel_gram_determinant": str(kernel_det),
        "power_of_squared_primitive_distance": str(m**n),
        "norm_of_allocation": allocation_norm,
        "orbit_gram_determinant": str(det_g*norm_allocation_squared),
        "am_gm_bound_verified_exactly": True,
        "primitive_distance_exceeds_kernel_normalized_determinant": True,
        "published_guaranteed_radius_does_not_reach_the_point": True,
        "claim_of_failure_beyond_the_published_guarantee": False,
    }


def list_parameter(n):
    """Smallest J with v_J < 2^(1/n), using integer powers only."""
    assert n >= 2 and n & (n-1) == 0
    def admissible(j):
        return (j+1)**(n*(j+1)) < 2**(2*j)*j**(n*j)
    lo, hi = 0, 1
    while not admissible(hi):
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if admissible(mid):
            hi = mid
        else:
            lo = mid
    assert admissible(hi) and (hi == 1 or not admissible(hi-1))
    k = n.bit_length()-1
    assert n < 2*hi and n*(k-1) < 2*hi
    return {"field_degree": n, "best_possible_gamma_upper_bound": "2^(1/n)",
            "least_list_index_below_that_bound": hi,
            "auxiliary_rank_at_least": 2*hi-1,
            "proved_lower_bound_twice_J": n*(k-1),
            "comparisons_use_only_integer_powers": True}


def main():
    here = Path(__file__).parent
    nonfree = json.loads((here/"nonfree_class.json").read_text())
    recovered = json.loads((here/"nonfree_search.json").read_text())
    g, j = tuple(map(tuple, nonfree["gram"])), tuple(map(tuple, nonfree["action"]))
    v = tuple(recovered["vector_in_input_basis"])
    sigma = tuple(recovered["sigma"])
    norm_sigma = determinant(multiplication_matrix(sigma))
    assert norm_sigma == 31**8
    records = [compare("nonfree_order_17", g, j, v, norm_sigma)]
    # The independent certificate proves the global primitive minimum and
    # the kernel minimum, rather than only supplying a witness.
    assert nonfree["minimum"] == 3 and nonfree["kernel_minimum"] == 4

    from dyadic_counterexample import make_gram
    free = json.loads((here/"correlation_search.json").read_text())
    g = make_gram()
    v = tuple(free["short_vector_discovered"])
    assert sum(v) % 2 and energy(g, v) == 10
    absolute_norm = abs(determinant(multiplication_matrix(v)))
    assert absolute_norm == 97
    # Check the relative norm independently of the supplied correlation.
    assert relative_norm(v) == tuple(free["relative_norm"])
    records.append(compare("free_nonunit_norm_97", g, shift_matrix(16), v,
                           absolute_norm**2))

    parameters = [list_parameter(n) for n in (2, 4, 8, 16, 32, 64)]
    result = {"records": records, "list_parameters": parameters, "all_checks_passed": True,
              "arithmetic": "unbounded integers; no floating-point root comparisons",
              "source_commit": "487d55985d80f85f6b749248c513ec43eae38336",
              "source_theorem": "PaperDefs/P01/PartTwo.lean: Theorem_Ba",
              "universal_exact_svp_theorem_verified": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"all_checks_passed": True, "cases": len(records),
                      "standard_coset_parameter_checks": len(parameters),
                      "exact_svp_gap_closed": False}))


if __name__ == "__main__":
    main()
