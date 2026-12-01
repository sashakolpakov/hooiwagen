"""Exact finite accounting for diagonal cooling, not an SVP hardness test.

The inputs are standard rank-one cyclotomic coefficient lattices. A fresh
product sampler solves these inputs efficiently. Sequential filtering from
the specified warmer distribution has a very different normalization cost.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json


def interval(x, places=30):
    denominator = 10**places
    floor = x.numerator*denominator//x.denominator
    return {"lower": str(F(floor, denominator)),
            "upper": str(F(floor+1, denominator)),
            "certified_rational_interval": True}


def nonzero_partition(t, n):
    a, b = t.numerator, t.denominator
    return F((b+2*a)**n-b**n, b**n)


def shifted_partition(t, n):
    return nonzero_partition(t, n)/t


def check_case(n):
    assert n >= 2 and n & (n-1) == 0
    initial_t = F(1, 2)
    ratio = 1-F(1, 2*n)
    target = F(1, 16*n)
    t = initial_t
    stages = 0
    while t > target:
        t *= ratio
        stages += 1
    assert initial_t*ratio**stages == t
    assert F(3, 64*n) < t <= target
    assert t/ratio > target

    initial_z = shifted_partition(initial_t, n)
    final_z = shifted_partition(t, n)
    initial_shortest = F(2*n, initial_z)
    acceptance = final_z/initial_z
    conditional_shortest = F(2*n, final_z)
    assert initial_shortest == F(n, 2**n-1)
    assert acceptance*conditional_shortest == initial_shortest
    assert F(9, 10) < conditional_shortest <= 1

    # This lower bound applies to every point and hence every stage.
    point_lower = ratio**(n-1)
    bernoulli_lower = 1-F(n-1, 2*n)
    assert point_lower >= bernoulli_lower > F(1, 2)

    indices = list(range(stages)) if n <= 8 else sorted({0, stages//2, stages-1})
    checked_probabilities = []
    product_acceptance = F(1)
    for i in indices:
        t0 = initial_t*ratio**i
        probability = shifted_partition(t0*ratio, n)/shifted_partition(t0, n)
        assert bernoulli_lower <= probability <= 1
        checked_probabilities.append(probability)
        if n <= 8:
            product_acceptance *= probability
    if n <= 8:
        assert product_acceptance == acceptance

    # Check the actual point set, independently of the binomial formula.
    explicit_points = 0
    if n <= 8:
        histogram = Counter(sum(a*a for a in x)
                            for x in product((-1, 0, 1), repeat=n) if any(x))
        assert histogram == {k: comb(n, k)*2**k for k in range(1, n+1)}
        assert sum(F(count)*initial_t**(k-1) for k, count in histogram.items()) == initial_z
        explicit_points = sum(histogram.values())

    # Fresh independent coordinates have no recursive filtering cost.
    fresh_shortest = 2*n*t/(1+nonzero_partition(t, n))
    assert fresh_shortest > F(21, 256) > F(1, 16)
    return {
        "degree": n,
        "ring_rank": 1,
        "true_squared_minimum": 1,
        "primitive_kernel_squared_minimum": 2,
        "cooling_stages": stages,
        "single_stage_parameter": str(ratio),
        "final_parameter_formula": f"(1/2)*({ratio})^{stages}",
        "all_stage_probability_certified_lower_bound": str(bernoulli_lower),
        "individual_stage_probabilities_computed": len(indices),
        "all_stage_product_computed_directly": n <= 8,
        "smallest_computed_stage_probability": interval(min(checked_probabilities)),
        "initial_shortest_probability": str(initial_shortest),
        "total_filter_acceptance": interval(acceptance),
        "conditional_shortest_probability": interval(conditional_shortest),
        "joint_accepted_shortest_probability": str(initial_shortest),
        "joint_mass_identity_exact": True,
        "fresh_product_sampler_shortest_probability": interval(fresh_shortest),
        "points_enumerated_for_independent_histogram_check": explicit_points,
    }


def main():
    cases = [check_case(n) for n in (2, 4, 8, 16, 32, 64)]
    output = {
        "all_checks_passed": True,
        "cases": cases,
        "arithmetic": "Exact rational arithmetic; displayed bounds are outward intervals",
        "general_quantum_cooling_lower_bound_proved": False,
        "metric_dependent_phase_factory_implemented": False,
        "universal_exact_svp_proved": False,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"all_checks_passed": True, "cases": len(cases),
                      "largest_degree": cases[-1]["degree"],
                      "largest_case_stages": cases[-1]["cooling_stages"],
                      "joint_mass_identity_exact": True}))


if __name__ == "__main__":
    main()
