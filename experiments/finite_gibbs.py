"""Exact, enumeration-free bounds for a finite norm-97 rejection circuit.

The proposal is sixteen independent nine-point states. Zero is rejected by
the acceptance bit, so there is no nonzero-state preparation oracle. This
script checks rational bounds, not a simulation of the 9**16 amplitudes.
The input's energy and spectral certificates are checked separately in Lean.
"""
from fractions import Fraction
from pathlib import Path
import json

from dyadic_counterexample import make_gram


def audit():
    dimension, radius = 16, 4
    s, t = Fraction(2, 3), Fraction(1, 2**40)
    lower, spectral_domination, gap = 10, 2, 2
    assert 0 < t <= s**spectral_domination < 1
    theta = sum((s ** (j*j) for j in range(-radius, radius+1)), Fraction(0))
    proposal_partition = theta**dimension
    # One proved shortest witness suffices; its location is not used by the circuit.
    acceptance_lower = s ** (spectral_domination*lower) / proposal_partition
    relative_excited_weight_upper = (2*radius+1)**dimension * t**gap
    conditional_shortest_lower = 1 / (1 + relative_excited_weight_upper)

    randomized_grover_length, rounds = 2**18, 80
    assert randomized_grover_length**2 * acceptance_lower >= 1
    # Each round chooses equally between the original attempt and a uniformly
    # randomized Grover iterate. The elementary two-dimensional rotation bound
    # gives >=1/8 success for every p>=acceptance_lower, including p>=1/2.
    failure_upper = Fraction(7, 8)**rounds
    calls_upper = rounds * (2*randomized_grover_length + 1)
    per_call_error = Fraction(1, 2**80)
    # Operator-norm errors add; measurement TV error is at most twice this sum.
    total_variation_error = 2 * calls_upper * per_call_error
    overall_success = (1-failure_upper) * conditional_shortest_lower - total_variation_error
    assert failure_upper < Fraction(1, 40000)
    assert conditional_shortest_lower > Fraction(99999999, 100000000)
    assert overall_success > Fraction(9999, 10000)

    g = make_gram()
    assert len(g) == dimension
    # A simple absolute-value bound controls the finite arithmetic registers.
    max_energy = radius**2 * sum(abs(x) for row in g for x in row)
    return {
        "field_degree": dimension, "module_rank": 1,
        "proposal_coordinate_alphabet": list(range(-radius, radius+1)),
        "number_of_proposal_points": (2*radius+1)**dimension,
        "proposal_includes_zero": True,
        "zero_rejected_by_acceptance_bit": True,
        "uses_infinite_gaussian_state_oracle": False,
        "uses_energy_histogram_or_count_of_shortest_vectors": False,
        "proposal_base": str(s), "target_base": str(t),
        "certified_nonzero_energy_lower_bound": lower,
        "certified_spectral_domination": spectral_domination,
        "certified_energy_gap": gap,
        "one_dimensional_proposal_partition": str(theta),
        "proposal_partition": str(proposal_partition),
        "acceptance_probability_lower": str(acceptance_lower),
        "acceptance_probability_lower_display": float(acceptance_lower),
        "relative_excited_weight_upper": str(relative_excited_weight_upper),
        "conditional_shortest_probability_lower": str(conditional_shortest_lower),
        "conditional_shortest_probability_lower_display": float(conditional_shortest_lower),
        "randomized_grover_length": randomized_grover_length,
        "amplification_rounds": rounds,
        "per_round_failure_upper": "7/8",
        "no_acceptance_probability_upper": str(failure_upper),
        "preparer_and_inverse_calls_upper": calls_upper,
        "per_call_operator_norm_error_bound": str(per_call_error),
        "measurement_total_variation_error_bound": str(total_variation_error),
        "overall_shortest_success_probability_lower": str(overall_success),
        "overall_shortest_success_probability_lower_display": float(overall_success),
        "finite_box_energy_upper_bound": max_energy,
        "energy_register_bits_suffice": max_energy.bit_length(),
        "all_probability_decisions_use_exact_rationals": True,
        "decimal_values_are_display_only": True,
        "lean_checks_unknown_probability_rotation_bound": True,
        "lean_checks_finite_quantum_gate_semantics": False,
        "universal_quasipolynomial_solver_proved": False,
    }


if __name__ == "__main__":
    result = audit()
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: result[k] for k in (
        "acceptance_probability_lower_display",
        "conditional_shortest_probability_lower_display",
        "preparer_and_inverse_calls_upper",
        "overall_shortest_success_probability_lower_display",
        "finite_box_energy_upper_bound",
    )}, indent=2))
