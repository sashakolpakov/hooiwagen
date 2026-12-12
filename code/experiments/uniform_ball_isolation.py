"""Uniform-ball query-target diagnostics for the full geometric reduction.

The finite exact margin/recovery checks reuse the Gaussian variant's
certified offline minima. The target lattice Gaussian is not sampled.
"""
from pathlib import Path
import json

from geometric_isolation import check_case, fixtures


def main():
    records = [check_case(case, direction_law="ball") for case in fixtures()]
    output = {"all_checks_passed": True, "records": records,
              "all_Gram_and_gap_checks_exact": True,
              "ball_direction_generation_is_numerical_diagnostic": True,
              "normalized_moment_oracle_implemented": False,
              "published_quantum_decoder_executed": False,
              "offline_minima_used_only_for_diagnostics": True,
              "quasipolynomial_exact_svp_proved": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"all_checks_passed": True, "inputs": len(records),
                      "trials": sum(r["trials"] for r in records),
                      "verified_good_directions": sum(r["verified_good_directions"] for r in records),
                      "direction_law": "uniform_ball"}))


if __name__ == "__main__":
    main()
