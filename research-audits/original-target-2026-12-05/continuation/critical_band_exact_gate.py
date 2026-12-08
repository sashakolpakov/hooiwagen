"""Exact finite interval-gate checks; no shortest-vector enumeration.

The degree/exponent panel is fixed in CASES. The recurrence below is linear
Chebyshev recurrence, independently of the source's doubled-angle routine.
Run from any directory; results are written only to a requested fresh path.
"""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "experiments"))
from acoustic_first_shell import rail_diagonal


CASES = tuple(
    (n, e)
    for n in (512, 1024)
    for e in (*range(n // 8 + 2 * (n.bit_length() - 1) - 6,
                     n // 8 + 2 * (n.bit_length() - 1) - 1),
              n // 5, n // 4, n)
)


def scaled_chebyshev_linear(n, a, b):
    """B^(n/2) * 2T_(n/2)(A/(2B)), by C_j=A C_(j-1)-B²C_(j-2)."""
    previous, current = 2, a
    b_squared = b * b
    for _ in range(2, n // 2 + 1):
        previous, current = current, a * current - b_squared * previous
    return current


def run():
    rows = []
    for n, exponent in CASES:
        started = time.monotonic()
        b = 1 << exponent
        a = rail_diagonal(n, b)
        assert a < 2 * b and n >= 512
        numerator = scaled_chebyshev_linear(n, a, b)
        assert numerator > 0
        denominator_exponent = exponent * (n // 2)
        # Psi > 2^(1-n/8); all powers in this panel are nonnegative.
        gate = (numerator << (n // 8 - 1)) > (1 << denominator_exponent)
        # Folded cap/g < 17/10 iff (1/(2g_H^4))^(n/4) < (17/10)^(n/4).
        degree = n // 4
        trace_left = 4 * (1 << (exponent * n)) * 10**degree
        trace_right = (1 << degree) * numerator**2 * 17**degree
        trace_gate = trace_left < trace_right
        # g_H < 1/2 means every dyadic folding index fails the c0 test.
        half_scale = numerator**2 < (1 << (2 + exponent * n - n))
        row = {
            "n": n, "exponent": exponent, "A": str(a),
            "interval_gate": gate, "folded_trace_17_over_10": trace_gate,
            "all_norm_folds_fail_c0_by_half_scale": half_scale,
            "chebyshev_numerator_sha256": hashlib.sha256(
                numerator.to_bytes((numerator.bit_length() + 7) // 8, "big")
            ).hexdigest(),
            "seconds": time.monotonic() - started,
        }
        if gate:
            row["certified_squared_minimum"] = str(2 * b + (a - 2 * b) * (n - 1))
            row["certified_shortest_vectors"] = 2 * n
        rows.append(row)
        print(n, exponent, "interval", gate, "trace", trace_gate,
              "all-folds-decline", half_scale, flush=True)
    return {
        "scope": "Exact sufficient inequalities only; no quantum run or ball enumeration.",
        "cases": rows,
        "interval_passes": sum(r["interval_gate"] for r in rows),
        "trace_passes": sum(r["folded_trace_17_over_10"] for r in rows),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit("Refusing to replace a result ledger")
    result = run()
    with args.output.open("x") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
