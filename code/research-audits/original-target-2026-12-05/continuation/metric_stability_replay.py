"""Exact finite checks for NATIVE_ROW_METRIC_STABILITY.md.

These are existing repository controls, not a fresh holdout experiment.
Signed support enumeration exhausts every integer word of squared norm <= 3.
Run from any directory; the result JSON is written beside this script.
"""

import itertools
import json
from fractions import Fraction
from pathlib import Path


def check(n, p, omega):
    assert pow(omega, n, p) == p - 1
    powers = [pow(omega, i, p) for i in range(n)]
    counts = {}
    attempts = 0
    for energy in range(1, 4):
        hits = 0
        for support in itertools.combinations(powers, energy):
            for signs in itertools.product((-1, 1), repeat=energy):
                attempts += 1
                hits += sum(a * b for a, b in zip(support, signs)) % p == 0
        counts[str(energy)] = hits
    minimum = next(k for k in range(1, 4) if counts[str(k)])
    c, condition_cap = Fraction(17, 10), Fraction(6, 5)
    # kappa >= mu / (c p^(2/n)) is necessary. Compare without radicals.
    excluded = (c * condition_cap) ** n * p**2 < minimum**n
    assert minimum == 3 and excluded
    return dict(n=n, p=p, omega=omega, counts=counts, attempts=attempts,
                minimum=minimum, c=str(c), condition_cap=str(condition_cap),
                strict_exclusion_verified=excluded)


if __name__ == "__main__":
    result = {
        "scope": "Existing native controls; complete coefficient balls through squared energy three, then exact integer/rational certificate comparison. No quantum routine.",
        "cases": [check(32, 193, 125), check(64, 65537, 13987)],
    }
    output = Path(__file__).with_suffix(".json")
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))
