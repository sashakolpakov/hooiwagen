"""Exact complementary-tower certificates, with no sign-pool search.

The two coefficient covectors certify each nonzero standard rank-one
primitive coset. Direct sums give at most 2r covectors at ring rank r.
This does not solve arbitrary invariant metrics.
"""
from pathlib import Path
import json

from odd_dual_certificate import orbit_sum
from scalar_schur import shift_matrix


def complementary_pair(n):
    assert n >= 1 and n & (n-1) == 0
    a, b = (1,), (1,)
    while len(a) < n:
        a, b = a+b, a+tuple(-z for z in b)
    return a, b


def main():
    checks = []
    for n in (1, 2, 4, 8, 16, 32, 64):
        a, b = complementary_pair(n)
        assert all(z in (-1, 1) for z in a+b)
        action = shift_matrix(n)
        sa, sb = orbit_sum(a, action), orbit_sum(b, action)
        assert all(sa[i][j]+sb[i][j] == 2*n*int(i == j)
                   for i in range(n) for j in range(n))
        checks.append({"degree": n, "dual_orbits": 2,
                       "certificate_identity_checked_over_Z": True,
                       "primitive_minimum_certified": 1})
    output = {"all_checks_passed": True, "records": checks,
              "construction_uses_covector_enumeration": False,
              "arbitrary_invariant_metric_solver": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"all_checks_passed": True, "degrees": [c["degree"] for c in checks],
                      "dual_orbits_per_degree": 2}))


if __name__ == "__main__":
    main()
