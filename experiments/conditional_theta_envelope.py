"""Exact cost witnesses for the fixed cyclic-basis Klein proposal.

This verifies rational identities behind MOMENT_NORMALIZATION.md. It does
not enumerate lattice points, prepare a quantum state, or prove a lower
bound for other proposals or for approximate Gaussian sampling.
"""
from fractions import Fraction as F
from math import gcd, lcm
from functools import reduce
from pathlib import Path
import json

from exact_svp import energy, ldl
from scalar_schur import (
    add, congruence, identity, inverse, matrix_vector, scale, shift_matrix,
)


def nearest_integer(x):
    return (x + F(1, 2)).numerator // (x + F(1, 2)).denominator


def check(n):
    pi = add(identity(n), scale(-1, shift_matrix(n)))
    h = congruence(identity(n), pi)
    lower, pivots = ldl(h)
    pinv = inverse(pi)
    delta = (1,) + (0,)*(n-1)
    center = tuple(-z for z in matrix_vector(pinv, delta))
    assert center == (-F(1, 2),)*n
    offsets = []
    for i in range(n):
        a = center[i] + sum(lower[j][i]*center[j] for j in range(i+1, n))
        den = lcm(a.denominator, *(lower[j][i].denominator for j in range(i+1, n)))
        step = F(reduce(gcd, [den] + [int(den*lower[j][i]) for j in range(i+1, n)]), den)
        remainder = a % step
        offsets.append(min(remainder, step-remainder))
    assert offsets == [F(0)]*(n-2) + [F(1, n), F(1, 2)]
    ell = sum(d*x*x for d, x in zip(pivots, offsets))
    assert ell == F(1, n-1)

    # The separate lower exponents occur simultaneously at a true minimum.
    v = (0,)*(n-1) + (1,)
    z = matrix_vector(pinv, tuple(x-y for x, y in zip(v, delta)))
    assert all(x.denominator == 1 for x in z)
    assert z == (F(-1),)*(n-1) + (F(0),)
    u = matrix_vector(pinv, v)
    residual = tuple(u[i] + sum(lower[j][i]*u[j] for j in range(i+1, n))
                     for i in range(n))
    rounded = tuple(nearest_integer(x) for x in residual)
    distances = tuple(abs(x-k) for x, k in zip(residual, rounded))
    assert list(distances) == offsets
    assert sum(d*x*x for d, x in zip(pivots, residual)) == energy(identity(n), v) == 1

    # A rational small displacement; the theorem covers every such t.
    t = tuple(F((3*i % 5)-2, 64*n) for i in range(n))
    norm_t = energy(identity(n), t)
    assert norm_t <= F(1, 256)
    tu = matrix_vector(pinv, t)
    tr = tuple(tu[i] + sum(lower[j][i]*tu[j] for j in range(i+1, n))
               for i in range(n))
    assert sum(d*x*x for d, x in zip(pivots, tr)) == norm_t
    shifted_f = sum(d*(r-s-nearest_integer(r-s))**2
                    for d, r, s in zip(pivots, residual, tr))
    same_rounding = sum(d*(r-s-k)**2 for d, r, s, k in zip(pivots, residual, tr, rounded))
    assert shifted_f <= same_rounding
    assert same_rounding <= ell + F(33, 256)
    if n >= 4:
        assert F(225, 256)-ell-F(33, 256) >= F(5, 12)
    return {"dimension": n, "ring_rank": 1, "minimum": 1,
            "kernel_minimum": 2, "separate_exponent": str(ell),
            "minimum_witness_attains_all_local_exponents": True,
            "small_displacement_squared_norm": str(norm_t),
            "shifted_local_exponent": str(shifted_f),
            "inverse_temperature": 2**16*n*n}


def main():
    records = [check(n) for n in (2, 4, 8, 16, 32, 64)]
    output = {"all_exact_checks_passed": True, "records": records,
              "cost_bound_for_dimension_at_least_four": "p <= 3 D exp(-5 beta / 12)",
              "scope": "Exact rejection using the fixed cyclic-basis Klein proposal",
              "arbitrary_sampler_lower_bound": False,
              "approximate_sampler_lower_bound": False,
              "quasipolynomial_exact_svp_proved": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"all_exact_checks_passed": True, "dimensions": [r["dimension"] for r in records],
                      "no_lattice_enumeration_used": True}))


if __name__ == "__main__":
    main()
