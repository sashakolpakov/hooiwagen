"""Check the geometric isolation/moment reduction against offline minima.

All vector/Gram identities, margins, norm bounds, and final small-radius
CVP checks use rational arithmetic. Gaussian draws and finite-set Gibbs
weights are numerical diagnostics. No normalized Gaussian moment oracle
or efficient cold Gaussian sampler is implemented here.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import exp, isqrt
from pathlib import Path
from random import Random
import json

from dyadic_counterexample import make_gram
from exact_svp import energy, ldl
from integral_mixing import block, diagonal
from odd_dual_certificate import affine_energy_progression
from scalar_schur import (
    add, congruence, identity, inverse, matmul, matrix_vector, scale, shift_matrix,
)
from small_modulus_recovery import bounded_cvp


def ceil_sqrt(n):
    n = F(n)
    a = isqrt(n.numerator//n.denominator)
    return a+int(a*a != n)


def rational_direction(lower, pivots, rng):
    """Whiten in exact LDL coordinates, then solve the triangle exactly.

    Physical error comes from the one-dimensional normal/diagonal square
    root approximations, rather than the condition of the input basis.
    """
    n = len(pivots)
    with localcontext() as ctx:
        ctx.prec = 80
        u = [F(Decimal.from_float(rng.gauss(0, 1))/
               (Decimal(p.numerator)/Decimal(p.denominator)).sqrt()) for p in pivots]
    result = [F(0)]*n
    for i in reversed(range(n)):
        result[i] = u[i]-sum(lower[j][i]*result[j] for j in range(i+1, n))
    return tuple(result), sum(p*x*x for p, x in zip(pivots, u))


def rational_ball_direction(lower, pivots, rng):
    """Diagnostic approximation to the uniform ball of radius 1+1/(4D)."""
    direction, norm = rational_direction(lower, pivots, rng)
    d, u = len(pivots), rng.random()
    if norm == 0 or u == 0:
        return (F(0),)*d, F(0)
    with localcontext() as ctx:
        ctx.prec = 80
        radius = (Decimal(4*d+1)/Decimal(4*d))*\
            (Decimal.from_float(u).ln()/Decimal(d)).exp()
        factor = F(radius/(Decimal(norm.numerator)/Decimal(norm.denominator)).sqrt())
    return tuple(factor*x for x in direction), factor*factor*norm


def transformed_case(name, g, j, n, rank, delta, minima, minimum, bound, shear=None):
    d = len(g)
    if shear is not None:
        sinv = inverse(shear)
        g, j = congruence(g, shear), matmul(sinv, matmul(j, shear))
        delta = matrix_vector(sinv, delta)
        minima = [matrix_vector(sinv, v) for v in minima]
        assert all(F(z).denominator == 1 for row in j for z in row)
        assert all(F(z).denominator == 1 for v in minima for z in v)
        j = tuple(tuple(int(z) for z in row) for row in j)
        delta = tuple(map(int, delta))
        minima = [tuple(map(int, v)) for v in minima]
    assert d == n*rank and congruence(g, j) == g
    assert minima and all(energy(g, v) == minimum for v in minima)
    return {"name": name, "g": g, "j": j, "n": n, "rank": rank,
            "delta": delta, "minima": list(map(tuple, minima)),
            "minimum": minimum, "B": bound}


def check_case(case, trials=32, direction_law="gaussian"):
    g, j, points = case["g"], case["j"], case["minima"]
    d = len(g)
    pi = add(identity(d), scale(-1, j))
    _, modulus = affine_energy_progression(g, pi, case["delta"])
    assert modulus % 2 == 0
    metric_divisor = min(case["B"], modulus//2)
    g = scale(F(1, metric_divisor), g)
    b, minimum = F(case["B"], metric_divisor), F(case["minimum"], metric_divisor)
    lower, pivots = ldl(g)
    pinv, kernel_gram = inverse(pi), congruence(g, pi)
    assert b/2 < minimum <= b
    rng = Random(731)
    assert direction_law in ("gaussian", "ball")
    ball = direction_law == "ball"
    factor = 128*ceil_sqrt(b)*(1 if ball else ceil_sqrt(d))
    beta = 2**16*d*d
    good, gaps, decoder_nodes = 0, [], None
    for _ in range(trials):
        sample = rational_ball_direction if ball else rational_direction
        direction, expected_norm = sample(lower, pivots, rng)
        norm = energy(g, direction)
        assert norm == expected_norm
        if norm > (4 if ball else 25*d):
            continue
        gdirection = matrix_vector(g, direction)
        scores = [sum(a*z for a, z in zip(gdirection, v)) for v in points]
        order = sorted(range(len(points)), key=lambda i: scores[i], reverse=True)
        first, second = order[:2]
        margin = scores[first]-scores[second]
        if margin <= 0 or 256*(d*d if ball else d)*margin*margin < b:
            continue
        good += 1
        winner = points[first]
        shift = tuple(z/factor for z in direction)
        assert energy(g, shift) <= F(1, 256*b)
        gap = 2*margin/factor
        assert gap >= F(1, 4096*d)
        gaps.append(gap)
        # Check preservation against explicit nonminimum coset points.
        for i in range(min(4, d)):
            w = tuple(winner[k]+pi[k][i] for k in range(d))
            delta_energy = energy(g, w)-minimum
            if delta_energy:
                assert delta_energy >= 2
                cross = sum(a*(x-y) for a, x, y in zip(gdirection, w, winner))/factor
                assert delta_energy-2*cross >= F(delta_energy, 2)
        if decoder_nodes is None:
            # Finite minimum-set moment only; infinite tails are bounded in the note.
            weights = [F.from_float(exp(-float(beta*2*(scores[first]-s)/factor)))
                       for s in scores]
            total = sum(weights)
            mean = tuple(sum(weight*v[i] for weight, v in zip(weights, points))/total
                         for i in range(d))
            error = tuple(x-y for x, y in zip(mean, winner))
            assert energy(g, error) <= F(b, 65536*d)
            noise_denominator = 1024*ceil_sqrt(d)*ceil_sqrt(g[0][0])
            noisy_mean = tuple(z+F(int(i == 0), noise_denominator) for i, z in enumerate(mean))
            target = matrix_vector(pinv, tuple(x-y for x, y in zip(noisy_mean, case["delta"])))
            vectors, decoder_nodes = bounded_cvp(kernel_gram, target, F(b, 4096*d),
                                                 node_limit=200000)
            recovered = [tuple(x+y for x, y in zip(case["delta"], matrix_vector(pi, v)))
                         for v in vectors]
            assert recovered == [winner]
    assert good > 0 and decoder_nodes is not None
    return {"input": case["name"], "dimension": d, "ring_rank": case["rank"],
            "direction_law": direction_law,
            "primitive_minimum": case["minimum"], "threshold_B": case["B"],
            "affine_energy_modulus": modulus, "working_metric_divisor": metric_divisor,
            "working_minimum": str(minimum), "working_threshold_B": str(b),
            "inverse_temperature_in_original_metric": str(F(beta, metric_divisor)),
            "complete_offline_minimizer_count": len(points), "trials": trials,
            "verified_good_directions": good,
            "smallest_verified_shifted_gap": str(min(gaps)),
            "unique_small_radius_recovery_nodes": decoder_nodes,
            "rational_LDL_direction_norm_identity_checked": True,
            "infinite_Gaussian_moment_computed": False}


def fixtures():
    cases = []
    for n in (2, 4, 8, 16):
        points = [tuple(sign*int(i == k) for i in range(n))
                  for k in range(n) for sign in (-1, 1)]
        cases.append(transformed_case(f"standard_{n}", identity(n), shift_matrix(n), n, 1,
                                      (1,)+(0,)*(n-1), points, 1, 1))
    n, metric_factor = 8, 2**160
    points = [tuple(sign*int(i == k) for i in range(n))
              for k in range(n) for sign in (-1, 1)]
    cases.append(transformed_case("standard_metric_scale_160", scale(metric_factor, identity(n)),
                                  shift_matrix(n), n, 1, (1,)+(0,)*(n-1), points,
                                  metric_factor, metric_factor))
    p = json.loads(Path(__file__).with_name("dyadic_counterexample.json").read_text())
    g, j, points = make_gram(), shift_matrix(16), p["minima"]
    cases.append(transformed_case("norm_97", g, j, 16, 1, (1,)+(0,)*15, points, 10, 10))
    shear = [list(row) for row in identity(16)]
    shear[0][-1] = 2**160
    cases.append(transformed_case("norm_97_shear_160", g, j, 16, 1,
                                  (1,)+(0,)*15, points, 10, 10, tuple(map(tuple, shear))))

    n = 4
    eye, zero = identity(n), scale(0, identity(n))
    shear = block(eye, add(eye, shift_matrix(n)), zero, eye)
    points = [tuple(sign*int(i == k) for i in range(2*n))
              for k in range(n) for sign in (-1, 1)]
    cases.append(transformed_case("rank_two_cross_terms", identity(2*n),
                                  diagonal(shift_matrix(n), shift_matrix(n)), n, 2,
                                  (1,)+(0,)*(2*n-1), points, 1, 1, shear))

    p = json.loads(Path(__file__).with_name("nonfree_class.json").read_text())
    g, j = tuple(map(tuple, p["gram"])), tuple(map(tuple, p["action"]))
    points = json.loads(Path(__file__).with_name("nonfree_minima.json").read_text())["all_minima"]
    cases.append(transformed_case("nonfree_order_17", g, j, 32, 1,
                                  (1,)+(0,)*31, points, 3, 3))
    pi = add(identity(32), scale(-1, j))
    deformed = add(scale(16, g), congruence(g, pi))
    assert all(energy(deformed, v) == 54 for v in points)
    # Other nonzero vectors have base energy >=4 and deformed energy >=68.
    cases.append(transformed_case("nonfree_metric_deformation", deformed, j, 32, 1,
                                  (1,)+(0,)*31, points, 54, 54))
    return cases


def main():
    records = [check_case(case) for case in fixtures()]
    output = {"all_checks_passed": True, "records": records,
              "all_Gram_and_gap_checks_exact": True,
              "Gaussian_probability_bound_formalized": False,
              "normalized_moment_oracle_implemented": False,
              "published_quantum_decoder_executed": False,
              "offline_minima_used_only_for_diagnostics": True,
              "quasipolynomial_exact_svp_proved": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"all_checks_passed": True, "inputs": len(records),
                      "trials": sum(r["trials"] for r in records),
                      "verified_good_directions": sum(r["verified_good_directions"] for r in records),
                      "nonfree_and_sheared_inputs_included": True}))


if __name__ == "__main__":
    main()
