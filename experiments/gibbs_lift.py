"""Exact thermal-sampler audit for the primitive norm-97 lattice.

The proposal is a product discrete Gaussian. A certified energy shift improves
nonzero rejection; the unshifted baseline's rare event is also counted.
Fixed-bound rational LDL enumeration and a certified spectral lower bound
enclose the infinite partition function. Lifts use the full product Gibbs law.
This is a research verifier, not a quasipolynomial SVP state factory.
"""
from collections import Counter
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json
import sys

from dyadic_counterexample import make_gram, integral_squares
from exact_svp import ldl, energy, NodeLimit

# Lifted rational partition bounds have large, explicitly retained endpoints.
sys.set_int_max_str_digits(100000)


def energy_histogram(g, bound, node_limit=3000000):
    n = len(g)
    lower, diagonal = ldl(g)
    x, histogram, nodes = [0] * n, Counter(), 0

    def visit(i, used):
        nonlocal nodes
        nodes += 1
        if nodes > node_limit:
            raise NodeLimit(f"Fixed-bound enumeration exceeded {node_limit} nodes")
        if i < 0:
            q = energy(g, x)
            assert used == q and 0 <= q <= bound
            histogram[q] += 1
            return
        remaining = Fraction(bound) - used
        assert remaining >= 0
        center = sum(lower[j][i] * x[j] for j in range(i + 1, n))
        radius_squared = remaining / diagonal[i]
        den, num = center.denominator, center.numerator
        radius = isqrt((radius_squared.numerator * den ** 2) // radius_squared.denominator)
        lo, hi = -((radius + num) // den), (radius - num) // den
        if hi - lo + 1 > node_limit - nodes:
            raise NodeLimit("One fixed-bound interval exceeds the remaining node budget")
        for z in range(lo, hi + 1):
            x[i] = z
            term = diagonal[i] * (Fraction(z) + center) ** 2
            assert used + term <= bound
            visit(i - 1, used + term)
        x[i] = 0

    visit(n - 1, Fraction(0))
    assert histogram[0] == 1 and all(histogram[e] % 2 == 0 for e in histogram if e)
    return histogram, nodes


def theta_interval(t, cutoff=2):
    """For 0<t<1, bound sum_{z in Z} t^(z^2) with rational endpoints."""
    assert 0 < t < 1
    lower = 1 + 2 * sum((t ** (z * z) for z in range(1, cutoff + 1)), Fraction(0))
    # (cutoff+1+j)^2 >= (cutoff+1)^2+j.
    tail = 2 * t ** ((cutoff + 1) ** 2) / (1 - t)
    return lower, lower + tail


def interval_string(lo, hi):
    assert 0 <= lo <= hi
    return {"lower": str(lo), "upper": str(hi),
            "approximate_lower": float(lo), "approximate_upper": float(hi)}


def audit_temperature(g, histogram, cutoff, bits):
    assert bits % 4 == 0
    n, t = len(g), Fraction(1, 2 ** bits)
    zlo = sum((count * t ** e for e, count in histogram.items()), Fraction(0))
    # q >= ||x||^2/2. Split t^q=t^(q/2)*t^(q/2) on q>cutoff.
    theta_argument = Fraction(1, 2 ** (bits // 4))
    theta_upper = 1 + 2 * theta_argument / (1 - theta_argument)
    tail = Fraction(1, 2 ** (bits * (cutoff + 1) // 2)) * theta_upper ** n
    zhi = zlo + tail
    assert 1 < zlo <= zhi
    proposal_base = theta_interval(Fraction(1, 2 ** (bits // 2)))
    plo, phi = (z ** n for z in proposal_base)
    assert zhi <= phi
    minimum = min(e for e in histogram if e)
    shortest_weight = histogram[minimum] * t ** minimum
    shifted_proposal = Fraction(2, 3)
    assert t <= shifted_proposal ** 2 and minimum == 10
    shifted_1d = theta_interval(shifted_proposal, cutoff=12)
    shifted_zlo, shifted_zhi = (z ** n for z in shifted_1d)
    shifted_scale = shifted_proposal ** 20 / t ** 10
    conditional_lo, conditional_hi = shortest_weight / (zhi - 1), shortest_weight / (zlo - 1)
    assert 0 < conditional_lo <= conditional_hi <= 1
    lifts = []
    for copies in (1, 2, 4, 8, 16, 32, 64):
        low = copies * shortest_weight / (zhi ** copies - 1)
        high = copies * shortest_weight / (zlo ** copies - 1)
        # The exact inequality holds for every Z>1; use the same endpoint
        # for both expressions when checking it with rational arithmetic.
        assert high <= shortest_weight / (zlo - 1)
        assert low <= shortest_weight / (zhi - 1)
        lifts.append({"orthogonal_copies": copies,
                      "conditional_shortest_probability": interval_string(low, high)})
    return {"temperature_parameter": str(t), "binary_temperature_exponent": bits,
            "partition_function": interval_string(zlo, zhi),
            "certified_omitted_target_weight_upper": str(tail),
            "proposal_partition_function": interval_string(plo, phi),
            "target_rejection_acceptance": interval_string(zlo / phi, min(Fraction(1), zhi / plo)),
            "nonzero_probability_after_target_preparation":
                interval_string(1 - 1 / zlo, 1 - 1 / zhi),
            "combined_proposal_and_nonzero_acceptance":
                interval_string((zlo - 1) / phi, min(Fraction(1), (zhi - 1) / plo)),
            "acceptance_from_proposal_conditioned_nonzero":
                interval_string((zlo - 1) / (phi - 1),
                                min(Fraction(1), (zhi - 1) / (plo - 1))),
            "conditional_shortest_probability": interval_string(conditional_lo, conditional_hi),
            "combined_shortest_weight_from_proposal":
                interval_string(shortest_weight / phi, shortest_weight / plo),
            "energy_shifted_proposal": {
                "proposal_base": str(shifted_proposal),
                "certified_energy_lower_bound": 10,
                "proposal_partition_function": interval_string(shifted_zlo, shifted_zhi),
                "acceptance_conditioned_proposal_nonzero":
                    interval_string(shifted_scale * (zlo - 1) / (shifted_zhi - 1),
                                    shifted_scale * (zhi - 1) / (shifted_zlo - 1)),
                "shortest_success_per_proposal":
                    interval_string(histogram[minimum] * shifted_proposal ** 20 / (shifted_zhi - 1),
                                    histogram[minimum] * shifted_proposal ** 20 / (shifted_zlo - 1))},
            "lifts": lifts}


def finite_product_check():
    # An independently enumerated finite Gibbs law and its entire pair space.
    from itertools import product
    from arithmetic_descent import quartic_gram
    g = quartic_gram(7, 4)
    points = tuple(product((-1, 0, 1), repeat=4))
    counts = Counter(energy(g, v) for v in points)
    pair_counts = Counter(energy(g, x) + energy(g, y) for x in points for y in points)
    assert pair_counts == Counter({e: sum(a * b for i, a in counts.items()
                                         for j, b in counts.items() if i + j == e)
                                  for e in pair_counts})
    t = Fraction(1, 2)
    z = sum(count * t ** e for e, count in counts.items())
    zpair = sum(count * t ** e for e, count in pair_counts.items())
    minimum = min(e for e in counts if e)
    w = counts[minimum] * t ** minimum
    assert zpair == z * z and pair_counts[minimum] == 2 * counts[minimum]
    base, lifted = w / (z - 1), 2 * w / (zpair - 1)
    assert lifted == 2 / (z + 1) * base < base
    return {"points": len(points), "all_pairs_checked": len(points) ** 2,
            "minimum_energy": minimum, "base_conditional_shortest_probability": str(base),
            "lifted_conditional_shortest_probability": str(lifted)}


def export_spectral_certificate(g):
    n = len(g)
    assert n == 16
    margin = tuple(tuple(2 * g[i][j] - int(i == j) for j in range(n)) for i in range(n))
    rows, scale = integral_squares(margin)
    form = "[\n" + ",\n".join(
        f"  ⟨{w}, {p}, [" + ", ".join(map(str, previous)) + "]⟩"
        for w, p, previous in rows) + "\n]"
    squares = ", ".join(f"sq_nonneg (v {i})" for i in range(n))
    source = f'''import DyadicCounterexample
import GibbsLift

/-! Generated exact spectral bound and valid Gaussian rejection weights.
No uniform sampling-complexity bound for the full target class is claimed. -/

namespace Rumor.GibbsSpectral

open DyadicCounterexample ExactEnumeration

set_option maxRecDepth 100000
set_option maxHeartbeats 0

def normSquared (v : Vec) : ℤ := ((coordinates v).map (fun x => x ^ 2)).sum

def spectralScale : ℤ := {scale}

def spectralForm : List Row := {form}

theorem weights_nonnegative : ∀ r ∈ spectralForm, 0 ≤ r.weight := by decide +kernel
theorem spectralScale_positive : 0 < spectralScale := by decide +kernel

theorem spectral_identity (v : Vec) :
    energy spectralForm [] (coordinates v).reverse =
      spectralScale * (2 * q v - normSquared v) := by
  simp [spectralForm, coordinates, energy, linear, dot, q, quadratic, gram,
    spectralScale, normSquared]
  ring

theorem euclidean_lower_bound (v : Vec) : normSquared v ≤ 2 * q v := by
  have hn := energy_nonneg spectralForm weights_nonnegative [] (coordinates v).reverse
  rw [spectral_identity] at hn
  have hp := spectralScale_positive
  nlinarith

theorem normSquared_nonnegative (v : Vec) : 0 ≤ normSquared v := by
  simp only [normSquared, coordinates, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  nlinarith [{squares}]

def rejectionExponent (v : Vec) : ℕ := (2 * q v - normSquared v).toNat

theorem rejection_weight_correct {{F : Type*}} [Monoid F] (t : F) (v : Vec) :
    t ^ (normSquared v).toNat * t ^ rejectionExponent v = t ^ (2 * q v).toNat := by
  rw [← pow_add]
  apply congrArg (fun e : ℕ => t ^ e)
  have hn := normSquared_nonnegative v
  have hb := euclidean_lower_bound v
  dsimp [rejectionExponent]
  omega

theorem shifted_weight_correct {{F : Type*}} [Field F] (s t : F) (hs : s ≠ 0)
    (v : Vec) (hv : v ≠ 0) :
    s ^ (normSquared v).toNat * (t / s ^ 2) ^ ((q v).toNat - 10) *
        s ^ (2 * (q v).toNat - (normSquared v).toNat) =
      s ^ 20 * t ^ ((q v).toNat - 10) := by
  have he := exact_lower_bound v hv
  have hn := normSquared_nonnegative v
  have hb := euclidean_lower_bound v
  apply GibbsLift.shifted_rejection_weight s t hs 2 (q v).toNat 10 (normSquared v).toNat
  · omega
  · omega

end Rumor.GibbsSpectral
'''
    path = Path(__file__).resolve().parent.parent / "lean/GibbsSpectral.lean"
    path.write_text(source)
    return path


def main():
    g, cutoff = make_gram(), 24
    lean_certificate = export_spectral_certificate(g)
    margin = tuple(tuple(2 * g[i][j] - int(i == j) for j in range(len(g))) for i in range(len(g)))
    lower, diagonal = ldl(margin)
    assert all(z > 0 for z in diagonal)
    histogram, nodes = energy_histogram(g, cutoff)
    assert min(e for e in histogram if e) == 10 and histogram[10] == 64
    print(json.dumps({"enumeration_completed": True, "nodes": nodes,
                      "vectors_below_cutoff": sum(histogram.values())}), flush=True)
    temperatures = [audit_temperature(g, histogram, cutoff, bits) for bits in (8, 16)]
    result = {"degree": 16, "ring_rank": 1, "integral_gram": g,
              "spectral_certificate": {"matrix": "2*G-I", "exact_LDL_positive": True,
                                       "positive_diagonal": [str(z) for z in diagonal]},
              "energy_cutoff": cutoff, "energy_histogram": dict(sorted(histogram.items())),
              "exact_enumeration_nodes": nodes, "temperatures": temperatures,
              "lean_spectral_certificate": str(lean_certificate),
              "finite_product_check": finite_product_check(),
              "all_bounds_and_probability_comparisons_use_exact_rationals": True,
              "decimal_values_are_display_only": True,
              "polynomial_cost_nonzero_gaussian_factory_proved": False,
              "universal_quantum_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"temperatures": [{"bits": c["binary_temperature_exponent"],
                                        "shortest_given_nonzero": c["conditional_shortest_probability"],
                                        "combined_nonzero_acceptance": c["combined_proposal_and_nonzero_acceptance"]}
                                       for c in temperatures], "results": str(target)}), flush=True)


if __name__ == "__main__":
    main()
