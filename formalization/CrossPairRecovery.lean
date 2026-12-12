import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Two elementary checks used in cross-pair recovery: prime-exponent
intersection and the tilted quadratic ratio. No number-field recovery
algorithm or search-cost hypothesis is asserted here. -/

namespace Rumor.CrossPairRecovery

/-- The cross-pair intersection cannot exceed either original pair sum. -/
theorem cross_prime_exponents (a b c d : ℕ) :
    min a d + min c b ≤ min (a + b) (c + d) := by
  apply le_min
  · exact add_le_add (min_le_left a d) (min_le_right c b)
  · simpa only [Nat.add_comm] using
      add_le_add (min_le_right a d) (min_le_left c b)

/-- Division-free comparison underlying the tilt. -/
theorem tilted_numerator_bound (x y A : ℝ)
    (hx : 0 ≤ x) (hxy : x ≤ y) (hA : A ^ 2 ≤ x ^ 2) :
    (x * y - A ^ 2) ^ 2 ≤ (y ^ 2 - A ^ 2) ^ 2 := by
  have hproduct : x ^ 2 ≤ x * y := by
    nlinarith [mul_nonneg hx (sub_nonneg.mpr hxy)]
  have hleft : 0 ≤ x * y - A ^ 2 := by linarith
  have hy : 0 ≤ y := le_trans hx hxy
  have hlinear : x * y - A ^ 2 ≤ y ^ 2 - A ^ 2 := by
    nlinarith [mul_nonneg hy (sub_nonneg.mpr hxy)]
  exact (sq_le_sq₀ hleft (le_trans hleft hlinear)).mpr hlinear

/-- The rational form of the tilt bound; no sign condition on `A` is needed. -/
theorem tilted_ratio_bound (x y A : ℝ)
    (hx : 0 ≤ x) (hy : 0 < y) (hxy : x ≤ y)
    (hA : A ^ 2 ≤ x ^ 2) :
    (x - (A / y) * A) ^ 2 ≤
      (y ^ 2 - A ^ 2) * (1 - (A / y) ^ 2) := by
  have hyne : y ≠ 0 := ne_of_gt hy
  calc
    (x - (A / y) * A) ^ 2 = (x * y - A ^ 2) ^ 2 / y ^ 2 := by
      field_simp [hyne]
    _ ≤ (y ^ 2 - A ^ 2) ^ 2 / y ^ 2 :=
      div_le_div_of_nonneg_right (tilted_numerator_bound x y A hx hxy hA)
        (sq_nonneg y)
    _ = (y ^ 2 - A ^ 2) * (1 - (A / y) ^ 2) := by
      field_simp [hyne]

/-- The energy-margin specialization, with `t = A / sqrt (E + h)`.
The estimate in fact holds for arbitrary real `A` with `A^2 ≤ E`. -/
theorem energy_tilt_bound (E A h : ℝ) (hE : 0 < E)
    (hh : 0 < h) (hA : A ^ 2 ≤ E) :
    let t := A / Real.sqrt (E + h)
    (Real.sqrt E - t * A) ^ 2 ≤
      (E + h - A ^ 2) * (1 - t ^ 2) := by
  dsimp only
  have hsum : 0 < E + h := add_pos hE hh
  have hsquare := Real.sq_sqrt (le_of_lt hE)
  have hsum_square := Real.sq_sqrt (le_of_lt hsum)
  have hbound := tilted_ratio_bound (Real.sqrt E) (Real.sqrt (E + h)) A
    (Real.sqrt_nonneg E) (Real.sqrt_pos.mpr hsum)
    (Real.sqrt_le_sqrt (by linarith : E ≤ E + h)) (by rwa [hsquare])
  rwa [hsum_square] at hbound

#print axioms cross_prime_exponents
#print axioms tilted_numerator_bound
#print axioms tilted_ratio_bound
#print axioms energy_tilt_bound

end Rumor.CrossPairRecovery
