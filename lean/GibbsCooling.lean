import GibbsLift
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-!
Exact accounting for successive diagonal energy filters. These statements
do not describe a mixing channel, a quantum annealing gap, or an SVP solver.
Even the true minimum is granted to the filters in the minimum-mass identity.
-/

namespace Rumor.GibbsCooling

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {A : Type*} [Fintype A]

def filtered (w : A → F) (E : A → ℕ) (lower : ℕ) (t : F) (x : A) : F :=
  w x * t ^ (E x - lower)

def minimumMass (w : A → F) (E : A → ℕ) (m : ℕ) : F :=
  ∑ x, if E x = m then w x else 0

omit [LinearOrder F] [IsStrictOrderedRing F] [Fintype A] in
theorem filter_composition (w : A → F) (E : A → ℕ) (a : ℕ) (t u : F) (x : A) :
    filtered (filtered w E a t) E a u x = filtered w E a (t * u) x := by
  simp only [filtered, mul_pow]
  ring

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem filter_minimum_mass (w : A → F) (E : A → ℕ) (m : ℕ) (t : F) :
    minimumMass (filtered w E m t) E m = minimumMass w E m := by
  classical
  unfold minimumMass
  apply Finset.sum_congr rfl
  intro x _
  by_cases hx : E x = m <;> simp [filtered, hx]

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem filter_lower_mass (w : A → F) (E : A → ℕ) (a m : ℕ) (t : F) :
    minimumMass (filtered w E a t) E m = minimumMass w E m * t ^ (m - a) := by
  classical
  unfold minimumMass
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro x _
  by_cases hx : E x = m <;> simp [filtered, hx]

theorem filter_lower_mass_le (w : A → F) (E : A → ℕ) (a m : ℕ) (t : F)
    (hw : ∀ x, 0 ≤ w x) (ht : 0 ≤ t) (ht1 : t ≤ 1) :
    minimumMass (filtered w E a t) E m ≤ minimumMass w E m := by
  rw [filter_lower_mass]
  have hmass : 0 ≤ minimumMass w E m := by
    classical
    apply Finset.sum_nonneg
    intro x _
    split_ifs
    · exact hw x
    · exact le_rfl
  exact mul_le_of_le_one_right hmass (pow_le_one₀ ht ht1)

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem normalized_joint_mass (w : A → F) (E : A → ℕ) (m : ℕ) (t : F)
    (hZ : (∑ x, filtered w E m t x) ≠ 0) :
    (∑ x, filtered w E m t x) *
      (minimumMass (filtered w E m t) E m / (∑ x, filtered w E m t x)) =
        minimumMass w E m := by
  rw [mul_div_cancel₀ _ hZ, filter_minimum_mass]

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem stage_probabilities_telescope (Z : ℕ → F) (n : ℕ)
    (hZ : ∀ i ≤ n, Z i ≠ 0) :
    (∏ i ∈ Finset.range n, Z (i + 1) / Z i) = Z n / Z 0 := by
  induction n with
  | zero => simp [hZ 0 le_rfl]
  | succ n ih =>
      rw [Finset.prod_range_succ, ih (fun i hi => hZ i (by omega))]
      have hn := hZ n (by omega)
      field_simp

/-- Bernoulli's inequality controls every stage, without bounding their product below. -/
theorem stage_point_lower (u : F) (hu : 0 ≤ u) (hu1 : u ≤ 1) (n : ℕ) :
    1 - (n : F) * u ≤ (1 - u) ^ n := by
  induction n with
  | zero => simp
  | succ n ih =>
      have hm := mul_le_mul_of_nonneg_right ih (sub_nonneg.mpr hu1)
      rw [pow_succ] at *
      push_cast
      nlinarith [mul_nonneg (Nat.cast_nonneg n : (0 : F) ≤ n) hu,
        mul_nonneg (show 0 ≤ (n : F) * u by positivity) hu]

end Rumor.GibbsCooling
