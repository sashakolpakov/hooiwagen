import Mathlib.Data.Rat.Lemmas
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
The integer-energy gate in the coefficient-norm reduction.

Only an invertible zero-preserving correspondence and certified relative
energy inequalities are assumed.  No field-linear factor, matrix square
root, numerical approximation routine, or complexity claim is postulated.
The original integer minimum is not supplied: a known nonzero vector of
energy at most the computable basis bound U is enough.

The conclusion permits a further (1 + epsilon)-approximation when minimizing
the perturbed energy.  In particular it applies to every exact nonzero
minimizer of that energy.  A positive common scale can be divided out.
-/

namespace Rumor.IntegralEnergyGap

/-- The explicit precision, computed from a known energy upper bound. -/
def epsilon (U : ℕ) : ℚ := 1 / (4 * ((U : ℚ) + 1))

theorem epsilon_pos (U : ℕ) : 0 < epsilon U := by
  unfold epsilon
  positivity

theorem epsilon_budget (U : ℕ) :
    epsilon U * (4 * ((U : ℚ) + 1)) = 1 := by
  unfold epsilon
  have h : (4 * ((U : ℚ) + 1)) ≠ 0 := by positivity
  exact div_mul_cancel₀ 1 h

theorem epsilon_le_quarter (U : ℕ) : epsilon U ≤ 1 / 4 := by
  have hU : (0 : ℚ) ≤ (U : ℚ) := by positivity
  have he := epsilon_pos U
  have hb := epsilon_budget U
  nlinarith [mul_nonneg (le_of_lt he) hU]

/-- The approximation budget leaves a strict gap between adjacent integers.
The factor 3 reserves room for both metric error and an approximate solver. -/
theorem separated_integer_energies (U : ℕ) (a b : ℤ)
    (haU : a ≤ (U : ℤ)) (hab : a < b) :
    (1 + 3 * epsilon U) * (a : ℚ) <
      (1 - epsilon U) * (b : ℚ) := by
  have he := epsilon_pos U
  have heq := epsilon_le_quarter U
  have hb := epsilon_budget U
  have haUQ : (a : ℚ) ≤ (U : ℚ) := by exact_mod_cast haU
  have habZ : a + 1 ≤ b := Int.add_one_le_iff.mpr hab
  have habQ : (a : ℚ) + 1 ≤ (b : ℚ) := by exact_mod_cast habZ
  have hnonneg : 0 ≤ (1 : ℚ) - epsilon U := by linarith
  have hstep := mul_le_mul_of_nonneg_left habQ hnonneg
  have hroom : 0 ≤ epsilon U * ((U : ℚ) - (a : ℚ)) := by
    exact mul_nonneg (le_of_lt he) (sub_nonneg.mpr haUQ)
  nlinarith

theorem approximation_factor_square (U : ℕ) :
    (1 + epsilon U) ^ 2 ≤ 1 + 3 * epsilon U := by
  have he := epsilon_pos U
  have heq := epsilon_le_quarter U
  nlinarith

/-- Pointwise protection of an integer energy ordering. -/
theorem protected_order (U : ℕ) (a b : ℤ) (a' b' : ℚ)
    (ha : 0 ≤ a) (haU : a ≤ (U : ℤ)) (hab : a < b)
    (ha' : a' ≤ (1 + epsilon U) * (a : ℚ))
    (hb' : (1 - epsilon U) * (b : ℚ) ≤ b') :
    (1 + epsilon U) * a' < b' := by
  have he := epsilon_pos U
  have haQ : (0 : ℚ) ≤ (a : ℚ) := by exact_mod_cast ha
  have hmul := mul_le_mul_of_nonneg_left ha' (by linarith : 0 ≤ 1 + epsilon U)
  have hsquare := mul_le_mul_of_nonneg_right (approximation_factor_square U) haQ
  have hsep := separated_integer_energies U a b haU hab
  nlinarith

/-- A known nonzero witness of energy at most U replaces knowledge of the
unknown original minimum. -/
theorem approximate_minimizer_is_global {A : Type*} [Zero A]
    (q : A → ℤ) (qApprox : A → ℚ) (U : ℕ)
    (hq : ∀ x, 0 ≤ q x)
    (hApprox : ∀ x,
      (1 - epsilon U) * (q x : ℚ) ≤ qApprox x ∧
      qApprox x ≤ (1 + epsilon U) * (q x : ℚ))
    (u : A) (hu : u ≠ 0) (huU : q u ≤ (U : ℤ))
    (x : A) (_hx : x ≠ 0)
    (hmin : ∀ y, y ≠ 0 → qApprox x ≤ (1 + epsilon U) * qApprox y) :
    q x ≤ (U : ℤ) ∧ ∀ y, y ≠ 0 → q x ≤ q y := by
  have hxU : q x ≤ (U : ℤ) := by
    by_contra hnot
    have hUx : (U : ℤ) < q x := lt_of_not_ge hnot
    have hux : q u < q x := lt_of_le_of_lt huU hUx
    have hstrict := protected_order U (q u) (q x) (qApprox u) (qApprox x)
      (hq u) huU hux (hApprox u).2 (hApprox x).1
    exact (not_lt_of_ge (hmin u hu)) hstrict
  refine ⟨hxU, ?_⟩
  intro y hy
  by_contra hnot
  have hyx : q y < q x := lt_of_not_ge hnot
  have hyU : q y ≤ (U : ℤ) := le_trans (le_of_lt hyx) hxU
  have hstrict := protected_order U (q y) (q x) (qApprox y) (qApprox x)
    (hq y) hyU hyx (hApprox y).2 (hApprox x).1
  exact (not_lt_of_ge (hmin y hy)) hstrict

/-- The actual optimizer transport through an invertible correspondence.
The perturbed minimization may itself have relative factor 1 + epsilon. -/
theorem approximate_minimizer_lifts {A B : Type*} [Zero A] [Zero B]
    (e : A ≃ B) (hzero : e 0 = 0)
    (q : A → ℤ) (qApprox : B → ℚ) (U : ℕ)
    (hq : ∀ x, 0 ≤ q x)
    (hApprox : ∀ x,
      (1 - epsilon U) * (q x : ℚ) ≤ qApprox (e x) ∧
      qApprox (e x) ≤ (1 + epsilon U) * (q x : ℚ))
    (u : A) (hu : u ≠ 0) (huU : q u ≤ (U : ℤ))
    (y : B) (hy : y ≠ 0)
    (hmin : ∀ z, z ≠ 0 → qApprox y ≤ (1 + epsilon U) * qApprox z) :
    e.symm y ≠ 0 ∧ q (e.symm y) ≤ (U : ℤ) ∧
      ∀ x, x ≠ 0 → q (e.symm y) ≤ q x := by
  have hnz : ∀ x : A, x ≠ 0 → e x ≠ 0 := by
    intro x hx he
    apply hx
    apply e.injective
    exact he.trans hzero.symm
  have hynz : e.symm y ≠ 0 := by
    intro he
    apply hy
    calc
      y = e (e.symm y) := (e.apply_symm_apply y).symm
      _ = e 0 := congrArg e he
      _ = 0 := hzero
  refine ⟨hynz, ?_⟩
  apply approximate_minimizer_is_global q (fun x => qApprox (e x)) U hq hApprox
    u hu huU (e.symm y) hynz
  intro x hx
  simpa only [e.apply_symm_apply] using hmin (e x) (hnz x hx)

/-- Exact minimization of the approximated energy is a special case. -/
theorem exact_minimizer_lifts {A B : Type*} [Zero A] [Zero B]
    (e : A ≃ B) (hzero : e 0 = 0)
    (q : A → ℤ) (qApprox : B → ℚ) (U : ℕ)
    (hq : ∀ x, 0 ≤ q x)
    (hApprox : ∀ x,
      (1 - epsilon U) * (q x : ℚ) ≤ qApprox (e x) ∧
      qApprox (e x) ≤ (1 + epsilon U) * (q x : ℚ))
    (u : A) (hu : u ≠ 0) (huU : q u ≤ (U : ℤ))
    (y : B) (hy : y ≠ 0)
    (hmin : ∀ z, z ≠ 0 → qApprox y ≤ qApprox z) :
    e.symm y ≠ 0 ∧ q (e.symm y) ≤ (U : ℤ) ∧
      ∀ x, x ≠ 0 → q (e.symm y) ≤ q x := by
  apply approximate_minimizer_lifts e hzero q qApprox U hq hApprox u hu huU y hy
  intro z hz
  have hqz : (0 : ℚ) ≤ (q (e.symm z) : ℚ) := by exact_mod_cast hq (e.symm z)
  have heq := epsilon_le_quarter U
  have he := epsilon_pos U
  have hlo := (hApprox (e.symm z)).1
  simp only [e.apply_symm_apply] at hlo
  have hqApprox : 0 ≤ qApprox z := by nlinarith
  have hscale : qApprox z ≤ (1 + epsilon U) * qApprox z := by
    nlinarith [mul_nonneg (le_of_lt he) hqApprox]
  exact le_trans (hmin z hz) hscale

/-- Positive denominator clearing is explicitly harmless. -/
theorem scaled_exact_minimizer_lifts {A B : Type*} [Zero A] [Zero B]
    (e : A ≃ B) (hzero : e 0 = 0)
    (q : A → ℤ) (qImage : B → ℚ) (scale : ℚ) (hscale : 0 < scale) (U : ℕ)
    (hq : ∀ x, 0 ≤ q x)
    (hApprox : ∀ x,
      scale * ((1 - epsilon U) * (q x : ℚ)) ≤ qImage (e x) ∧
      qImage (e x) ≤ scale * ((1 + epsilon U) * (q x : ℚ)))
    (u : A) (hu : u ≠ 0) (huU : q u ≤ (U : ℤ))
    (y : B) (hy : y ≠ 0)
    (hmin : ∀ z, z ≠ 0 → qImage y ≤ qImage z) :
    e.symm y ≠ 0 ∧ q (e.symm y) ≤ (U : ℤ) ∧
      ∀ x, x ≠ 0 → q (e.symm y) ≤ q x := by
  have hNormalized : ∀ x,
      (1 - epsilon U) * (q x : ℚ) ≤ qImage (e x) / scale ∧
      qImage (e x) / scale ≤ (1 + epsilon U) * (q x : ℚ) := by
    intro x
    constructor
    · apply (le_div_iff₀ hscale).2
      simpa only [mul_comm] using (hApprox x).1
    · apply (div_le_iff₀ hscale).2
      simpa only [mul_comm] using (hApprox x).2
  apply exact_minimizer_lifts e hzero q (fun z => qImage z / scale) U hq
    hNormalized u hu huU y hy
  intro z hz
  exact div_le_div_of_nonneg_right (hmin z hz) (le_of_lt hscale)

/-- A concrete standard-basis vector supplies the required known witness. -/
def coordinateUnit {D : ℕ} (i : Fin D) : Fin D → ℤ :=
  fun j => if j = i then 1 else 0

theorem coordinateUnit_ne_zero {D : ℕ} (i : Fin D) : coordinateUnit i ≠ 0 := by
  intro h
  have hi := congrFun h i
  simp [coordinateUnit] at hi

/-- A basis upper bound suffices; no original minimum appears as input. -/
theorem basis_bound_minimizer_lifts {D : ℕ} {B : Type*} [Zero B]
    (e : (Fin D → ℤ) ≃ B) (hzero : e 0 = 0)
    (q : (Fin D → ℤ) → ℤ) (qApprox : B → ℚ) (U : ℕ)
    (hq : ∀ x, 0 ≤ q x)
    (hApprox : ∀ x,
      (1 - epsilon U) * (q x : ℚ) ≤ qApprox (e x) ∧
      qApprox (e x) ≤ (1 + epsilon U) * (q x : ℚ))
    (i : Fin D) (hiU : q (coordinateUnit i) ≤ (U : ℤ))
    (y : B) (hy : y ≠ 0)
    (hmin : ∀ z, z ≠ 0 → qApprox y ≤ (1 + epsilon U) * qApprox z) :
    e.symm y ≠ 0 ∧ q (e.symm y) ≤ (U : ℤ) ∧
      ∀ x, x ≠ 0 → q (e.symm y) ≤ q x :=
  approximate_minimizer_lifts e hzero q qApprox U hq hApprox
    (coordinateUnit i) (coordinateUnit_ne_zero i) hiU y hy hmin

end Rumor.IntegralEnergyGap

#print axioms Rumor.IntegralEnergyGap.separated_integer_energies
#print axioms Rumor.IntegralEnergyGap.protected_order
#print axioms Rumor.IntegralEnergyGap.approximate_minimizer_is_global
#print axioms Rumor.IntegralEnergyGap.approximate_minimizer_lifts
#print axioms Rumor.IntegralEnergyGap.exact_minimizer_lifts
#print axioms Rumor.IntegralEnergyGap.scaled_exact_minimizer_lifts
#print axioms Rumor.IntegralEnergyGap.basis_bound_minimizer_lifts
