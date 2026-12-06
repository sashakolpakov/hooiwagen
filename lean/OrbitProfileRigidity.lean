import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Normed.Operator.LinearIsometry
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Prod

/-! Scalar-orbit profiles are preserved by intertwining linear isometries.
Different integral profiles have an explicit physical distance separation.
There is no arithmetic prime-counting or algorithmic assertion in this file. -/

namespace Rumor.OrbitProfileRigidity

open scoped InnerProductSpace

variable {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [NormedAddCommGroup F] [InnerProductSpace ℝ F]

def correlation (J : E →ₗᵢ[ℝ] E) (a : ℕ) (x : E) : ℝ := ⟪x, (J ^ a) x⟫_ℝ

/-- Inner-product preservation follows from the actual norm isometry by polarization. -/
theorem linearIsometry_inner (T : E →ₗᵢ[ℝ] F) (x y : E) :
    ⟪T x, T y⟫_ℝ = ⟪x, y⟫_ℝ := by
  rw [real_inner_eq_norm_add_mul_self_sub_norm_mul_self_sub_norm_mul_self_div_two,
    real_inner_eq_norm_add_mul_self_sub_norm_mul_self_sub_norm_mul_self_div_two,
    ← T.map_add, T.norm_map, T.norm_map, T.norm_map]

/-- A single intertwining identity propagates to every nonnegative power. -/
theorem intertwining_powers (J : E →ₗᵢ[ℝ] E) (K : F →ₗᵢ[ℝ] F)
    (T : E →ₗᵢ[ℝ] F) (hinter : ∀ x, T (J x) = K (T x)) (a : ℕ) (x : E) :
    T ((J ^ a) x) = (K ^ a) (T x) := by
  induction a with
  | zero => simp
  | succ a ih =>
      simp only [pow_succ', LinearIsometry.coe_mul, Function.comp_apply]
      rw [hinter, ih]

/-- In particular every scalar-orbit correlation is preserved exactly. -/
theorem correlation_intertwining (J : E →ₗᵢ[ℝ] E) (K : F →ₗᵢ[ℝ] F)
    (T : E →ₗᵢ[ℝ] F) (hinter : ∀ x, T (J x) = K (T x)) (a : ℕ) (x : E) :
    correlation K a (T x) = correlation J a x := by
  unfold correlation
  rw [← intertwining_powers J K T hinter a x]
  exact linearIsometry_inner T _ _

/-- Cauchy--Schwarz controls the physical change in a quadratic correlation. -/
theorem correlation_lipschitz (J : E →ₗᵢ[ℝ] E) (a : ℕ) (x y : E) (R : ℝ)
    (hx : ‖x‖ ≤ R) (hy : ‖y‖ ≤ R) :
    |correlation J a x - correlation J a y| ≤ 2 * R * ‖x - y‖ := by
  let A := J ^ a
  have hdecomp : correlation J a x - correlation J a y =
      ⟪x - y, A x⟫_ℝ + ⟪y, A (x - y)⟫_ℝ := by
    simp only [correlation, A, map_sub, inner_sub_left, inner_sub_right]
    ring
  calc
    _ = |⟪x - y, A x⟫_ℝ + ⟪y, A (x - y)⟫_ℝ| := congrArg abs hdecomp
    _ ≤ |⟪x - y, A x⟫_ℝ| + |⟪y, A (x - y)⟫_ℝ| := abs_add_le _ _
    _ ≤ ‖x - y‖ * ‖A x‖ + ‖y‖ * ‖A (x - y)‖ :=
      add_le_add (abs_real_inner_le_norm _ _) (abs_real_inner_le_norm _ _)
    _ = ‖x - y‖ * ‖x‖ + ‖y‖ * ‖x - y‖ := by rw [A.norm_map, A.norm_map]
    _ ≤ 2 * R * ‖x - y‖ := by
      have hleft := mul_le_mul_of_nonneg_left hx (norm_nonneg (x - y))
      have hright := mul_le_mul_of_nonneg_right hy (norm_nonneg (x - y))
      nlinarith

theorem unequal_integer_gap (m n : ℤ) (hne : m ≠ n) :
    (1 : ℝ) ≤ |(m : ℝ) - (n : ℝ)| := by
  exact_mod_cast (Int.one_le_abs (sub_ne_zero.mpr hne))

/-- Distinct integer correlations are separated in the original physical norm. -/
theorem integral_correlation_separation (J : E →ₗᵢ[ℝ] E) (a : ℕ) (x y : E) (R : ℝ)
    (hx : ‖x‖ ≤ R) (hy : ‖y‖ ≤ R) (m n : ℤ)
    (hm : correlation J a x = (m : ℝ)) (hn : correlation J a y = (n : ℝ))
    (hne : m ≠ n) : (1 : ℝ) ≤ 2 * R * dist x y := by
  have hlip := correlation_lipschitz J a x y R hx hy
  rw [hm, hn] at hlip
  exact (unequal_integer_gap m n hne).trans (by simpa only [dist_eq_norm] using hlip)

/-- The same separation survives any normalized intertwining embedding. -/
theorem intertwining_integral_separation
    (J : E →ₗᵢ[ℝ] E) (K : F →ₗᵢ[ℝ] F) (T : E →ₗᵢ[ℝ] F)
    (hinter : ∀ x, T (J x) = K (T x)) (a : ℕ) (x : E) (y : F) (R : ℝ)
    (hx : ‖x‖ ≤ R) (hy : ‖y‖ ≤ R) (m n : ℤ)
    (hm : correlation J a x = (m : ℝ)) (hn : correlation K a y = (n : ℝ))
    (hne : m ≠ n) : (1 : ℝ) ≤ 2 * R * dist (T x) y := by
  apply integral_correlation_separation K a (T x) y R (by simpa using hx) hy m n
  · exact (correlation_intertwining J K T hinter a x).trans hm
  · exact hn
  · exact hne

/-- It suffices that the two complete integral orbit profiles differ somewhere. -/
theorem unequal_profiles_separation
    (J : E →ₗᵢ[ℝ] E) (K : F →ₗᵢ[ℝ] F) (T : E →ₗᵢ[ℝ] F)
    (hinter : ∀ x, T (J x) = K (T x)) (x : E) (y : F) (R : ℝ)
    (hx : ‖x‖ ≤ R) (hy : ‖y‖ ≤ R) (p q : ℕ → ℤ)
    (hp : ∀ a, correlation J a x = (p a : ℝ))
    (hq : ∀ a, correlation K a y = (q a : ℝ)) (hne : p ≠ q) :
    (1 : ℝ) ≤ 2 * R * dist (T x) y := by
  obtain ⟨a, ha⟩ := Function.ne_iff.mp hne
  exact intertwining_integral_separation J K T hinter a x y R hx hy (p a) (q a)
    (hp a) (hq a) ha

section FiniteRegisters

variable {C G : Type*} [Fintype C] [Fintype G] [AddCommGroup G]

/-- A signed cyclic-register correlation, allowing any real sign weights. -/
def signedRegisterCorrelation (sign : G → C → G → ℝ) (y : C → G → ℝ) (a : G) : ℝ :=
  ∑ c, ∑ i, sign a c i * y c i * y c (i + a)

noncomputable def registerSupport (y : C → G → ℝ) : Finset (C × G) := by
  classical
  exact Finset.univ.filter fun p => y p.1 p.2 ≠ 0

noncomputable def nonzeroLags (profile : G → ℝ) : Finset G := by
  classical
  exact Finset.univ.filter fun a => profile a ≠ 0

/-- A nonzero sum has an actual occupied same-cycle pair at the indicated lag. -/
theorem nonzero_correlation_occupied_pair (sign : G → C → G → ℝ) (y : C → G → ℝ)
    (a : G) (ha : signedRegisterCorrelation sign y a ≠ 0) :
    ∃ c i, y c i ≠ 0 ∧ y c (i + a) ≠ 0 := by
  unfold signedRegisterCorrelation at ha
  obtain ⟨c, _, hc⟩ := Finset.exists_ne_zero_of_sum_ne_zero ha
  obtain ⟨i, _, hi⟩ := Finset.exists_ne_zero_of_sum_ne_zero hc
  obtain ⟨hleft, hright⟩ := mul_ne_zero_iff.mp hi
  exact ⟨c, i, (mul_ne_zero_iff.mp hleft).2, hright⟩

/-- All nonzero lags come from ordered pairs of distinct occupied registers,
apart from the possible zero lag. -/
theorem nonzero_lag_card_bound (sign : G → C → G → ℝ) (y : C → G → ℝ) :
    (nonzeroLags (signedRegisterCorrelation sign y)).card ≤
      1 + (registerSupport y).card * ((registerSupport y).card - 1) := by
  classical
  let S := registerSupport y
  let lag : (C × G) × (C × G) → G := fun p => p.2.2 - p.1.2
  have hcover : nonzeroLags (signedRegisterCorrelation sign y) ⊆
      insert 0 (S.offDiag.image lag) := by
    intro a ha
    by_cases hazero : a = 0
    · rw [hazero]
      exact Finset.mem_insert_self _ _
    · have hcorr : signedRegisterCorrelation sign y a ≠ 0 :=
        (Finset.mem_filter.mp ha).2
      obtain ⟨c, i, hi, hia⟩ := nonzero_correlation_occupied_pair sign y a hcorr
      have hfirst : (c, i) ∈ S := by simp [S, registerSupport, hi]
      have hsecond : (c, i + a) ∈ S := by simp [S, registerSupport, hia]
      have hdistinct : (c, i) ≠ (c, i + a) := by
        intro heq
        have h := congrArg Prod.snd heq
        have h' : i + a = i + 0 := by simpa using h.symm
        exact hazero (add_left_cancel h')
      apply Finset.mem_insert_of_mem
      exact Finset.mem_image.mpr ⟨((c, i), (c, i + a)),
        Finset.mem_offDiag.mpr ⟨hfirst, hsecond, hdistinct⟩, by simp [lag, add_comm]⟩
  calc
    _ ≤ (insert 0 (S.offDiag.image lag)).card := Finset.card_le_card hcover
    _ ≤ (S.offDiag.image lag).card + 1 := Finset.card_insert_le _ _
    _ ≤ S.offDiag.card + 1 := Nat.add_le_add_right (Finset.card_image_le) 1
    _ = _ := by simp only [Finset.offDiag_card, Nat.mul_sub_one, Nat.add_comm, S]

def tensorRegisterCoefficient (y : C → G → ℝ) (k : ℕ) (p : Fin k → C × G) : ℝ :=
  ∏ j, y (p j).1 (p j).2

def diagonalRegisterShift (a : G) {k : ℕ} (p : Fin k → C × G) : Fin k → C × G :=
  fun j => ((p j).1, (p j).2 + a)

/-- The actual correlation sum of a pure tensor under the diagonal shift. -/
def tensorDiagonalCorrelation (sign : G → C → G → ℝ) (y : C → G → ℝ)
    (k : ℕ) (a : G) : ℝ :=
  ∑ p : Fin k → C × G, (∏ j, sign a (p j).1 (p j).2) *
    tensorRegisterCoefficient y k p *
      tensorRegisterCoefficient y k (diagonalRegisterShift a p)

/-- Finite distributivity proves that diagonal tensor correlation is the power. -/
theorem tensor_diagonal_correlation_eq_power (sign : G → C → G → ℝ)
    (y : C → G → ℝ) (k : ℕ) (a : G) :
    tensorDiagonalCorrelation sign y k a = (signedRegisterCorrelation sign y a) ^ k := by
  classical
  have hs : (∑ p : C × G, sign a p.1 p.2 * y p.1 p.2 * y p.1 (p.2 + a)) =
      signedRegisterCorrelation sign y a := by
    rw [Fintype.sum_prod_type]
    rfl
  rw [← hs, Fintype.sum_pow]
  simp only [tensorDiagonalCorrelation, tensorRegisterCoefficient, diagonalRegisterShift,
    Finset.prod_mul_distrib]

theorem tensor_diagonal_nonzero_iff (sign : G → C → G → ℝ) (y : C → G → ℝ)
    (k : ℕ) (hk : 0 < k) (a : G) :
    tensorDiagonalCorrelation sign y k a ≠ 0 ↔ signedRegisterCorrelation sign y a ≠ 0 := by
  rw [tensor_diagonal_correlation_eq_power]
  constructor
  · intro hpow hzero
    rw [hzero, zero_pow (Nat.ne_of_gt hk)] at hpow
    exact hpow rfl
  · exact pow_ne_zero k

/-- Tensor powers preserve the set of nonzero diagonal lags, so its bound
depends on the original support, rather than its exponential tensor support. -/
theorem tensor_nonzero_lag_card_bound (sign : G → C → G → ℝ) (y : C → G → ℝ)
    (k : ℕ) (hk : 0 < k) :
    (nonzeroLags (tensorDiagonalCorrelation sign y k)).card ≤
      1 + (registerSupport y).card * ((registerSupport y).card - 1) := by
  have heq : nonzeroLags (tensorDiagonalCorrelation sign y k) =
      nonzeroLags (signedRegisterCorrelation sign y) := by
    ext a
    simp only [nonzeroLags, Finset.mem_filter, Finset.mem_univ, true_and,
      tensor_diagonal_nonzero_iff sign y k hk]
  rw [heq]
  exact nonzero_lag_card_bound sign y

end FiniteRegisters

#print axioms intertwining_powers
#print axioms correlation_intertwining
#print axioms correlation_lipschitz
#print axioms integral_correlation_separation
#print axioms intertwining_integral_separation
#print axioms unequal_profiles_separation
#print axioms nonzero_correlation_occupied_pair
#print axioms nonzero_lag_card_bound
#print axioms tensor_diagonal_correlation_eq_power
#print axioms tensor_diagonal_nonzero_iff
#print axioms tensor_nonzero_lag_card_bound

end Rumor.OrbitProfileRigidity
