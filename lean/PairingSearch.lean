import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Dimension-free squared-distance decrease for integer-pairing search.
These are geometric update and finite-depth theorems; no Sanders theorem,
unknown-target oracle, or search-success assumption is included. -/

namespace Rumor.PairingSearch

open scoped InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The exact potential identity for an arbitrary signed real step. -/
theorem pairing_update_energy_identity (x h v : E) (step : ℝ) :
    ‖x - (h + step • v)‖ ^ 2 = ‖x - h‖ ^ 2 -
      2 * step * ⟪x - h, v⟫_ℝ + step ^ 2 * ‖v‖ ^ 2 := by
  rw [sub_add_eq_sub_sub, norm_sub_sq_real, inner_smul_right, norm_smul,
    Real.norm_eq_abs, mul_pow, sq_abs]
  ring

/-- One violated pairing corrects the squared-distance potential by a
fixed amount independent of the ambient dimension. -/
theorem positive_pairing_update_decrease (x h v : E) (T : ℝ) (hT : 0 < T)
    (hv : ‖v‖ ≤ T) (herr : (1 : ℝ) / 2 ≤ ⟪x - h, v⟫_ℝ) :
    ‖x - (h + (1 / (2 * T ^ 2)) • v)‖ ^ 2 + 1 / (4 * T ^ 2) ≤ ‖x - h‖ ^ 2 := by
  have hTne : T ≠ 0 := ne_of_gt hT
  have hT2 : 0 < T ^ 2 := sq_pos_of_pos hT
  have hv2 : ‖v‖ ^ 2 ≤ T ^ 2 := by nlinarith [norm_nonneg v]
  have hformula : ‖x - (h + (1 / (2 * T ^ 2)) • v)‖ ^ 2 =
      ‖x - h‖ ^ 2 + (‖v‖ ^ 2 - 4 * T ^ 2 * ⟪x - h, v⟫_ℝ) / (4 * (T ^ 2) ^ 2) := by
    rw [pairing_update_energy_identity]
    field_simp
    ring
  have hproduct := mul_le_mul_of_nonneg_left herr (show 0 ≤ 4 * T ^ 2 by positivity)
  have hnum : ‖v‖ ^ 2 - 4 * T ^ 2 * ⟪x - h, v⟫_ℝ ≤ -(T ^ 2) := by nlinarith
  have hcorrection : (‖v‖ ^ 2 - 4 * T ^ 2 * ⟪x - h, v⟫_ℝ) / (4 * (T ^ 2) ^ 2) ≤
      -(1 / (4 * T ^ 2)) := by
    calc
      _ ≤ -(T ^ 2) / (4 * (T ^ 2) ^ 2) :=
        div_le_div_of_nonneg_right hnum (by positivity)
      _ = _ := by field_simp
  rw [hformula]
  linarith

theorem signed_pairing_update_decrease (x h v : E) (T sign : ℝ) (hT : 0 < T)
    (hv : ‖v‖ ≤ T) (hsign : sign = 1 ∨ sign = -1)
    (herr : (1 : ℝ) / 2 ≤ sign * (⟪x, v⟫_ℝ - ⟪h, v⟫_ℝ)) :
    ‖x - (h + (sign / (2 * T ^ 2)) • v)‖ ^ 2 + 1 / (4 * T ^ 2) ≤ ‖x - h‖ ^ 2 := by
  rcases hsign with rfl | rfl
  · apply positive_pairing_update_decrease x h v T hT hv
    simpa only [one_mul, inner_sub_left] using herr
  · have hneg : (1 : ℝ) / 2 ≤ ⟪x - h, -v⟫_ℝ := by
      simpa only [inner_neg_right, inner_sub_left, neg_one_mul] using herr
    have hd := positive_pairing_update_decrease x h (-v) T hT (by simpa using hv) hneg
    simpa only [neg_div, neg_smul, smul_neg] using hd

/-- Either sign choice contains a decreasing update whenever the absolute
true-minus-predicted pairing error is at least one half. -/
theorem exists_signed_pairing_update (x h v : E) (T : ℝ) (hT : 0 < T)
    (hv : ‖v‖ ≤ T) (herr : (1 : ℝ) / 2 ≤ |⟪x, v⟫_ℝ - ⟪h, v⟫_ℝ|) :
    ∃ sign : ℝ, (sign = 1 ∨ sign = -1) ∧
      ‖x - (h + (sign / (2 * T ^ 2)) • v)‖ ^ 2 + 1 / (4 * T ^ 2) ≤ ‖x - h‖ ^ 2 := by
  rcases le_abs.mp herr with hpos | hneg
  · exact ⟨1, Or.inl rfl, signed_pairing_update_decrease x h v T 1 hT hv
      (Or.inl rfl) (by simpa using hpos)⟩
  · exact ⟨-1, Or.inr rfl, signed_pairing_update_decrease x h v T (-1) hT hv
      (Or.inr rfl) (by simpa using hneg)⟩

/-- A finite potential telescope; only the displayed prefix needs to decrease. -/
theorem finite_potential_drop (potential : ℕ → ℝ) (drop : ℝ) (N : ℕ)
    (hstep : ∀ i < N, potential (i + 1) + drop ≤ potential i) :
    potential N + (N : ℝ) * drop ≤ potential 0 := by
  have hprefix : ∀ n, n ≤ N → potential n + (n : ℝ) * drop ≤ potential 0 := by
    intro n
    induction n with
    | zero => intro _; simp
    | succ n ih =>
        intro hn
        have hp := ih ((Nat.le_succ n).trans hn)
        have hs := hstep n ((Nat.lt_succ_self n).trans_le hn)
        simp only [Nat.cast_add, Nat.cast_one]
        linarith
  exact hprefix N le_rfl

omit [InnerProductSpace ℝ E] in
/-- Starting at zero, at most `4 * B * T^2` accepted corrections are possible. -/
theorem pairing_update_depth_bound (x : E) (h : ℕ → E) (T B : ℝ) (N : ℕ)
    (hT : 0 < T) (hzero : h 0 = 0) (hx : ‖x‖ ^ 2 ≤ B)
    (hstep : ∀ i < N, ‖x - h (i + 1)‖ ^ 2 + 1 / (4 * T ^ 2) ≤ ‖x - h i‖ ^ 2) :
    (N : ℝ) ≤ 4 * B * T ^ 2 := by
  have htel := finite_potential_drop (fun i => ‖x - h i‖ ^ 2) (1 / (4 * T ^ 2)) N hstep
  rw [hzero, sub_zero] at htel
  have hn : (N : ℝ) / (4 * T ^ 2) ≤ B := by
    rw [div_eq_mul_inv]
    simp only [one_div] at htel
    nlinarith [sq_nonneg ‖x - h N‖]
  have hden : 0 < 4 * T ^ 2 := by positivity
  have hbound := (div_le_iff₀ hden).mp hn
  nlinarith

/-- The same bound for an actual sequence of signed pairing corrections. -/
theorem signed_pairing_trajectory_depth
    (x : E) (h v : ℕ → E) (sign : ℕ → ℝ) (T B : ℝ) (N : ℕ)
    (hT : 0 < T) (hzero : h 0 = 0) (hx : ‖x‖ ^ 2 ≤ B)
    (hv : ∀ i < N, ‖v i‖ ≤ T) (hsign : ∀ i < N, sign i = 1 ∨ sign i = -1)
    (herr : ∀ i < N, (1 : ℝ) / 2 ≤ sign i * (⟪x, v i⟫_ℝ - ⟪h i, v i⟫_ℝ))
    (hupdate : ∀ i < N, h (i + 1) = h i + (sign i / (2 * T ^ 2)) • v i) :
    (N : ℝ) ≤ 4 * B * T ^ 2 := by
  apply pairing_update_depth_bound x h T B N hT hzero hx
  intro i hi
  rw [hupdate i hi]
  exact signed_pairing_update_decrease x (h i) (v i) T (sign i) hT (hv i hi) (hsign i hi) (herr i hi)

#print axioms pairing_update_energy_identity
#print axioms positive_pairing_update_decrease
#print axioms signed_pairing_update_decrease
#print axioms exists_signed_pairing_update
#print axioms finite_potential_drop
#print axioms pairing_update_depth_bound
#print axioms signed_pairing_trajectory_depth

end Rumor.PairingSearch
