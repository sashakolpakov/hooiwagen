import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.LinearAlgebra.Span.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
Arithmetic and witness descent for the binary-form route.

The equal-weight AM--GM inequality below is proved for the actual dyadic
number of embeddings, using only two-variable AM--GM. Local evaluation
bounds therefore imply the strict integral-norm vanishing gate.

The final results descend to intersections of an additive parent lattice
with supplied field lines. They retain the original energy and nonzero
witness. Construction of the Bombieri form, its local Cauchy--Schwarz
estimate, integrality of its evaluation, factorization into a covering list
of field lines, determinant estimates, and running times are NOT asserted
here. The hypotheses name these interfaces explicitly.
-/

namespace Rumor.BinaryFormDescent

open scoped BigOperators

section DyadicAMGM

private theorem amgm_double (n : ℕ) (hn : 0 < n)
    (ih : ∀ z : Fin n → ℝ, (∀ i, 0 ≤ z i) →
      (∏ i, z i) ≤ ((∑ i, z i) / n) ^ n)
    (z : Fin (n + n) → ℝ) (hz : ∀ i, 0 ≤ z i) :
    (∏ i, z i) ≤ ((∑ i, z i) / (n + n : ℕ)) ^ (n + n) := by
  let l : Fin n → ℝ := fun i => z (Fin.castAdd n i)
  let r : Fin n → ℝ := fun i => z (Fin.natAdd n i)
  let a : ℝ := (∑ i, l i) / n
  let b : ℝ := (∑ i, r i) / n
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  have hl : ∀ i, 0 ≤ l i := fun i => hz _
  have hr : ∀ i, 0 ≤ r i := fun i => hz _
  have ha : 0 ≤ a := div_nonneg (Finset.sum_nonneg (fun i _ => hl i)) hnr.le
  have hb : 0 ≤ b := div_nonneg (Finset.sum_nonneg (fun i _ => hr i)) hnr.le
  have hab : a * b ≤ ((a + b) / 2) ^ 2 := by nlinarith [sq_nonneg (a - b)]
  have hmean : (a + b) / 2 = ((∑ i, l i) + ∑ i, r i) / (n + n : ℕ) := by
    dsimp [a, b]
    push_cast
    field_simp
    ring
  rw [Fin.prod_univ_add, Fin.sum_univ_add]
  change (∏ i, l i) * (∏ i, r i) ≤ _
  calc
    (∏ i, l i) * (∏ i, r i) ≤ a ^ n * b ^ n :=
      mul_le_mul (ih l hl) (ih r hr)
        (Finset.prod_nonneg (fun i _ => hr i)) (pow_nonneg ha n)
    _ = (a * b) ^ n := (mul_pow a b n).symm
    _ ≤ (((a + b) / 2) ^ 2) ^ n := pow_le_pow_left₀ (mul_nonneg ha hb) hab n
    _ = ((a + b) / 2) ^ (n + n) := by rw [← pow_mul, two_mul]
    _ = _ := by rw [hmean]

/-- Equal-weight AM--GM for any power-of-two number of nonnegative reals. -/
theorem dyadic_amgm (k : ℕ) (z : Fin (2 ^ k) → ℝ) (hz : ∀ i, 0 ≤ z i) :
    (∏ i, z i) ≤ ((∑ i, z i) / (2 ^ k : ℕ)) ^ (2 ^ k) := by
  induction k with
  | zero => simp
  | succ k ih =>
      have hpow : 2 ^ (k + 1) = 2 ^ k + 2 ^ k := by rw [pow_succ, Nat.mul_two]
      have hstep := amgm_double (2 ^ k) (pow_pos (by norm_num) k) ih
      revert z
      rw [hpow]
      exact hstep

end DyadicAMGM

section Evaluation

/-- Multiplication of local squared evaluation estimates; no analytic
evaluation or number-field norm theorem is hidden in this statement. -/
theorem product_evaluation_bound {ι : Type*} (s : Finset ι)
    (e p x : ι → ℝ) (d : ℕ)
    (he : ∀ i ∈ s, 0 ≤ e i)
    (heval : ∀ i ∈ s, e i ≤ p i * x i ^ d) :
    (∏ i ∈ s, e i) ≤ (∏ i ∈ s, p i) * (∏ i ∈ s, x i) ^ d := by
  calc
    (∏ i ∈ s, e i) ≤ ∏ i ∈ s, p i * x i ^ d :=
      Finset.prod_le_prod₀ he heval
    _ = (∏ i ∈ s, p i) * (∏ i ∈ s, x i) ^ d := by
      rw [Finset.prod_mul_distrib, Finset.prod_pow]

/-- AM--GM turns local squared evaluation bounds into the global
Bombieri-style mean bound at the dyadic embedding count. -/
theorem dyadic_evaluation_bound (k d : ℕ)
    (e p x : Fin (2 ^ k) → ℝ)
    (he : ∀ i, 0 ≤ e i) (hp : ∀ i, 0 ≤ p i) (hx : ∀ i, 0 ≤ x i)
    (heval : ∀ i, e i ≤ p i * x i ^ d) :
    (∏ i, e i) ≤
      (((∑ i, p i) / (2 ^ k : ℕ)) *
        ((∑ i, x i) / (2 ^ k : ℕ)) ^ d) ^ (2 ^ k) := by
  let a : ℝ := (∑ i, p i) / (2 ^ k : ℕ)
  let b : ℝ := (∑ i, x i) / (2 ^ k : ℕ)
  have ha : 0 ≤ a := div_nonneg (Finset.sum_nonneg (fun i _ => hp i))
    (Nat.cast_nonneg _)
  have hb : 0 ≤ b := div_nonneg (Finset.sum_nonneg (fun i _ => hx i))
    (Nat.cast_nonneg _)
  have hprod := product_evaluation_bound Finset.univ e p x d
    (fun i _ => he i) (fun i _ => heval i)
  have hxpow : (∏ i, x i) ^ d ≤ (b ^ (2 ^ k)) ^ d :=
    pow_le_pow_left₀ (Finset.prod_nonneg (fun i _ => hx i)) (dyadic_amgm k x hx) d
  calc
    (∏ i, e i) ≤ (∏ i, p i) * (∏ i, x i) ^ d := hprod
    _ ≤ a ^ (2 ^ k) * (b ^ (2 ^ k)) ^ d :=
      mul_le_mul (dyadic_amgm k p hp) hxpow
        (pow_nonneg (Finset.prod_nonneg (fun i _ => hx i)) d)
        (pow_nonneg ha _)
    _ = (a * b ^ d) ^ (2 ^ k) := by
      rw [mul_pow, ← pow_mul, ← pow_mul, Nat.mul_comm (2 ^ k) d]

/-- The strict arithmetic gate. In the application `integralNorm` is the
square of the absolute field norm of the integral evaluation. -/
theorem integral_norm_gate {A : Type*} [Zero A]
    (integralNorm : A → ℝ) (z : A) (m d : ℕ) (hm : m ≠ 0)
    (P Q B : ℝ) (hP : 0 ≤ P) (hQ : 0 ≤ Q) (hQB : Q ≤ B)
    (hLower : z ≠ 0 → 1 ≤ integralNorm z)
    (hUpper : integralNorm z ≤ (P * Q ^ d) ^ m)
    (hGate : B ^ d * P < 1) : z = 0 := by
  by_contra hz
  have hBQ : Q ^ d ≤ B ^ d := pow_le_pow_left₀ hQ hQB d
  have hPQ : P * Q ^ d < 1 := by nlinarith [mul_le_mul_of_nonneg_left hBQ hP]
  have hpow : (P * Q ^ d) ^ m < 1 :=
    pow_lt_one₀ (mul_nonneg hP (pow_nonneg hQ d)) hPQ hm
  linarith [hLower hz]

/-- Complete vanishing certificate from local evaluations, means, and the
nonzero integral-norm lower bound. -/
theorem dyadic_integral_vanishing {A : Type*} [Zero A]
    (k d : ℕ) (z : A) (integralNorm : A → ℝ)
    (e p x : Fin (2 ^ k) → ℝ) (P Q B : ℝ)
    (he : ∀ i, 0 ≤ e i) (hp : ∀ i, 0 ≤ p i) (hx : ∀ i, 0 ≤ x i)
    (heval : ∀ i, e i ≤ p i * x i ^ d)
    (hNorm : integralNorm z ≤ ∏ i, e i)
    (hLower : z ≠ 0 → 1 ≤ integralNorm z)
    (hP : (∑ i, p i) / (2 ^ k : ℕ) = P)
    (hQ : (∑ i, x i) / (2 ^ k : ℕ) = Q)
    (hQB : Q ≤ B) (hGate : B ^ d * P < 1) : z = 0 := by
  have hpn : 0 ≤ P := by
    rw [← hP]
    exact div_nonneg (Finset.sum_nonneg (fun i _ => hp i)) (Nat.cast_nonneg _)
  have hqn : 0 ≤ Q := by
    rw [← hQ]
    exact div_nonneg (Finset.sum_nonneg (fun i _ => hx i)) (Nat.cast_nonneg _)
  apply integral_norm_gate integralNorm z (2 ^ k) d (pow_ne_zero k (by norm_num))
    P Q B hpn hqn hQB hLower ?_ hGate
  have hb := dyadic_evaluation_bound k d e p x he hp hx heval
  rw [hP, hQ] at hb
  exact hNorm.trans hb

end Evaluation

section ProjectiveDescent

variable {F E A ι : Type*} [Field F] [AddCommGroup E] [Module F E] [Zero A]

/-- A zero binary determinant gives an actual scalar multiple, including
the projective point at infinity. -/
theorem binary_mem_line_of_det_zero (v x : F × F) (hv : v ≠ 0)
    (hdet : v.1 * x.2 - v.2 * x.1 = 0) :
    x ∈ Submodule.span F ({v} : Set (F × F)) := by
  apply Submodule.mem_span_singleton.mpr
  have hd : v.1 * x.2 = v.2 * x.1 := sub_eq_zero.mp hdet
  by_cases h1 : v.1 = 0
  · have h2 : v.2 ≠ 0 := by
      intro h2
      apply hv
      exact Prod.ext h1 h2
    have hx1 : x.1 = 0 := by
      have hz : v.2 * x.1 = 0 := by rw [← hd, h1, zero_mul]
      exact (mul_eq_zero.mp hz).resolve_left h2
    refine ⟨x.2 / v.2, Prod.ext ?_ ?_⟩
    · simp [h1, hx1]
    · exact div_mul_cancel₀ x.2 h2
  · have hc : (x.1 / v.1) * v.1 = x.1 := div_mul_cancel₀ x.1 h1
    refine ⟨x.1 / v.1, Prod.ext hc ?_⟩
    change (x.1 / v.1) * v.2 = x.2
    apply mul_left_cancel₀ h1
    calc
      v.1 * ((x.1 / v.1) * v.2) = ((x.1 / v.1) * v.1) * v.2 := by ring
      _ = x.1 * v.2 := by rw [hc]
      _ = v.1 * x.2 := by rw [hd]; ring

/-- A checked factorization, with a remainder nonvanishing away from zero,
constructs the projective line cover used by the descent. No assumption
that every polynomial factor is linear is needed. -/
theorem cover_of_binary_factorization (s : Finset ι) (v : ι → F × F)
    (eval rem : (F × F) → F)
    (hv : ∀ i ∈ s, v i ≠ 0)
    (hfac : ∀ x, eval x = rem x *
      ∏ i ∈ s, ((v i).1 * x.2 - (v i).2 * x.1))
    (hrem : ∀ x, x ≠ 0 → rem x ≠ 0)
    (x : F × F) (hx : x ≠ 0) (heval : eval x = 0) :
    ∃ i ∈ s, x ∈ Submodule.span F ({v i} : Set (F × F)) := by
  classical
  rw [hfac] at heval
  have hp : (∏ i ∈ s, ((v i).1 * x.2 - (v i).2 * x.1)) = 0 :=
    (mul_eq_zero.mp heval).resolve_left (hrem x hx)
  obtain ⟨i, hi, hdet⟩ := Finset.prod_eq_zero_iff.mp hp
  exact ⟨i, hi, binary_mem_line_of_det_zero (v i) x (hv i hi) hdet⟩

/-- The actual child lattice is an intersection, not the whole field line. -/
def lineChild (L : AddSubgroup E) (v : E) : AddSubgroup E :=
  L ⊓ (Submodule.span F ({v} : Set E)).toAddSubgroup

theorem mem_lineChild (L : AddSubgroup E) (v x : E) :
    x ∈ lineChild (F := F) L v ↔ x ∈ L ∧ ∃ c : F, c • v = x := by
  change (x ∈ L ∧ x ∈ Submodule.span F ({v} : Set E)) ↔ _
  rw [Submodule.mem_span_singleton]

/-- Any vanishing cover by field lines gives exact bounded-decision
descent, with the original nonzero vector and original energy. -/
theorem bounded_decision_iff_lines (L : AddSubgroup E) (v : ι → E)
    (eval : E → A) (q : E → ℝ) (B : ℝ)
    (hVan : ∀ x ∈ L, x ≠ 0 → q x ≤ B → eval x = 0)
    (hCover : ∀ x ∈ L, x ≠ 0 → eval x = 0 →
      ∃ i, x ∈ Submodule.span F ({v i} : Set E)) :
    (∃ x ∈ L, x ≠ 0 ∧ q x ≤ B) ↔
      ∃ i, ∃ x ∈ lineChild (F := F) L (v i), x ≠ 0 ∧ q x ≤ B := by
  constructor
  · rintro ⟨x, hx, hne, hq⟩
    obtain ⟨i, hi⟩ := hCover x hx hne (hVan x hx hne hq)
    exact ⟨i, x, ⟨hx, hi⟩, hne, hq⟩
  · rintro ⟨i, x, hx, hne, hq⟩
    exact ⟨x, hx.1, hne, hq⟩

/-- It suffices to compare a returned witness against all child points
below its own energy. No global-minimum existence oracle is assumed. -/
theorem globally_shortest_of_child_comparison
    (L : AddSubgroup E) (v : ι → E) (eval : E → A) (q : E → ℝ)
    (w : E) (hw : w ∈ L) (hwne : w ≠ 0)
    (hVan : ∀ x ∈ L, x ≠ 0 → q x ≤ q w → eval x = 0)
    (hCover : ∀ x ∈ L, x ≠ 0 → eval x = 0 →
      ∃ i, x ∈ Submodule.span F ({v i} : Set E))
    (hLeast : ∀ i, ∀ x ∈ lineChild (F := F) L (v i), x ≠ 0 → q w ≤ q x) :
    w ∈ L ∧ w ≠ 0 ∧ ∀ x ∈ L, x ≠ 0 → q w ≤ q x := by
  refine ⟨hw, hwne, ?_⟩
  intro x hx hne
  by_cases hq : q x ≤ q w
  · obtain ⟨i, hi⟩ := hCover x hx hne (hVan x hx hne hq)
    exact hLeast i x ⟨hx, hi⟩ hne
  · exact le_of_lt (lt_of_not_ge hq)

end ProjectiveDescent

end Rumor.BinaryFormDescent
