import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
Finite-product kernel for encoding an integral trace threshold by a shifted
field norm. In the application the a_i are the positive embeddings of
sigma_v, and their sum is n*q(v).

The number-field embeddings, graph modules, and an optimizer for their
determinants are not defined here. In particular this is not an SVP solver.
-/

namespace Rumor.TraceNormLift

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι : Type*}

theorem reciprocal_product_bound (s : Finset ι) (x : ι → F)
    (hx : ∀ i ∈ s, 0 ≤ x i) :
    (∏ i ∈ s, (1 + x i)) * (1 - ∑ i ∈ s, x i) ≤ 1 := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
      have has : 0 ≤ x a := hx a (Finset.mem_insert_self _ _)
      have hxs : ∀ i ∈ s, 0 ≤ x i := fun i hi => hx i (Finset.mem_insert_of_mem hi)
      have hs : (0 : F) ≤ ∑ i ∈ s, x i := Finset.sum_nonneg hxs
      have hp : (0 : F) ≤ ∏ i ∈ s, (1 + x i) :=
        Finset.prod_nonneg (fun i hi => by linarith [hxs i hi])
      have hpoint : (1 + x a) * (1 - (x a + ∑ i ∈ s, x i)) ≤
          1 - ∑ i ∈ s, x i := by
        nlinarith [sq_nonneg (x a), mul_nonneg has hs]
      simp only [Finset.prod_insert ha, Finset.sum_insert ha]
      calc
        ((1 + x a) * ∏ i ∈ s, (1 + x i)) *
            (1 - (x a + ∑ i ∈ s, x i)) =
          (∏ i ∈ s, (1 + x i)) * ((1 + x a) *
            (1 - (x a + ∑ i ∈ s, x i))) := by ring
        _ ≤ (∏ i ∈ s, (1 + x i)) * (1 - ∑ i ∈ s, x i) :=
          mul_le_mul_of_nonneg_left hpoint hp
        _ ≤ 1 := ih hxs

theorem linear_product_lower (s : Finset ι) (x : ι → F)
    (hx : ∀ i ∈ s, 0 ≤ x i) :
    1 + ∑ i ∈ s, x i ≤ ∏ i ∈ s, (1 + x i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
      have has : 0 ≤ x a := hx a (Finset.mem_insert_self _ _)
      have hxs : ∀ i ∈ s, 0 ≤ x i := fun i hi => hx i (Finset.mem_insert_of_mem hi)
      have hs : (0 : F) ≤ ∑ i ∈ s, x i := Finset.sum_nonneg hxs
      have hstep := mul_le_mul_of_nonneg_left (ih hxs) (by linarith : (0 : F) ≤ 1 + x a)
      simp only [Finset.prod_insert ha, Finset.sum_insert ha]
      nlinarith [mul_nonneg has hs]

theorem normalized_shift_upper (s : Finset ι) (a : ι → F) (τ : F)
    (ha : ∀ i ∈ s, 0 ≤ a i)
    (hτ : (∑ i ∈ s, a i) ^ 2 + (∑ i ∈ s, a i) < τ) :
    (∏ i ∈ s, (1 + a i / τ)) < 1 + ((∑ i ∈ s, a i) + 1) / τ := by
  let A := ∑ i ∈ s, a i
  have hA : 0 ≤ A := Finset.sum_nonneg ha
  have hτ0 : 0 < τ := by dsimp [A] at hA; nlinarith [sq_nonneg (∑ i ∈ s, a i)]
  have hAτ : A < τ := by dsimp [A]; nlinarith [sq_nonneg (∑ i ∈ s, a i)]
  have hden : 0 < 1 - A / τ := sub_pos.mpr ((div_lt_one₀ hτ0).mpr hAτ)
  have hbase := reciprocal_product_bound s (fun i => a i / τ)
    (fun i hi => div_nonneg (ha i hi) (le_of_lt hτ0))
  have hsum : (∑ i ∈ s, a i / τ) = A / τ := by
    simp only [A, div_eq_mul_inv, Finset.sum_mul]
  rw [hsum] at hbase
  have hid : (1 + (A + 1) / τ) * (1 - A / τ) - 1 =
      (τ - A ^ 2 - A) / τ ^ 2 := by
    have hn : τ ≠ 0 := ne_of_gt hτ0
    field_simp
    ring
  have hnum : 0 < τ - A ^ 2 - A := by dsimp [A]; linarith
  have hpositive := div_pos hnum (sq_pos_of_pos hτ0)
  have hupper : 1 < (1 + (A + 1) / τ) * (1 - A / τ) := by
    rw [← hid] at hpositive
    linarith
  exact (mul_lt_mul_iff_left₀ hden).mp (lt_of_le_of_lt hbase hupper)

theorem offset_sufficient (A S : F) (hA : 0 ≤ A) (hS : 1 ≤ S) (hAS : A ≤ S) :
    A ^ 2 + A < 4 * S ^ 2 := by
  have hS0 : 0 ≤ S := by linarith
  have hsq : A ^ 2 ≤ S ^ 2 := (sq_le_sq₀ hA hS0).mpr hAS
  nlinarith [sq_nonneg (S - 1)]

theorem trace_threshold (s : Finset ι) (a : ι → F) (B m : ℕ)
    (hs : 0 < s.card) (hB : 0 < B) (ha : ∀ i ∈ s, 0 ≤ a i)
    (htrace : (∑ i ∈ s, a i) = (s.card : F) * m) :
    let S : F := (s.card : F) * B
    let τ : F := 4 * S ^ 2
    (∏ i ∈ s, (1 + a i / τ)) < 1 + (S + 1) / τ ↔ m ≤ B := by
  dsimp only
  let S : F := (s.card : F) * B
  let τ : F := 4 * S ^ 2
  let A : F := ∑ i ∈ s, a i
  have hS : 1 ≤ S := by
    dsimp [S]
    have hnat : 1 ≤ s.card * B := Nat.succ_le_iff.mpr (Nat.mul_pos hs hB)
    exact_mod_cast hnat
  have hτ : 0 < τ := by dsimp [τ]; nlinarith
  have hA : 0 ≤ A := Finset.sum_nonneg ha
  have hsum : (∑ i ∈ s, a i / τ) = A / τ := by
    simp only [A, div_eq_mul_inv, Finset.sum_mul]
  by_cases hm : m ≤ B
  · have hAS : A ≤ S := by
      dsimp [A, S]
      rw [htrace]
      exact mul_le_mul_of_nonneg_left (by exact_mod_cast hm) (Nat.cast_nonneg _)
    have hu := normalized_shift_upper s a τ ha (offset_sufficient A S hA hS hAS)
    have hq : 1 + (A + 1) / τ ≤ 1 + (S + 1) / τ :=
      add_le_add le_rfl (div_le_div_of_nonneg_right (by linarith) (le_of_lt hτ))
    exact iff_of_true (lt_of_lt_of_le hu hq) hm
  · have hgap : B + 1 ≤ m := by omega
    have hn : (1 : F) ≤ s.card := by exact_mod_cast hs
    have hg : (B : F) + 1 ≤ m := by exact_mod_cast hgap
    have hmul := mul_le_mul_of_nonneg_left hg (Nat.cast_nonneg s.card : (0 : F) ≤ s.card)
    have hSA : S + 1 ≤ A := by dsimp [A, S]; rw [htrace]; nlinarith
    have hl := linear_product_lower s (fun i => a i / τ)
      (fun i hi => div_nonneg (ha i hi) (le_of_lt hτ))
    rw [hsum] at hl
    have hq : 1 + (S + 1) / τ ≤ 1 + A / τ :=
      add_le_add le_rfl (div_le_div_of_nonneg_right hSA (le_of_lt hτ))
    exact iff_of_false (not_lt_of_ge (le_trans hq hl)) hm

theorem shifted_trace_threshold (s : Finset ι) (a : ι → F) (B m : ℕ)
    (hs : 0 < s.card) (hB : 0 < B) (ha : ∀ i ∈ s, 0 ≤ a i)
    (htrace : (∑ i ∈ s, a i) = (s.card : F) * m) :
    let S : F := (s.card : F) * B
    let τ : F := 4 * S ^ 2
    (∏ i ∈ s, (τ + a i)) < τ ^ (s.card - 1) * (τ + S + 1) ↔ m ≤ B := by
  dsimp only
  let S : F := (s.card : F) * B
  let τ : F := 4 * S ^ 2
  have hS : 1 ≤ S := by
    dsimp [S]
    have hnat : 1 ≤ s.card * B := Nat.succ_le_iff.mpr (Nat.mul_pos hs hB)
    exact_mod_cast hnat
  have hτ : 0 < τ := by dsimp [τ]; nlinarith
  have hnτ : τ ≠ 0 := ne_of_gt hτ
  have hprod : (∏ i ∈ s, (τ + a i)) =
      τ ^ s.card * (∏ i ∈ s, (1 + a i / τ)) := by
    calc
      (∏ i ∈ s, (τ + a i)) = ∏ i ∈ s, (τ * (1 + a i / τ)) := by
        apply Finset.prod_congr rfl
        intro i _
        field_simp
      _ = τ ^ s.card * (∏ i ∈ s, (1 + a i / τ)) := by
        rw [Finset.prod_mul_distrib, Finset.prod_const]
  have hpower : τ ^ s.card = τ ^ (s.card - 1) * τ := by
    calc
      τ ^ s.card = τ ^ ((s.card - 1) + 1) := by congr 1; omega
      _ = τ ^ (s.card - 1) * τ := pow_succ _ _
  have hcut : τ ^ s.card * (1 + (S + 1) / τ) =
      τ ^ (s.card - 1) * (τ + S + 1) := by
    rw [hpower]
    field_simp
    ring
  rw [hprod, ← hcut, mul_lt_mul_iff_right₀ (pow_pos hτ _)]
  exact trace_threshold s a B m hs hB ha htrace

theorem threshold_window (S : F) (n : ℕ) (hS : 1 ≤ S) (hn : 0 < n) :
    let τ : F := 4 * S ^ 2
    τ ^ n < τ ^ (n - 1) * (τ + S + 1) ∧
      τ ^ (n - 1) * (τ + S + 1) < 2 * τ ^ n := by
  dsimp only
  let τ : F := 4 * S ^ 2
  have hτ : 0 < τ := by dsimp [τ]; nlinarith
  have hp : 0 < τ ^ (n - 1) := pow_pos hτ _
  have hpower : τ ^ n = τ ^ (n - 1) * τ := by
    calc
      τ ^ n = τ ^ ((n - 1) + 1) := by congr 1; omega
      _ = τ ^ (n - 1) * τ := pow_succ _ _
  have hcut : S + 1 < τ := by dsimp [τ]; nlinarith [sq_nonneg (S - 1)]
  constructor
  · rw [hpower]
    exact mul_lt_mul_of_pos_left (by linarith) hp
  · calc
      τ ^ (n - 1) * (τ + S + 1) < τ ^ (n - 1) * (2 * τ) :=
        mul_lt_mul_of_pos_left (by linarith) hp
      _ = 2 * τ ^ n := by rw [hpower]; ring

/-- Integer determinant gap in the relative-submodule argument. Its use
requires a geometric proof of the determinant product lower bound. -/
theorem determinant_gap (p k a D T : ℕ) (hp : 0 < p)
    (hk : 0 < k) (ha : 0 < a)
    (hlower : k * p * a ^ 2 ≤ D) (hD : D < T) (hT : T < 2 * p) :
    k = 1 ∧ a = 1 := by
  have hprod : k * a ^ 2 < 2 := by
    apply (Nat.mul_lt_mul_left hp).mp
    calc
      p * (k * a ^ 2) = k * p * a ^ 2 := by ring
      _ < p * 2 := by omega
  have ha2 : 1 ≤ a ^ 2 := by nlinarith
  have hk1 : k = 1 := by nlinarith
  constructor
  · exact hk1
  · rw [hk1] at hprod
    simp only [one_mul] at hprod
    nlinarith

end Rumor.TraceNormLift
