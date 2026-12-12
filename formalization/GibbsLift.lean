import Mathlib.Data.Fintype.Prod
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
Exact thermal bookkeeping for scalar lifts. Product-lattice Gibbs partition
functions multiply; after zero rejection their shortest-vector probability
does not increase. This concerns this sampler, not a quantum SVP lower bound.
-/

namespace Rumor.GibbsLift

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

def partition {A : Type*} [Fintype A] (w : A → F) : F := ∑ x, w x

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem partition_product {A B : Type*} [Fintype A] [Fintype B]
    (w : A → F) (v : B → F) :
    partition (fun p : A × B => w p.1 * v p.2) = partition w * partition v := by
  simp [partition, Fintype.sum_prod_type, Finset.mul_sum, Finset.sum_mul]
  exact Finset.sum_comm

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem rejection_weight (t : F) (e baseline : ℕ) (h : baseline ≤ e) :
    t ^ baseline * t ^ (e - baseline) = t ^ e := by
  rw [← pow_add, Nat.add_sub_of_le h]

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem shifted_rejection_weight (s t : F) (hs : s ≠ 0) (c e lower norm : ℕ)
    (hl : lower ≤ e) (hn : norm ≤ c * e) :
    s ^ norm * (t / s ^ c) ^ (e - lower) * s ^ (c * e - norm) =
      s ^ (c * lower) * t ^ (e - lower) := by
  have he : c * e = c * lower + c * (e - lower) := by
    rw [Nat.mul_sub_left_distrib, Nat.add_sub_of_le (Nat.mul_le_mul_left c hl)]
  calc
    s ^ norm * (t / s ^ c) ^ (e - lower) * s ^ (c * e - norm) =
        (t / s ^ c) ^ (e - lower) * (s ^ norm * s ^ (c * e - norm)) := by ring
    _ = (t / s ^ c) ^ (e - lower) * s ^ (c * e) := by rw [← pow_add, Nat.add_sub_of_le hn]
    _ = (t ^ (e - lower) / (s ^ c) ^ (e - lower)) *
        (s ^ (c * lower) * (s ^ c) ^ (e - lower)) := by
          rw [div_pow, he, pow_add, pow_mul s c (e - lower)]
    _ = s ^ (c * lower) * t ^ (e - lower) := by
      have hp : (s ^ c) ^ (e - lower) ≠ 0 := pow_ne_zero _ (pow_ne_zero _ hs)
      field_simp

theorem shifted_rejection_probability (s t : F) (hs : 0 < s) (hs1 : s ≤ 1)
    (c : ℕ) (ht : 0 ≤ t) (hts : t ≤ s ^ c) (a b : ℕ) :
    0 ≤ (t / s ^ c) ^ a * s ^ b ∧ (t / s ^ c) ^ a * s ^ b ≤ 1 := by
  have h0 : 0 ≤ t / s ^ c := div_nonneg ht (le_of_lt (pow_pos hs _))
  have h1 : t / s ^ c ≤ 1 := (div_le_one₀ (pow_pos hs _)).mpr hts
  constructor
  · exact mul_nonneg (pow_nonneg h0 _) (pow_nonneg (le_of_lt hs) _)
  · calc
      (t / s ^ c) ^ a * s ^ b ≤ 1 * s ^ b :=
        mul_le_mul_of_nonneg_right (pow_le_one₀ h0 h1) (pow_nonneg (le_of_lt hs) _)
      _ ≤ 1 := by simpa only [one_mul] using pow_le_one₀ (le_of_lt hs) hs1 (n := b)

theorem pair_minimum_iff {A : Type*} (E : A → ℕ) (zero : A) (minimum : ℕ)
    (hz : E zero = 0) (hm : 0 < minimum)
    (hmin : ∀ x, x ≠ zero → minimum ≤ E x) (x y : A) :
    E x + E y = minimum ↔
      (E x = minimum ∧ y = zero) ∨ (x = zero ∧ E y = minimum) := by
  constructor
  · intro h
    by_cases hx : x = zero
    · right
      exact ⟨hx, by rw [hx, hz] at h; simpa using h⟩
    · left
      by_cases hy : y = zero
      · exact ⟨by rw [hy, hz] at h; simpa using h, hy⟩
      · have := hmin x hx
        have := hmin y hy
        omega
  · rintro (⟨he, rfl⟩ | ⟨rfl, he⟩) <;> simp [he, hz]

def minimumWeight {A : Type*} [Fintype A] (t : F) (E : A → ℕ) (minimum : ℕ) : F :=
  ∑ x, if E x = minimum then t ^ minimum else 0

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem minimumWeight_product {A : Type*} [Fintype A] (t : F)
    (E : A → ℕ) (zero : A) (minimum : ℕ) (hz : E zero = 0) (hm : 0 < minimum)
    (hmin : ∀ x, x ≠ zero → minimum ≤ E x) :
    minimumWeight t (fun p : A × A => E p.1 + E p.2) minimum =
      2 * minimumWeight t E minimum := by
  classical
  have hzero : (0 : ℕ) ≠ minimum := by omega
  have hpoint (x y : A) :
      (if E x + E y = minimum then t ^ minimum else 0) =
        (if E x = minimum then t ^ minimum else 0) * (if y = zero then 1 else 0) +
        (if x = zero then 1 else 0) * (if E y = minimum then t ^ minimum else 0) := by
    by_cases hx : x = zero
    · subst x
      simp [hz, hzero]
    · by_cases hy : y = zero
      · subst y
        simp [hz, hzero]
      · have h : E x + E y ≠ minimum := by
          have := hmin x hx
          have := hmin y hy
          omega
        simp [h, hx, hy]
  unfold minimumWeight
  simp_rw [hpoint]
  rw [Finset.sum_add_distrib]
  change partition (fun p : A × A =>
      (if E p.1 = minimum then t ^ minimum else 0) * (if p.2 = zero then 1 else 0)) +
    partition (fun p : A × A =>
      (if p.1 = zero then 1 else 0) * (if E p.2 = minimum then t ^ minimum else 0)) = _
  rw [partition_product (fun x : A => if E x = minimum then t ^ minimum else 0)
      (fun y : A => if y = zero then 1 else 0),
    partition_product (fun x : A => if x = zero then 1 else 0)
      (fun y : A => if E y = minimum then t ^ minimum else 0)]
  simp only [partition, Finset.sum_ite_eq', Finset.mem_univ, ite_true, one_mul, mul_one]
  ring

/-- Z^d-1 >= d*(Z-1), with no asymptotic assumption. -/
theorem partition_power_lower (Z : F) (hZ : 1 ≤ Z) (d : ℕ) :
    1 + (d : F) * (Z - 1) ≤ Z ^ d := by
  induction d with
  | zero => simp
  | succ d ih =>
      have hm := mul_le_mul_of_nonneg_right ih (show 0 ≤ Z by linarith)
      rw [pow_succ]
      push_cast
      have hn : 0 ≤ (d : F) := Nat.cast_nonneg d
      have hs := mul_nonneg hn (sq_nonneg (Z - 1))
      nlinarith

theorem power_sub_one_pos (Z : F) (hZ : 1 < Z) (d : ℕ) (hd : 0 < d) :
    0 < Z ^ d - 1 := by
  have hp := partition_power_lower Z (le_of_lt hZ) d
  have hn : 0 < (d : F) := Nat.cast_pos.mpr hd
  have hm := mul_pos hn (sub_pos.mpr hZ)
  linarith

def conditionalShortest (Z W : F) (d : ℕ) : F := (d : F) * W / (Z ^ d - 1)

theorem conditionalShortest_not_increased (Z W : F) (hZ : 1 < Z) (hW : 0 ≤ W)
    (d : ℕ) (hd : 0 < d) : conditionalShortest Z W d ≤ W / (Z - 1) := by
  have hp := partition_power_lower Z (le_of_lt hZ) d
  have hden := power_sub_one_pos Z hZ d hd
  unfold conditionalShortest
  apply (div_le_div_iff₀ hden (sub_pos.mpr hZ)).mpr
  have hm := mul_nonneg hW (show 0 ≤ Z ^ d - 1 - (d : F) * (Z - 1) by linarith)
  nlinarith

theorem conditionalShortest_double (Z W : F) (hZ : 1 < Z) :
    conditionalShortest Z W 2 = (2 / (Z + 1)) * (W / (Z - 1)) := by
  have h1 : Z - 1 ≠ 0 := ne_of_gt (sub_pos.mpr hZ)
  have h2 : Z + 1 ≠ 0 := by linarith
  have h3 : Z ^ 2 - 1 ≠ 0 := ne_of_gt (power_sub_one_pos Z hZ 2 (by decide))
  unfold conditionalShortest
  norm_num only [Nat.cast_ofNat]
  field_simp
  ring

theorem conditionalShortest_double_strict (Z W : F) (hZ : 1 < Z) (hW : 0 < W) :
    conditionalShortest Z W 2 < W / (Z - 1) := by
  have hden := power_sub_one_pos Z hZ 2 (by decide)
  unfold conditionalShortest
  apply (div_lt_div_iff₀ hden (sub_pos.mpr hZ)).mpr
  norm_num only [Nat.cast_ofNat]
  have hm := mul_pos hW (sq_pos_of_pos (sub_pos.mpr hZ))
  nlinarith

omit [LinearOrder F] [IsStrictOrderedRing F] in
/-- Gibbs preparation acceptance and zero rejection must both be counted. -/
theorem combined_nonzero_acceptance (Z Zproposal : F) (hZ : Z ≠ 0) :
    (Z / Zproposal) * ((Z - 1) / Z) = (Z - 1) / Zproposal := by
  field_simp

end Rumor.GibbsLift
