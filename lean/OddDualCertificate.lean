import Problem
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Lean.Elab.Tactic.Omega

/-!
Soundness of odd-dual lower certificates. The finite square decomposition
and its nonnegative remainder are hypotheses, to be supplied by exact
matrix arithmetic. This file does not assert certificate completeness,
an efficient certificate search, or a quantum SVP algorithm.
-/

namespace Rumor.OddDualCertificate

/-- Algebraic recurrence underlying complementary sign-polynomial towers. -/
theorem complementary_step {R : Type*} [CommRing R]
    (a b a' b' z z' : R) (hz : z * z' = 1) :
    (a + z * b) * (a' + z' * b') + (a - z * b) * (a' - z' * b') =
      2 * (a * a' + b * b') := by
  calc
    _ = 2 * (a * a' + (z * z') * (b * b')) := by ring
    _ = _ := by rw [hz, one_mul]

theorem odd_square_lower (z : ℤ) (hz : z % 2 = 1) : 1 ≤ z ^ 2 := by
  have hn : z ≠ 0 := by intro h; subst z; norm_num at hz
  have h : z ≤ -1 ∨ 1 ≤ z := by omega
  rcases h with h | h <;> nlinarith

theorem odd_dot_mod_two {ι : Type*} (s : Finset ι) (a v : ι → ℤ)
    (ha : ∀ i ∈ s, a i % 2 = 1) :
    (∑ i ∈ s, a i * v i) % 2 = (∑ i ∈ s, v i) % 2 := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
      have hai := ha i (by simp)
      have has : ∀ j ∈ s, a j % 2 = 1 := fun j hj => ha j (by simp [hj])
      rw [Finset.sum_insert hi, Finset.sum_insert hi, Int.add_emod, Int.add_emod,
        ih has, Int.mul_emod, hai]
      simp

theorem odd_dot_square_lower {ι : Type*} (s : Finset ι) (a v : ι → ℤ)
    (ha : ∀ i ∈ s, a i % 2 = 1) (hv : (∑ i ∈ s, v i) % 2 = 1) :
    1 ≤ (∑ i ∈ s, a i * v i) ^ 2 := by
  apply odd_square_lower
  rw [odd_dot_mod_two s a v ha, hv]

theorem weighted_odd_squares_lower {ι : Type*} (s : Finset ι) (w a : ι → ℤ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ha : ∀ i ∈ s, a i % 2 = 1) :
    (∑ i ∈ s, w i) ≤ ∑ i ∈ s, w i * a i ^ 2 := by
  apply Finset.sum_le_sum
  intro i hi
  simpa only [mul_one] using
    mul_le_mul_of_nonneg_left (odd_square_lower (a i) (ha i hi)) (hw i hi)

/-- Integer version of a rational sum-of-odd-squares lower certificate. -/
theorem certificate_lower {ι : Type*} (s : Finset ι) (w a : ι → ℤ)
    (C q remainder : ℤ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (ha : ∀ i ∈ s, a i % 2 = 1) (hr : 0 ≤ remainder)
    (hidentity : C * q = remainder + ∑ i ∈ s, w i * a i ^ 2) :
    (∑ i ∈ s, w i) ≤ C * q := by
  have h := weighted_odd_squares_lower s w a hw ha
  omega

/-- Cancellation of the orbit length in a ramified-coset certificate. -/
theorem orbit_certificate_lower {ι κ : Type*} [Fintype κ]
    (s : Finset ι) (w : ι → ℤ) (a : ι → κ → ℤ)
    (d q remainder : ℤ) (hn : 0 < Fintype.card κ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ha : ∀ i ∈ s, ∀ b, a i b % 2 = 1)
    (hr : 0 ≤ remainder)
    (hidentity : d * (Fintype.card κ : ℤ) * q =
      remainder + ∑ i ∈ s, w i * ∑ b, a i b ^ 2) :
    (∑ i ∈ s, w i) ≤ d * q := by
  have hlocal (i : ι) (hi : i ∈ s) :
      (Fintype.card κ : ℤ) ≤ ∑ b, a i b ^ 2 := by
    calc
      (Fintype.card κ : ℤ) = ∑ _b : κ, (1 : ℤ) := by simp
      _ ≤ ∑ b, a i b ^ 2 :=
        Finset.sum_le_sum (fun b _ => odd_square_lower (a i b) (ha i hi b))
  have hsum : (∑ i ∈ s, w i) * (Fintype.card κ : ℤ) ≤
      ∑ i ∈ s, w i * ∑ b, a i b ^ 2 := by
    rw [Finset.sum_mul]
    exact Finset.sum_le_sum (fun i hi =>
      mul_le_mul_of_nonneg_left (hlocal i hi) (hw i hi))
  have hn' : (0 : ℤ) < Fintype.card κ := by exact_mod_cast hn
  nlinarith

/-- Divisibility of integral energies permits exact rounding of a certificate. -/
theorem divisible_rounding (q c C W t : ℤ) (hc : 0 < c) (hC : 0 < C)
    (hdiv : c ∣ q) (hlower : W ≤ C * q) (hthreshold : C * c * (t - 1) < W) :
    c * t ≤ q := by
  obtain ⟨u, rfl⟩ := hdiv
  have htu : t ≤ u := by
    by_contra! h
    have hu : u ≤ t - 1 := by omega
    have hmul := mul_le_mul_of_nonneg_left hu (le_of_lt (mul_pos hC hc))
    nlinarith
  exact mul_le_mul_of_nonneg_left htu (le_of_lt hc)

/-- Tracing a positive remainder against the inverse Gram bounds the certificate. -/
theorem dual_trace_cap {ι : Type*} (s : Finset ι) (w a : ι → ℤ)
    (d D τ : ℤ) (hw : ∀ i ∈ s, 0 ≤ w i) (ha : ∀ i ∈ s, τ ≤ a i)
    (htrace : (∑ i ∈ s, w i * a i) ≤ d * D) :
    τ * (∑ i ∈ s, w i) ≤ d * D := by
  calc
    τ * (∑ i ∈ s, w i) = ∑ i ∈ s, w i * τ := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl (fun _ _ => mul_comm _ _)
    _ ≤ ∑ i ∈ s, w i * a i := Finset.sum_le_sum (fun i hi =>
      mul_le_mul_of_nonneg_left (ha i hi) (hw i hi))
    _ ≤ d * D := htrace

/-- Characteristic shifts change an integral energy by a multiple of eight. -/
theorem characteristic_shift_mod_eight (base pairing energy : ℤ)
    (hparity : (pairing + energy) % 2 = 0) :
    (base + 4 * pairing + 4 * energy) % 8 = base % 8 := by
  omega

theorem dimension_thirtytwo_cap (d W : ℤ) (h : 16 * W ≤ d * 32) : W ≤ 2 * d := by
  omega

/-- Round in the affine energy progression, which may be stronger than content. -/
theorem affine_rounding (q a c C W t : ℤ) (hc : 0 < c) (hC : 0 < C)
    (hdiv : c ∣ q - a) (hlower : W ≤ C * q)
    (hthreshold : C * (a + c * (t - 1)) < W) : a + c * t ≤ q := by
  obtain ⟨u, hu⟩ := hdiv
  have hq : q = a + c * u := by omega
  have htu : t ≤ u := by
    by_contra! h
    have hu' : u ≤ t - 1 := by omega
    have hmul := mul_le_mul_of_nonneg_left hu' (le_of_lt hc)
    have hbound : q ≤ a + c * (t - 1) := by omega
    have hscale := mul_le_mul_of_nonneg_left hbound (le_of_lt hC)
    omega
  have hmul := mul_le_mul_of_nonneg_left htu (le_of_lt hc)
  omega

/-- Every integral invariant quadratic energy has constant parity on a pi coset. -/
theorem ramified_affine_parity {A : Type*} [AddCommGroup A]
    (q : A → ℤ) (J : A → A) (pairing : A → A → ℤ)
    (hadd : ∀ x y, q (x + y) = q x + q y + 2 * pairing x y)
    (hneg : ∀ x, q (-x) = q x) (hiso : ∀ x, q (J x) = q x) (δ z : A) :
    q (δ + (z - J z)) % 2 = q δ % 2 := by
  rw [hadd δ (z - J z), sub_eq_add_neg z (J z), hadd z (-(J z)), hneg, hiso]
  omega

end Rumor.OddDualCertificate
