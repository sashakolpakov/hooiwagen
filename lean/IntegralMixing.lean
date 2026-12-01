import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Analytic kernel of the integral scalar-mixing obstruction.

For the number-field application p and q are the squared absolute values
of the embeddings of two nonzero algebraic integers. Their products are
positive integer norm squares, hence at least one.

This file proves the finite-product bound. It does not construct CM fields,
module indices, Gaussian states, or a lower bound for arbitrary quantum SVP.
-/

namespace Rumor.IntegralMixing

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι : Type*}

theorem product_sum_square (s : Finset ι) (p q : ι → F)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i) :
    4 ^ s.card * ((∏ i ∈ s, p i) * (∏ i ∈ s, q i)) ≤
      (∏ i ∈ s, (p i + q i)) ^ 2 := by
  have hpoint : ∀ i ∈ s, 4 * p i * q i ≤ (p i + q i) ^ 2 := by
    intro i _
    nlinarith [sq_nonneg (p i - q i)]
  have hprod := Finset.prod_le_prod₀
    (fun i hi => mul_nonneg (mul_nonneg (by norm_num : (0 : F) ≤ 4) (hp i hi))
      (hq i hi)) hpoint
  simpa only [Finset.prod_mul_distrib, Finset.prod_const,
    Finset.prod_pow, mul_assoc] using hprod

theorem product_sum_lower (s : Finset ι) (p q : ι → F)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hpn : 1 ≤ ∏ i ∈ s, p i) (hqn : 1 ≤ ∏ i ∈ s, q i) :
    (2 : F) ^ s.card ≤ ∏ i ∈ s, (p i + q i) := by
  have hnorm : (1 : F) ≤ (∏ i ∈ s, p i) * (∏ i ∈ s, q i) := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hpn) (sub_nonneg.mpr hqn)]
  have hpow : (0 : F) ≤ 4 ^ s.card := pow_nonneg (by norm_num) _
  have hstep := mul_le_mul_of_nonneg_left hnorm hpow
  have hsq : ((2 : F) ^ s.card) ^ 2 ≤ (∏ i ∈ s, (p i + q i)) ^ 2 := by
    calc
      ((2 : F) ^ s.card) ^ 2 = (4 : F) ^ s.card := by
        rw [pow_two, ← mul_pow]
        norm_num
      _ ≤ 4 ^ s.card * ((∏ i ∈ s, p i) * (∏ i ∈ s, q i)) := by
        simpa only [mul_one] using hstep
      _ ≤ (∏ i ∈ s, (p i + q i)) ^ 2 := product_sum_square s p q hp hq
  have hl : (0 : F) ≤ (2 : F) ^ s.card := pow_nonneg (by norm_num) _
  have hr : (0 : F) ≤ ∏ i ∈ s, (p i + q i) :=
    Finset.prod_nonneg (fun i hi => add_nonneg (hp i hi) (hq i hi))
  exact (sq_le_sq₀ hl hr).mp hsq

theorem no_small_product (s : Finset ι) (p q : ι → F)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hpn : 1 ≤ ∏ i ∈ s, p i) (hqn : 1 ≤ ∏ i ∈ s, q i) :
    ¬ (∏ i ∈ s, (p i + q i)) < (2 : F) ^ s.card :=
  not_lt_of_ge (product_sum_lower s p q hp hq hpn hqn)

end Rumor.IntegralMixing
