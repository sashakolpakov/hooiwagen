import GraphModule
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

/-!
Unit transport and the finite-product metric bound for binary ramified
normalization. These statements allow nonfree modules. The cyclotomic
ideal valuations and the embedding/trigonometric bound are proved in
mathematical prose in BINARY_RAMIFIED_NORMALIZATION.md, not assumed to be
newly formalized here. There is no affine optimizer in this file.
-/

namespace Rumor.BinaryRamified

section UnitTransport

variable {R L : Type*} [CommRing R] [AddCommGroup L] [Module R L]

theorem unit_affine_mem (M : Submodule R L) (u : Rˣ) (δ x : L)
    (hδ : (u : R) • δ - δ ∈ M) :
    (u : R) • x - δ ∈ M ↔ x - δ ∈ M := by
  constructor
  · intro hx
    have hu : (u : R) • (x - δ) ∈ M := by
      have hh := M.sub_mem hx hδ
      convert hh using 1
      simp only [smul_sub]
      abel
    have hh := M.smul_mem ((u⁻¹ : Rˣ) : R) hu
    simpa only [← mul_smul, Units.inv_mul, one_smul] using hh
  · intro hx
    have hh := M.add_mem (M.smul_mem (u : R) hx) hδ
    convert hh using 1
    simp only [smul_sub]
    abel

theorem unit_affine_bounded_iff (M : Submodule R L) (u : Rˣ) (δ : L)
    (hδ : (u : R) • δ - δ ∈ M) (a : R) (E : L → ℤ) (B : ℤ) :
    (∃ x, x - δ ∈ M ∧ E (a • ((u : R) • x)) ≤ B) ↔
      ∃ x, x - δ ∈ M ∧ E (a • x) ≤ B := by
  constructor
  · rintro ⟨x, hx, he⟩
    exact ⟨(u : R) • x, (unit_affine_mem M u δ x hδ).mpr hx, he⟩
  · rintro ⟨x, hx, he⟩
    refine ⟨((u⁻¹ : Rˣ) : R) • x, ?_, ?_⟩
    · apply (unit_affine_mem M u δ _ hδ).mp
      simpa only [← mul_smul, Units.mul_inv, one_smul] using hx
    · simpa only [← mul_smul, Units.mul_inv, one_smul] using he

theorem product_factor_units {ι : Type*} (s : Finset ι) (π : R)
    (e : ι → ℕ) (u : ι → Rˣ) :
    (∏ b ∈ s, (π ^ e b * (u b : R))) =
      π ^ (∑ b ∈ s, e b) * ((∏ b ∈ s, u b : Rˣ) : R) := by
  rw [Finset.prod_mul_distrib, Finset.prod_pow_eq_pow_sum]
  congr 1
  simp

end UnitTransport

section MetricProduct

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-- Embedding factors in [n^-2,4], at most k of them, introduce only this distortion. -/
theorem embedding_product_window {ι : Type*} (s : Finset ι) (f : ι → F)
    (n : F) (k : ℕ) (hn : 1 ≤ n) (hs : s.card ≤ k)
    (hf : ∀ b ∈ s, 1 / n ^ 2 ≤ f b ∧ f b ≤ 4) :
    (1 / n ^ 2) ^ k ≤ (∏ b ∈ s, f b) ∧ (∏ b ∈ s, f b) ≤ 4 ^ k := by
  have hn0 : 0 < n := lt_of_lt_of_le zero_lt_one hn
  have hn2 : 0 < n ^ 2 := sq_pos_of_pos hn0
  have hb0 : (0 : F) ≤ 1 / n ^ 2 := le_of_lt (div_pos zero_lt_one hn2)
  have hb1 : (1 : F) / n ^ 2 ≤ 1 := by
    apply (div_le_one₀ hn2).mpr
    nlinarith
  have hlo : (1 / n ^ 2) ^ s.card ≤ ∏ b ∈ s, f b := by
    simpa only [Finset.prod_const] using
      Finset.prod_le_prod₀ (fun _ _ => hb0) (fun b hb => (hf b hb).1)
  have hhi : (∏ b ∈ s, f b) ≤ (4 : F) ^ s.card := by
    simpa only [Finset.prod_const] using
      Finset.prod_le_prod₀ (fun b hb => le_trans hb0 (hf b hb).1)
        (fun b hb => (hf b hb).2)
  exact ⟨(pow_le_pow_of_le_one hb0 hb1 hs).trans hlo,
    hhi.trans (pow_le_pow_right₀ (by norm_num : (1 : F) ≤ 4) hs)⟩

end MetricProduct

end Rumor.BinaryRamified
