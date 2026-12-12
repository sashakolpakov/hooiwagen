import Mathlib.Data.Finset.Card
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Lattice.Union
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-!
The counting and amplitude correction used by the coherent box-union sampler.
The actual images and their overlap multiplicities are defined here; uniform
coefficients are obtained by division by the explicitly counted multiplicity.
Quantum gates, rotation synthesis, and runtime bounds are not formalized.
-/

namespace Rumor.UniformUnion

variable {H A : Type*} [Fintype H] [DecidableEq A]

def support (base : Finset A) (f : H → A → A) : Finset A :=
  Finset.univ.biUnion (fun h => base.image (f h))

def overlap (base : Finset A) (f : H → A → A) (x : A) : ℕ :=
  (Finset.univ.filter (fun h => x ∈ base.image (f h))).card

theorem overlap_pos_iff (base : Finset A) (f : H → A → A) (x : A) :
    0 < overlap base f x ↔ x ∈ support base f := by
  simp only [overlap, Finset.card_pos, Finset.filter_nonempty_iff,
    support, Finset.mem_biUnion]

theorem overlap_le (base : Finset A) (f : H → A → A) (x : A) :
    overlap base f x ≤ Fintype.card H := by
  exact (Finset.card_filter_le _ _).trans_eq Finset.card_univ

theorem support_card_lower (base : Finset A) (f : H → A → A)
    (h : H) (hinjective : Function.Injective (f h)) :
    base.card ≤ (support base f).card := by
  have hs : base.image (f h) ⊆ support base f := by
    intro x hx
    exact Finset.mem_biUnion.mpr ⟨h, Finset.mem_univ h, hx⟩
  simpa only [Finset.card_image_of_injective base hinjective] using Finset.card_le_card hs

/-- After clearing the common input normalization, the accepted coefficient is
c(x)/c(x). Outside the actual union it is 0/0=0. -/
def corrected (base : Finset A) (f : H → A → A) (x : A) : ℚ :=
  (overlap base f x : ℚ) / (overlap base f x : ℚ)

theorem corrected_indicator (base : Finset A) (f : H → A → A) (x : A) :
    corrected base f x = if x ∈ support base f then 1 else 0 := by
  by_cases hx : x ∈ support base f
  · have hpos := (overlap_pos_iff base f x).mpr hx
    have hne : (overlap base f x : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.ne_of_gt hpos)
    simp only [corrected, div_self hne, ite_eq_left hx]
  · have hz : overlap base f x = 0 :=
      Nat.eq_zero_of_not_pos (fun hp => hx ((overlap_pos_iff base f x).mp hp))
    simp only [corrected, hz, Nat.cast_zero, div_zero, ite_eq_right hx]

theorem corrected_mass (base : Finset A) (f : H → A → A) :
    (∑ x ∈ support base f, (corrected base f x) ^ 2) = ((support base f).card : ℚ) := by
  calc
    _ = ∑ _x ∈ support base f, (1 : ℚ) := by
      apply Finset.sum_congr rfl
      intro x hx
      rw [corrected_indicator, ite_eq_left hx, one_pow]
    _ = _ := by simp

end Rumor.UniformUnion
