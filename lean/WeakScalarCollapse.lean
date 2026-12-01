import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.Linarith

/-!
Exact homogeneous SVP collapse at a certified integral scalar split.
The parent is the actual block quadratic form [[A,C],[Cᵀ,A]].
The hypothesis is positivity of [[A,2C],[2Cᵀ,A]], on real vectors.
No minimum-existence, closest-vector, or quantum-search hypothesis is used.
This is a local theorem for a certified subclass, not a universal scalar
normalization or a proof of the growing-degree algorithm.
-/

namespace Rumor.WeakScalarCollapse

noncomputable section

abbrev RVec (n : ℕ) := Fin n → ℝ
abbrev ZVec (n : ℕ) := Fin n → ℤ
abbrev Mat (n : ℕ) := Fin n → Fin n → ℝ

def castVec {n : ℕ} (x : ZVec n) : RVec n := fun i => (x i : ℝ)
def bilinear {n : ℕ} (A : Mat n) (x y : RVec n) : ℝ :=
  ∑ i, ∑ j, x i * A i j * y j
def energy {n : ℕ} (A : Mat n) (x : ZVec n) : ℝ :=
  bilinear A (castVec x) (castVec x)
def parent {n : ℕ} (A C : Mat n) (a b : ZVec n) : ℝ :=
  energy A a + 2 * bilinear C (castVec a) (castVec b) + energy A b

/-- An exact real PSD certificate for twice the parent minus its block diagonal. -/
def HalfPSD {n : ℕ} (A C : Mat n) : Prop :=
  ∀ a b : RVec n,
    0 ≤ bilinear A a a + 4 * bilinear C a b + bilinear A b b

theorem energy_zero {n : ℕ} (A : Mat n) : energy A 0 = 0 := by
  simp [energy, bilinear, castVec]

theorem parent_zero_left {n : ℕ} (A C : Mat n) (b : ZVec n) :
    parent A C 0 b = energy A b := by
  simp [parent, energy_zero, bilinear, castVec]

theorem parent_zero_right {n : ℕ} (A C : Mat n) (a : ZVec n) :
    parent A C a 0 = energy A a := by
  simp [parent, energy_zero, bilinear, castVec]

theorem half_bound {n : ℕ} (A C : Mat n) (h : HalfPSD A C)
    (a b : ZVec n) :
    (energy A a + energy A b) / 2 ≤ parent A C a b := by
  have hp := h (castVec a) (castVec b)
  dsimp [energy] at *
  dsimp [parent, energy]
  linarith

/-- Every nonzero parent point has a nonzero child of no greater energy. -/
theorem extract_component {n : ℕ} (A C : Mat n) (h : HalfPSD A C)
    (a b : ZVec n) (hne : a ≠ 0 ∨ b ≠ 0) :
    ∃ v : ZVec n, (v = a ∨ v = b) ∧ v ≠ 0 ∧
      energy A v ≤ parent A C a b := by
  classical
  by_cases ha : a = 0
  · subst a
    refine ⟨b, Or.inr rfl, hne.resolve_left (by simp), ?_⟩
    simp [parent_zero_left]
  by_cases hb : b = 0
  · subst b
    refine ⟨a, Or.inl rfl, ha, ?_⟩
    simp [parent_zero_right]
  have hhalf := half_bound A C h a b
  by_cases hab : energy A a ≤ energy A b
  · exact ⟨a, Or.inl rfl, ha, by linarith⟩
  · exact ⟨b, Or.inr rfl, hb, by linarith⟩

/-- Exact bounded SVP equivalence at every real threshold. -/
theorem bounded_decision_iff {n : ℕ} (A C : Mat n) (h : HalfPSD A C) (B : ℝ) :
    (∃ a b : ZVec n, (a ≠ 0 ∨ b ≠ 0) ∧ parent A C a b ≤ B) ↔
      ∃ v : ZVec n, v ≠ 0 ∧ energy A v ≤ B := by
  constructor
  · rintro ⟨a, b, hne, hB⟩
    obtain ⟨v, _, hv, hq⟩ := extract_component A C h a b hne
    exact ⟨v, hv, le_trans hq hB⟩
  · rintro ⟨v, hv, hB⟩
    exact ⟨v, 0, Or.inl hv, by simpa [parent_zero_right] using hB⟩

/-- A supplied child minimizer embeds as a global parent minimizer. -/
theorem minimizer_lifts {n : ℕ} (A C : Mat n) (h : HalfPSD A C)
    (v : ZVec n) (hv : v ≠ 0)
    (hmin : ∀ w : ZVec n, w ≠ 0 → energy A v ≤ energy A w) :
    (v ≠ 0 ∨ (0 : ZVec n) ≠ 0) ∧
      ∀ a b : ZVec n, a ≠ 0 ∨ b ≠ 0 →
        parent A C v 0 ≤ parent A C a b := by
  refine ⟨Or.inl hv, ?_⟩
  intro a b hne
  obtain ⟨w, _, hw, hq⟩ := extract_component A C h a b hne
  simpa [parent_zero_right] using le_trans (hmin w hw) hq

/-- Lower bounds on all nonzero points are transported in both directions. -/
theorem lower_bound_iff {n : ℕ} (A C : Mat n) (h : HalfPSD A C) (m : ℝ) :
    (∀ a b : ZVec n, a ≠ 0 ∨ b ≠ 0 → m ≤ parent A C a b) ↔
      ∀ v : ZVec n, v ≠ 0 → m ≤ energy A v := by
  constructor
  · intro hp v hv
    simpa [parent_zero_right] using hp v 0 (Or.inl hv)
  · intro hc a b hne
    obtain ⟨v, _, hv, hq⟩ := extract_component A C h a b hne
    exact le_trans (hc v hv) hq

end

end Rumor.WeakScalarCollapse
