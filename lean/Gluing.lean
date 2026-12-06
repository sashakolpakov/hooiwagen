import Mathlib.Data.Finset.Max
import Mathlib.Tactic.Linarith

/-!
The exact optimization kernel for a quadratic tower split.

`A` and `B` are the two projected lattices, already restricted to their carriers.
`Q` is their common gluing quotient. No bound on `Q` is asserted here.
The two branches record which coordinate must be nonzero; this prevents the
zero vector from replacing the shortest nonzero vector in the zero syndrome.
-/

namespace Rumor

structure Gluing (A B Q : Type*) where
  leftLabel : A → Q
  rightLabel : B → Q
  zeroLeft : A
  zeroRight : B
  leftEnergy : A → ℕ
  rightEnergy : B → ℕ

namespace Gluing

variable {A B Q : Type*} (G : Gluing A B Q)

def feasible (v : A × B) : Prop :=
  G.leftLabel v.1 = G.rightLabel v.2 ∧
    (v.1 ≠ G.zeroLeft ∨ v.2 ≠ G.zeroRight)

def energy (v : A × B) : ℕ := G.leftEnergy v.1 + G.rightEnergy v.2

def IsShortest (v : A × B) : Prop :=
  G.feasible v ∧ ∀ w, G.feasible w → G.energy v ≤ G.energy w

/-- A minimum within one fiber, with an optional nonzero constraint.
This is a specification of a recursive subproblem, not an assumed algorithm. -/
def FiberMinimum {X : Type*} (label : X → Q) (cost : X → ℕ)
    (zero : X) (q : Q) (requireNonzero : Bool) (x : X) : Prop :=
  label x = q ∧ (requireNonzero = true → x ≠ zero) ∧
    ∀ y, label y = q → (requireNonzero = true → y ≠ zero) → cost x ≤ cost y

theorem combine_fiber_minima (q : Q) (leftRequired rightRequired : Bool)
    (hRequired : leftRequired = true ∨ rightRequired = true)
    {a : A} {b : B}
    (ha : FiberMinimum G.leftLabel G.leftEnergy G.zeroLeft q leftRequired a)
    (hb : FiberMinimum G.rightLabel G.rightEnergy G.zeroRight q rightRequired b) :
    G.feasible (a, b) ∧
      ∀ a' b', G.leftLabel a' = q → G.rightLabel b' = q →
        (leftRequired = true → a' ≠ G.zeroLeft) →
        (rightRequired = true → b' ≠ G.zeroRight) →
        G.energy (a, b) ≤ G.energy (a', b') := by
  constructor
  · exact ⟨ha.1.trans hb.1.symm, hRequired.elim (fun h => Or.inl (ha.2.1 h))
      (fun h => Or.inr (hb.2.1 h))⟩
  · intro a' b' ha' hb' hna hnb
    exact Nat.add_le_add (ha.2.2 a' ha' hna) (hb.2.2 b' hb' hnb)

/-- Completeness needed of a finite candidate list. It may omit most syndromes,
provided it retains a candidate no worse than every feasible vector. -/
def Dominates (candidates : Finset (A × B)) : Prop :=
  ∀ v, G.feasible v → ∃ w ∈ candidates, G.energy w ≤ G.energy v

/-- A finite, feasible, dominating list contains a genuine shortest vector. -/
theorem shortest_of_dominating_candidates (candidates : Finset (A × B))
    (hne : candidates.Nonempty)
    (hsound : ∀ v ∈ candidates, G.feasible v)
    (hcomplete : G.Dominates candidates) :
    ∃ v ∈ candidates, G.IsShortest v := by
  let scores := candidates.image G.energy
  have hscores : scores.Nonempty := hne.image G.energy
  have hmem := Finset.min'_mem scores hscores
  obtain ⟨v, hv, hval⟩ := Finset.mem_image.mp hmem
  refine ⟨v, hv, hsound v hv, ?_⟩
  intro w hw
  obtain ⟨u, hu, hle⟩ := hcomplete w hw
  have hmin := Finset.min'_le scores (G.energy u) (Finset.mem_image.mpr ⟨u, hu, rfl⟩)
  rw [← hval] at hmin
  exact hmin.trans hle

end Gluing
end Rumor
