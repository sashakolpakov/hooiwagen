import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Algebra.Group.Subgroup.Basic
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
An exact local conductor fold for an orthogonal scalar split.

The nonsplit parent consists of pairs a,b in a child additive lattice A
with a+b in its conductor sublattice N.  A genuine isometric quarter
turn Q, with Q^2=-1 and (1-Q)A contained in N, constructs the comparison
vectors.  Neither a minimizing vector nor a nonzero extraction oracle
is assumed.  The split parent is treated separately.

The identification of a rank-one semilinear ideal lattice with these
split/nonsplit models, detection of its involution, and recursive bit or
quantum bounds are mathematical interfaces outside this local proof.
-/

namespace Rumor.ConductorFold

noncomputable section

variable {E : Type*} [AddCommGroup E]

/-- Positive quadratic energy; extraction and a quarter-turn law are not fields. -/
structure QuadraticEnergy (E : Type*) [AddCommGroup E] where
  value : E → ℝ
  at_zero : value 0 = 0
  positive : ∀ x, x ≠ 0 → 0 < value x
  parallelogram : ∀ x y,
    value (x + y) + value (x - y) = 2 * (value x + value y)

/-- Every positive biadditive real form supplies the required quadratic energy. -/
def ofBiadditive (B : E →+ E →+ ℝ)
    (hpos : ∀ x, x ≠ 0 → 0 < B x x) : QuadraticEnergy E where
  value x := B x x
  at_zero := by simp
  positive := hpos
  parallelogram x y := by
    simp only [map_add, map_sub, AddMonoidHom.add_apply, AddMonoidHom.sub_apply]
    ring

def energy (q : QuadraticEnergy E) (x : E) : ℝ := q.value x

def pairEnergy (q : QuadraticEnergy E) (a b : E) : ℝ := energy q a + energy q b

def fold (Q : E →+ E) (x : E) : E := x - Q x

def Split (A : AddSubgroup E) (a b : E) : Prop := a ∈ A ∧ b ∈ A

def Glued (A N : AddSubgroup E) (a b : E) : Prop :=
  a ∈ A ∧ b ∈ A ∧ a + b ∈ N

@[simp] theorem energy_zero (q : QuadraticEnergy E) : energy q (0 : E) = 0 :=
  q.at_zero

theorem energy_nonneg (q : QuadraticEnergy E) (x : E) : 0 ≤ energy q x := by
  by_cases hx : x = 0
  · subst x
    simp
  · exact (q.positive x hx).le

theorem energy_pos (q : QuadraticEnergy E) (x : E) (hx : x ≠ 0) :
    0 < energy q x := q.positive x hx

/-- An energy-preserving additive quarter turn makes the conductor map double
energy. This is derived from parallelogram, not an energy-doubling hypothesis. -/
theorem fold_energy (q : QuadraticEnergy E) (Q : E →+ E)
    (hQ : ∀ x, Q (Q x) = -x) (hiso : ∀ x, energy q (Q x) = energy q x)
    (x : E) : energy q (fold Q x) = 2 * energy q x := by
  have hmap : Q (x - Q x) = x + Q x := by
    rw [map_sub, hQ]
    abel
  have heq : energy q (x + Q x) = energy q (x - Q x) := by
    rw [← hmap, hiso]
  have hp := q.parallelogram x (Q x)
  change energy q (x + Q x) + energy q (x - Q x) =
    2 * (energy q x + energy q (Q x)) at hp
  rw [hiso] at hp
  change energy q (x - Q x) = 2 * energy q x
  linarith

/-- The constructed conductor vector is nonzero whenever its input is. -/
theorem fold_ne_zero (q : QuadraticEnergy E) (Q : E →+ E)
    (hQ : ∀ x, Q (Q x) = -x) (hiso : ∀ x, energy q (Q x) = energy q x)
    (x : E) (hx : x ≠ 0) : fold Q x ≠ 0 := by
  intro hz
  have he := fold_energy q Q hQ hiso x
  rw [hz, energy_zero] at he
  have hp := energy_pos q x hx
  linarith

theorem split_extract (q : QuadraticEnergy E) (A : AddSubgroup E) (a b : E)
    (hab : Split A a b) (hne : a ≠ 0 ∨ b ≠ 0) :
    ∃ v : E, v ∈ A ∧ v ≠ 0 ∧ energy q v ≤ pairEnergy q a b := by
  by_cases ha : a = 0
  · subst a
    refine ⟨b, hab.2, hne.resolve_left (by simp), ?_⟩
    simp [pairEnergy]
  · exact ⟨a, hab.1, ha, by
      have hb := energy_nonneg q b
      dsimp [pairEnergy]
      linarith⟩

/-- In the glued case the comparison vector is explicitly either an existing
nonzero component or the conductor fold of one of the two components. -/
theorem glued_extract (q : QuadraticEnergy E) (A N : AddSubgroup E)
    (Q : E →+ E) (hQ : ∀ x, Q (Q x) = -x)
    (hiso : ∀ x, energy q (Q x) = energy q x)
    (hconductor : ∀ x ∈ A, fold Q x ∈ N)
    (a b : E) (hab : Glued A N a b) (hne : a ≠ 0 ∨ b ≠ 0) :
    ∃ v : E, v ∈ N ∧ v ≠ 0 ∧ energy q v ≤ pairEnergy q a b := by
  by_cases ha : a = 0
  · subst a
    refine ⟨b, by simpa using hab.2.2, hne.resolve_left (by simp), ?_⟩
    simp [pairEnergy]
  by_cases hb : b = 0
  · subst b
    refine ⟨a, by simpa using hab.2.2, ha, ?_⟩
    simp [pairEnergy]
  by_cases henergy : energy q a ≤ energy q b
  · refine ⟨fold Q a, hconductor a hab.1, fold_ne_zero q Q hQ hiso a ha, ?_⟩
    rw [fold_energy q Q hQ hiso]
    dsimp [pairEnergy]
    linarith
  · refine ⟨fold Q b, hconductor b hab.2.1, fold_ne_zero q Q hQ hiso b hb, ?_⟩
    rw [fold_energy q Q hQ hiso]
    dsimp [pairEnergy]
    linarith

theorem split_bounded_decision_iff (q : QuadraticEnergy E) (A : AddSubgroup E) (B : ℝ) :
    (∃ a b : E, Split A a b ∧ (a ≠ 0 ∨ b ≠ 0) ∧ pairEnergy q a b ≤ B) ↔
      ∃ v : E, v ∈ A ∧ v ≠ 0 ∧ energy q v ≤ B := by
  constructor
  · rintro ⟨a, b, hab, hne, hB⟩
    obtain ⟨v, hv, hnv, he⟩ := split_extract q A a b hab hne
    exact ⟨v, hv, hnv, he.trans hB⟩
  · rintro ⟨v, hv, hnv, hB⟩
    exact ⟨v, 0, ⟨hv, A.zero_mem⟩, Or.inl hnv, by
      simpa [pairEnergy] using hB⟩

/-- Exact bounded SVP equivalence at every threshold for the nonsplit fold.
No closest-point or minimum-existence premise is used. -/
theorem glued_bounded_decision_iff (q : QuadraticEnergy E) (A N : AddSubgroup E) (hNA : N ≤ A)
    (Q : E →+ E) (hQ : ∀ x, Q (Q x) = -x)
    (hiso : ∀ x, energy q (Q x) = energy q x)
    (hconductor : ∀ x ∈ A, fold Q x ∈ N) (B : ℝ) :
    (∃ a b : E, Glued A N a b ∧ (a ≠ 0 ∨ b ≠ 0) ∧ pairEnergy q a b ≤ B) ↔
      ∃ v : E, v ∈ N ∧ v ≠ 0 ∧ energy q v ≤ B := by
  constructor
  · rintro ⟨a, b, hab, hne, hB⟩
    obtain ⟨v, hv, hnv, he⟩ := glued_extract q A N Q hQ hiso hconductor a b hab hne
    exact ⟨v, hv, hnv, he.trans hB⟩
  · rintro ⟨v, hv, hnv, hB⟩
    refine ⟨v, 0, ⟨hNA hv, A.zero_mem, by simpa using hv⟩, Or.inl hnv, ?_⟩
    simpa [pairEnergy] using hB

/-- A shortest conductor vector lifts to a shortest glued parent vector. -/
theorem glued_minimizer_lifts (q : QuadraticEnergy E) (A N : AddSubgroup E) (hNA : N ≤ A)
    (Q : E →+ E) (hQ : ∀ x, Q (Q x) = -x)
    (hiso : ∀ x, energy q (Q x) = energy q x)
    (hconductor : ∀ x ∈ A, fold Q x ∈ N)
    (v : E) (hv : v ∈ N) (hnv : v ≠ 0)
    (hmin : ∀ w ∈ N, w ≠ 0 → energy q v ≤ energy q w) :
    Glued A N v 0 ∧ (v ≠ 0 ∨ (0 : E) ≠ 0) ∧
      ∀ a b : E, Glued A N a b → a ≠ 0 ∨ b ≠ 0 →
        pairEnergy q v 0 ≤ pairEnergy q a b := by
  refine ⟨⟨hNA hv, A.zero_mem, by simpa using hv⟩, Or.inl hnv, ?_⟩
  intro a b hab hne
  obtain ⟨w, hw, hnw, he⟩ := glued_extract q A N Q hQ hiso hconductor a b hab hne
  simpa [pairEnergy] using (hmin w hw hnw).trans he

/-- The nonsplit comparison transports every asserted lower bound exactly. -/
theorem glued_lower_bound_iff (q : QuadraticEnergy E) (A N : AddSubgroup E) (hNA : N ≤ A)
    (Q : E →+ E) (hQ : ∀ x, Q (Q x) = -x)
    (hiso : ∀ x, energy q (Q x) = energy q x)
    (hconductor : ∀ x ∈ A, fold Q x ∈ N) (m : ℝ) :
    (∀ a b : E, Glued A N a b → a ≠ 0 ∨ b ≠ 0 → m ≤ pairEnergy q a b) ↔
      ∀ v ∈ N, v ≠ 0 → m ≤ energy q v := by
  constructor
  · intro hp v hv hnv
    have hm := hp v 0 ⟨hNA hv, A.zero_mem, by simpa using hv⟩ (Or.inl hnv)
    simpa [pairEnergy] using hm
  · intro hc a b hab hne
    obtain ⟨v, hv, hnv, he⟩ := glued_extract q A N Q hQ hiso hconductor a b hab hne
    exact (hc v hv hnv).trans he

end

end Rumor.ConductorFold

#print axioms Rumor.ConductorFold.ofBiadditive
#print axioms Rumor.ConductorFold.energy_zero
#print axioms Rumor.ConductorFold.energy_nonneg
#print axioms Rumor.ConductorFold.energy_pos
#print axioms Rumor.ConductorFold.fold_energy
#print axioms Rumor.ConductorFold.fold_ne_zero
#print axioms Rumor.ConductorFold.split_extract
#print axioms Rumor.ConductorFold.glued_extract
#print axioms Rumor.ConductorFold.split_bounded_decision_iff
#print axioms Rumor.ConductorFold.glued_bounded_decision_iff
#print axioms Rumor.ConductorFold.glued_minimizer_lifts
#print axioms Rumor.ConductorFold.glued_lower_bound_iff
