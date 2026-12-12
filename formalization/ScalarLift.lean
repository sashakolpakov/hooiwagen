import Ramified
import Mathlib.Algebra.Group.Prod

/-!
The opposite direction: scalar extension by an explicit doubled lattice.
If J represents zeta, T(x,y)=(J y,x) represents a square root of zeta.
This preserves the exact shortest-vector problem for every integral metric.
The construction itself is classical; no quantum runtime improvement is claimed.
-/

namespace Rumor.ScalarLift

open Rumor.Ramified

variable {A : Type*} [AddCommGroup A]

def twist (J : AddMonoid.End A) : AddMonoid.End (A × A) where
  toFun v := (J v.2, v.1)
  map_zero' := by simp
  map_add' v w := by simp

theorem twist_power_even (J : AddMonoid.End A) (j : ℕ) (v : A × A) :
    (twist J ^ (2 * j)) v = ((J ^ j) v.1, (J ^ j) v.2) := by
  induction j generalizing v with
  | zero => rfl
  | succ j ih =>
    have h : 2 * (j + 1) = 2 * j + 2 := by omega
    rw [h, pow_add]
    change (twist J ^ (2 * j)) (J v.1, J v.2) = _
    rw [ih, pow_succ]
    rfl

theorem twist_cyclotomic (J : AddMonoid.End A) (k : ℕ)
    (hJ : J ^ (2 ^ k) = -1) : twist J ^ (2 ^ (k + 1)) = -1 := by
  apply DFunLike.ext
  intro v
  rw [pow_succ, Nat.mul_comm, twist_power_even, hJ]
  rfl

def productEnergy (E : IntegralEnergy A) : IntegralEnergy (A × A) where
  value v := E.value v.1 + E.value v.2
  at_zero := by simp [E.at_zero]
  positive v hv := by
    by_cases h1 : v.1 = 0
    · have h2 : v.2 ≠ 0 := by
        intro h2
        exact hv (Prod.ext h1 h2)
      have hp := E.positive v.2 h2
      omega
    · have hp := E.positive v.1 h1
      omega
  double v := by
    change E.value (v.1 + v.1) + E.value (v.2 + v.2) = _
    rw [E.double, E.double]
    omega

theorem twist_isometry (E : IntegralEnergy A) (J : AddMonoid.End A)
    (hJ : ∀ x, E.value (J x) = E.value x) (v : A × A) :
    (productEnergy E).value (twist J v) = (productEnergy E).value v := by
  change E.value (J v.2) + E.value v.1 = E.value v.1 + E.value v.2
  rw [hJ]
  omega

theorem lift_shortest (E : IntegralEnergy A) {v : A} (hv : E.IsShortest v) :
    (productEnergy E).IsShortest (v, 0) := by
  refine ⟨fun h => hv.1 (congrArg Prod.fst h), ?_⟩
  intro w hw
  change E.value v + E.value 0 ≤ E.value w.1 + E.value w.2
  rw [E.at_zero, Nat.add_zero]
  by_cases h1 : w.1 = 0
  · have h2 : w.2 ≠ 0 := fun h => hw (Prod.ext h1 h)
    exact (hv.2 w.2 h2).trans (Nat.le_add_left _ _)
  · exact (hv.2 w.1 h1).trans (Nat.le_add_right _ _)

/-- Either nonzero component of a shortest lifted vector solves the original SVP. -/
theorem recover_shortest (E : IntegralEnergy A) {v : A × A}
    (hv : (productEnergy E).IsShortest v) :
    (v.1 ≠ 0 → E.IsShortest v.1) ∧ (v.2 ≠ 0 → E.IsShortest v.2) := by
  constructor
  · intro h1
    refine ⟨h1, ?_⟩
    intro w hw
    have he := hv.2 (w, 0) (fun h => hw (congrArg Prod.fst h))
    change E.value v.1 + E.value v.2 ≤ E.value w + E.value 0 at he
    rw [E.at_zero, Nat.add_zero] at he
    omega
  · intro h2
    refine ⟨h2, ?_⟩
    intro w hw
    have he := hv.2 (w, 0) (fun h => hw (congrArg Prod.fst h))
    change E.value v.1 + E.value v.2 ≤ E.value w + E.value 0 at he
    rw [E.at_zero, Nat.add_zero] at he
    omega

theorem shortest_has_one_component (E : IntegralEnergy A) {v : A × A}
    (hv : (productEnergy E).IsShortest v) : v.1 = 0 ∨ v.2 = 0 := by
  by_cases h1 : v.1 = 0
  · exact Or.inl h1
  · right
    by_contra h2
    have hp := E.positive v.2 h2
    have he := hv.2 (v.1, 0) (fun h => h1 (congrArg Prod.fst h))
    change E.value v.1 + E.value v.2 ≤ E.value v.1 + E.value 0 at he
    rw [E.at_zero, Nat.add_zero] at he
    omega

end Rumor.ScalarLift
