import CoherentPhaseTower
import RamifiedProblem
import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
The deterministic phase lift instantiated for every original (G,J) input.
Labels use the canonical dual pairing, with transpose J as their computable
action. No invertibility assumption on G modulo a coefficient modulus is used.
The actual hidden-optimum sample factory remains outside the construction.
-/

namespace Rumor.Problem

def dualPair {d : ℕ} (y x : Vector d) : ℤ := ∑ i, y i * x i

def transposeEnd {d : ℕ} (M : Matrix d) : AddMonoid.End (Vector d) where
  toFun y := fun i => ∑ j, M j i * y j
  map_zero' := by funext i; simp
  map_add' y z := by
    funext i
    simp [mul_add, Finset.sum_add_distrib]

theorem dualPair_add {d : ℕ} (y x z : Vector d) :
    dualPair y (x + z) = dualPair y x + dualPair y z := by
  simp [dualPair, mul_add, Finset.sum_add_distrib]

theorem dualPair_adjoint {d : ℕ} (M : Matrix d) (y x : Vector d) :
    dualPair y (applyMatrix M x) = dualPair (transposeEnd M y) x := by
  change (∑ i, y i * ∑ j, M i j * x j) = (∑ i, (∑ j, M j i * y j) * x i)
  simp only [Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem dualPair_ext {d : ℕ} (y z : Vector d)
    (h : ∀ x, dualPair y x = dualPair z x) : y = z := by
  funext i
  have hh := h (fun j => if j = i then 1 else 0)
  simpa [dualPair] using hh

namespace IntegralCyclotomicLattice

variable {k r : ℕ} (L : IntegralCyclotomicLattice k r)

theorem actionEnd_periodic : L.actionEnd ^ (2 ^ (k + 1)) = 1 := by
  rw [pow_succ, pow_mul, L.actionEnd_cyclotomic]
  apply DFunLike.ext
  intro v
  change -(-v) = v
  exact neg_neg v

theorem dualAction_periodic : transposeEnd L.action ^ (2 ^ (k + 1)) = 1 := by
  apply DFunLike.ext
  intro y
  apply dualPair_ext
  intro x
  have hp := CoherentPhaseTower.pairing_power dualPair L.actionEnd
    (transposeEnd L.action) (dualPair_adjoint L.action) (2 ^ (k + 1)) y x
  rw [L.actionEnd_periodic] at hp
  exact hp.symm

def phaseLabelEquiv (a : Fin (2 ^ k)) :
    (Vector (r * 2 ^ k) × Vector (r * 2 ^ k)) ≃
      (Vector (r * 2 ^ k) × Vector (r * 2 ^ k)) :=
  CoherentPhaseTower.shiftedLabelEquiv
    (CoherentPhaseTower.cyclicPowerEquiv (transposeEnd L.action) (2 ^ (k + 1))
      L.dualAction_periodic (2 * a.val) (by have := a.isLt; rw [pow_succ]; omega))

theorem phaseLabelEquiv_apply (a : Fin (2 ^ k)) (y z : Vector (r * 2 ^ k)) :
    L.phaseLabelEquiv a (y, z) = ((transposeEnd L.action ^ (2 * a.val)) z, y) := rfl

theorem geometric_full_turn (s : Vector (r * 2 ^ k)) :
    PhaseTower.geometric L.actionEnd (2 ^ (k + 1)) s = 0 := by
  have he : 2 ^ (k + 1) = 2 * 2 ^ k := by rw [pow_succ, Nat.mul_comm]
  rw [he]
  exact PhaseTower.geometric_full_turn L.actionEnd (2 ^ k) L.actionEnd_cyclotomic s

theorem phase_lift_even (y z s : Vector (r * 2 ^ k))
    (b : Fin (2 ^ (k + 1))) (a : Fin (2 ^ k)) :
    dualPair y (PhaseTower.geometric L.actionEnd b.val s) +
      dualPair z (PhaseTower.geometric L.actionEnd
        ((b.val + 2 * a.val) % (2 ^ (k + 1))) s) =
    dualPair z (PhaseTower.geometric L.actionEnd (2 * a.val) s) +
      PhaseTower.productPairing dualPair (L.phaseLabelEquiv a (y, z))
        (PhaseTower.geometric (ScalarLift.twist L.actionEnd) (2 * b.val) (s, 0)) := by
  exact CoherentPhaseTower.phase_even_with_offset dualPair dualPair_add
    L.actionEnd (transposeEnd L.action) (dualPair_adjoint L.action)
    y z s (2 ^ (k + 1)) b.val (2 * a.val) (L.geometric_full_turn s) b.isLt
    (by have := a.isLt; rw [pow_succ]; omega)

theorem phase_lift_odd (y z s : Vector (r * 2 ^ k))
    (b : Fin (2 ^ (k + 1))) (a : Fin (2 ^ k)) :
    dualPair y (PhaseTower.geometric L.actionEnd b.val s) +
      dualPair z (PhaseTower.geometric L.actionEnd
        ((b.val + 2 * a.val + 1) % (2 ^ (k + 1))) s) =
    dualPair z (PhaseTower.geometric L.actionEnd (2 * a.val) s) +
      PhaseTower.productPairing dualPair (L.phaseLabelEquiv a (y, z))
        (PhaseTower.geometric (ScalarLift.twist L.actionEnd) (2 * b.val + 1) (s, 0)) := by
  exact CoherentPhaseTower.phase_odd_with_offset dualPair dualPair_add
    L.actionEnd (transposeEnd L.action) (dualPair_adjoint L.action)
    y z s (2 ^ (k + 1)) b.val (2 * a.val) (L.geometric_full_turn s) b.isLt
    (by have := a.isLt; rw [pow_succ]; omega)

theorem phase_lift_shortest (s : Vector (r * 2 ^ k)) (hs : IsShortest L s) :
    (ScalarLift.productEnergy L.integralEnergy).IsShortest (s, 0) :=
  ScalarLift.lift_shortest L.integralEnergy ((L.integralEnergy_shortest_iff s).mpr hs)

theorem phase_lift_cyclotomic :
    ScalarLift.twist L.actionEnd ^ (2 ^ (k + 1)) = -1 :=
  ScalarLift.twist_cyclotomic L.actionEnd k L.actionEnd_cyclotomic

end IntegralCyclotomicLattice
end Rumor.Problem
