import Ramified
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
Exact SVP reduction for finitely many identical orthogonal blocks.
The input to the reduction must provide the actual orthogonal metric and point
set. A Fourier diagonalization over a field alone does not provide them.
-/

namespace Rumor.OrthogonalBlocks

open Rumor.Ramified

variable {A : Type*} [AddCommGroup A]

def insert {b : ℕ} (i : Fin b) (v : A) : Fin b → A :=
  fun j => if j = i then v else 0

def blocks (E : IntegralEnergy A) (b : ℕ) : IntegralEnergy (Fin b → A) where
  value v := ∑ i, E.value (v i)
  at_zero := by simp [E.at_zero]
  positive v hv := by
    have hsome : ∃ i, v i ≠ 0 := by
      by_contra! h
      exact hv (funext h)
    obtain ⟨i, hi⟩ := hsome
    have hp := E.positive (v i) hi
    have hle : E.value (v i) ≤ ∑ j, E.value (v j) :=
      Finset.single_le_sum (fun j _ => Nat.zero_le (E.value (v j))) (Finset.mem_univ i)
    omega
  double v := by
    change (∑ i, E.value (v i + v i)) = 4 * ∑ i, E.value (v i)
    simp only [E.double, Finset.mul_sum]

theorem insert_value (E : IntegralEnergy A) {b : ℕ} (i : Fin b) (v : A) :
    (blocks E b).value (insert i v) = E.value v := by
  simp [blocks, insert, apply_ite, E.at_zero]

theorem insert_nonzero {b : ℕ} (i : Fin b) {v : A} (hv : v ≠ 0) : insert i v ≠ 0 := by
  intro h
  have hi := congrFun h i
  exact hv (by simpa [insert] using hi)

theorem lift_shortest (E : IntegralEnergy A) {b : ℕ} (i : Fin b) {v : A}
    (hv : E.IsShortest v) : (blocks E b).IsShortest (insert i v) := by
  refine ⟨insert_nonzero i hv.1, ?_⟩
  intro w hw
  rw [insert_value]
  have hsome : ∃ j, w j ≠ 0 := by
    by_contra! h
    exact hw (funext h)
  obtain ⟨j, hj⟩ := hsome
  have hle : E.value (w j) ≤ (blocks E b).value w :=
    Finset.single_le_sum (fun l _ => Nat.zero_le (E.value (w l))) (Finset.mem_univ j)
  exact (hv.2 (w j) hj).trans hle

theorem recover_shortest (E : IntegralEnergy A) {b : ℕ} {v : Fin b → A}
    (hv : (blocks E b).IsShortest v) (i : Fin b) (hi : v i ≠ 0) :
    E.IsShortest (v i) := by
  refine ⟨hi, ?_⟩
  intro w hw
  have hb := hv.2 (insert i w) (insert_nonzero i hw)
  rw [insert_value] at hb
  have hle : E.value (v i) ≤ (blocks E b).value v :=
    Finset.single_le_sum (fun j _ => Nat.zero_le (E.value (v j))) (Finset.mem_univ i)
  exact hle.trans hb

end Rumor.OrthogonalBlocks
