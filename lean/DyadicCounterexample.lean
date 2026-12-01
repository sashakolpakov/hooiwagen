import DyadicCounterexampleData
import Problem
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Ring

/-!
An integral rank-one Z[zeta_32]-lattice with minimum 10. Every shortest vector
vanishes at 19 or 46 modulo 97. These are primitive 32nd roots modulo 97;
dyadic units vanish at neither. Exact enumeration is checked by the kernel.
-/

namespace Rumor.DyadicCounterexample

open ExactEnumeration

set_option maxRecDepth 100000
set_option maxHeartbeats 0

abbrev Vec := Fin 16 → ℤ

def coordinates (v : Vec) : List ℤ :=
  [v 0, v 1, v 2, v 3, v 4, v 5, v 6, v 7,
   v 8, v 9, v 10, v 11, v 12, v 13, v 14, v 15]

def q (v : Vec) : ℤ := quadratic (coordinates v)

def shift (v : Vec) : Vec := fun i =>
  if i.val = 0 then -v 15 else v ⟨i.val - 1, by omega⟩

theorem squares_eq (v : Vec) :
    energy form [] (coordinates v).reverse = scale * q v := by
  simp [form, coordinates, energy, linear, dot, q, quadratic, gram, scale]
  ring

theorem scale_positive : 0 < scale := by decide +kernel

theorem coordinates_zero (v : Vec) : (∀ x ∈ coordinates v, x = 0) ↔ v = 0 := by
  constructor
  · intro h
    funext i
    fin_cases i <;> apply h <;> simp [coordinates]
  · intro h
    subst v
    simp [coordinates]

theorem bounded_character (v : Vec) (hv : q v ≤ 10) :
    v = 0 ∨ (q v = 10 ∧
      (evaluate 19 (coordinates v) % 97 = 0 ∨ evaluate 46 (coordinates v) % 97 = 0)) := by
  have he : energy form [] (coordinates v).reverse ≤ 10 * scale := by
    rw [squares_eq]
    nlinarith [scale_positive]
  have hc := check_sound good form form_nonnegative [] (coordinates v).reverse
    (10 * scale) certificate (by rfl) he certificate_checked
  have hg : good (coordinates v) = true := by simpa using hc
  simpa only [good, decide_eq_true_eq, coordinates_zero, q] using hg

theorem exact_lower_bound (v : Vec) (hv : v ≠ 0) : 10 ≤ q v := by
  by_cases h : q v ≤ 10
  · obtain hzero | ⟨he, _⟩ := bounded_character v h
    · exact False.elim (hv hzero)
    · omega
  · omega

theorem positive (v : Vec) (hv : v ≠ 0) : 0 < q v := by
  have := exact_lower_bound v hv
  omega

def witness : Vec := fun i =>
  if i.val = 0 then 1 else if i.val = 1 then -1 else if i.val = 3 then 1 else 0

theorem witness_nonzero : witness ≠ 0 := by
  intro h
  have := congrFun h 0
  norm_num [witness] at this

theorem witness_energy : q witness = 10 := by decide +kernel

theorem witness_shortest :
    witness ≠ 0 ∧ ∀ v : Vec, v ≠ 0 → q witness ≤ q v := by
  refine ⟨witness_nonzero, ?_⟩
  intro v hv
  rw [witness_energy]
  exact exact_lower_bound v hv

theorem shift_isometry (v : Vec) : q (shift v) = q v := by
  simp [q, quadratic, gram, coordinates, shift, dot]
  ring

theorem shift_cyclotomic (v : Vec) : (shift^[16]) v = -v := by
  funext i
  fin_cases i <;> rfl

def gramMatrix : Problem.Matrix 16 := fun i j => (gram[i.val]?.getD [])[j.val]?.getD 0

def actionMatrix : Problem.Matrix 16 := fun i j =>
  if i.val = 0 ∧ j.val = 15 then -1 else if i.val = j.val + 1 then 1 else 0

theorem q_matrix (v : Vec) : q v = Problem.quadraticForm gramMatrix v := by
  simp [q, quadratic, gram, coordinates, dot, Problem.quadraticForm,
    Problem.applyMatrix, Fin.sum_univ_succ, gramMatrix]

theorem action_apply (v : Vec) : Problem.applyMatrix actionMatrix v = shift v := by
  funext i
  fin_cases i <;> simp [Problem.applyMatrix, actionMatrix, shift, Fin.sum_univ_succ]

def lattice : Problem.IntegralCyclotomicLattice 4 1 where
  gram := gramMatrix
  action := actionMatrix
  symmetric := by decide +kernel
  positive := by
    intro v hv
    rw [← q_matrix]
    exact positive v hv
  isometry := by
    intro v
    rw [← q_matrix, ← q_matrix, action_apply]
    exact shift_isometry v
  cyclotomic := by
    intro v
    change ((Problem.applyMatrix actionMatrix)^[16]) v = -v
    have he : Problem.applyMatrix actionMatrix = shift := funext action_apply
    rw [he]
    exact shift_cyclotomic v

theorem original_model_shortest : Problem.IsShortest lattice witness := by
  refine ⟨witness_nonzero, ?_⟩
  intro v hv
  change Problem.quadraticForm gramMatrix witness ≤ Problem.quadraticForm gramMatrix v
  rw [← q_matrix, ← q_matrix]
  exact witness_shortest.2 v hv

theorem roots_mod97 :
    (19 : ℤ) ^ 16 % 97 = 96 ∧ (46 : ℤ) ^ 16 % 97 = 96 := by decide +kernel

def DyadicallyInvertible (v : Vec) : Prop :=
  evaluate 19 (coordinates v) % 97 ≠ 0 ∧ evaluate 46 (coordinates v) % 97 ≠ 0

theorem dyadic_character_lower_bound (v : Vec) (hv : DyadicallyInvertible v) :
    11 ≤ q v := by
  by_contra! h
  obtain hz | ⟨_, he | he⟩ := bounded_character v (by omega)
  · subst v
    simp [DyadicallyInvertible, evaluate, coordinates] at hv
  · exact hv.1 he
  · exact hv.2 he

theorem shortest_not_dyadically_invertible (v : Vec)
    (hv : Problem.IsShortest lattice v) : ¬ DyadicallyInvertible v := by
  intro hd
  have hm := hv.2 witness witness_nonzero
  change Problem.quadraticForm gramMatrix v ≤ Problem.quadraticForm gramMatrix witness at hm
  rw [← q_matrix, ← q_matrix, witness_energy] at hm
  have := dyadic_character_lower_bound v hd
  omega

end Rumor.DyadicCounterexample
