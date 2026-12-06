import Mathlib.Data.Rat.Defs
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
Fresh independently sampled secrets cannot be treated as repeated copies of
one hidden secret. This exact density-entry calculation uses the actual first
phase-tower Gray permutation and a symmetric Gibbs law on {-1,0,1}.
-/

namespace Rumor.ReplicaConsistency

def secret (i : Fin 3) : ℤ := if i = 0 then -1 else if i = 1 then 0 else 1

def probability (t : ℚ) (i : Fin 3) : ℚ :=
  if i = 1 then 1 / (1 + 2 * t) else t / (1 + 2 * t)

/-- Real part of the fourth-root phase i^a. -/
def realPhase (a : ℤ) : ℚ := if a % 4 = 0 then 1 else if a % 4 = 2 then -1 else 0

/-- Output matrix entry (1,3) from two independently drawn Gibbs secrets,
conditional on the known Fourier labels y=z=1. -/
def independentEntry (t : ℚ) : ℚ :=
  (∑ i : Fin 3, ∑ j : Fin 3,
    probability t i * probability t j * realPhase (secret j - secret i)) / 4

/-- The same entry if one Gibbs secret is shared by both input copies. -/
def sharedEntry (t : ℚ) : ℚ :=
  (∑ i : Fin 3, probability t i * realPhase (secret i - secret i)) / 4

theorem independent_formula (t : ℚ) (ht : 1 + 2 * t ≠ 0) :
    independentEntry t = 1 / (4 * (1 + 2 * t) ^ 2) := by
  have ht' : 1 + t * 2 ≠ 0 := by simpa only [mul_comm t 2] using ht
  simp [independentEntry, probability, realPhase, secret, Fin.sum_univ_succ]
  field_simp [ht']

theorem shared_formula (t : ℚ) (ht : 1 + 2 * t ≠ 0) : sharedEntry t = 1 / 4 := by
  have ht' : 1 + t * 2 ≠ 0 := by simpa only [mul_comm t 2] using ht
  simp [sharedEntry, probability, realPhase, secret, Fin.sum_univ_succ]
  field_simp [ht']
  ring

theorem independent_at_half : independentEntry (1 / 2) = 1 / 16 := by decide +kernel
theorem shared_at_half : sharedEntry (1 / 2) = 1 / 4 := by decide +kernel

theorem independent_ne_shared : independentEntry (1 / 2) ≠ sharedEntry (1 / 2) := by
  rw [independent_at_half, shared_at_half]
  decide +kernel

end Rumor.ReplicaConsistency
