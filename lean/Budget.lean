import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Rumor

/-- Restriction of scalars doubles the rank at every quadratic descent. -/
def restrictedRank (r : ℕ) : ℕ → ℕ
  | 0 => r
  | k + 1 => 2 * restrictedRank r k

theorem restrictedRank_eq (r k : ℕ) : restrictedRank r k = 2 ^ k * r := by
  induction k with
  | zero => simp [restrictedRank]
  | succ k ih => rw [restrictedRank, ih, pow_succ]; ring

/-- A uniform branching bound b and per-node cost p give this exact tree bound.
The rank and bit-length parameters must be included when instantiating b and p. -/
def treeBudget (b p : ℕ) : ℕ → ℕ
  | 0 => p
  | k + 1 => p + b * treeBudget b p k

theorem treeBudget_le (b p k : ℕ) : treeBudget b p k ≤ p * (b + 1) ^ k := by
  induction k with
  | zero => simp [treeBudget]
  | succ k ih =>
    rw [treeBudget, pow_succ]
    have hpow : 1 ≤ (b + 1) ^ k := Nat.one_le_pow k (b + 1) (by omega)
    nlinarith [Nat.mul_le_mul_left b ih, Nat.mul_le_mul_left p hpow]

end Rumor
