import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Int.Basic
import Mathlib.Logic.Function.Iterate

/-!
The universal target, specified independently of the experimental descent.

An integral lattice is given by an integral positive-definite Gram matrix G.
An integral G-isometry J with J^(2^k)=-I equips it with an R_k-action, where
R_k = Z[X]/(X^(2^k)+1). Its Z-rank is r*2^k, hence its R_k-rank is r.
This allows nonfree R_k-modules and general invariant integral metrics.

Only a mathematical problem specification is formalized here. There is no
quantum circuit model or claimed uniform quantum complexity theorem in this file.
-/

namespace Rumor.Problem

abbrev Vector (d : ℕ) := Fin d → ℤ
abbrev Matrix (d : ℕ) := Fin d → Fin d → ℤ

def applyMatrix {d : ℕ} (m : Matrix d) (v : Vector d) : Vector d :=
  fun i => ∑ j, m i j * v j

def quadraticForm {d : ℕ} (g : Matrix d) (v : Vector d) : ℤ :=
  ∑ i, v i * applyMatrix g v i

structure IntegralCyclotomicLattice (k r : ℕ) where
  gram : Matrix (r * 2 ^ k)
  action : Matrix (r * 2 ^ k)
  symmetric : ∀ i j, gram i j = gram j i
  positive : ∀ v, v ≠ 0 → 0 < quadraticForm gram v
  isometry : ∀ v, quadraticForm gram (applyMatrix action v) = quadraticForm gram v
  cyclotomic : ∀ v, ((applyMatrix action)^[2 ^ k]) v = -v

def IsShortest {k r : ℕ} (L : IntegralCyclotomicLattice k r)
    (v : Vector (r * 2 ^ k)) : Prop :=
  v ≠ 0 ∧ ∀ w, w ≠ 0 → quadraticForm L.gram v ≤ quadraticForm L.gram w

def integerBits (a : ℤ) : ℕ := 2 + Nat.log2 (a.natAbs + 1)

def inputBits {k r : ℕ} (L : IntegralCyclotomicLattice k r) : ℕ :=
  1 + Nat.log2 (k + 1) + Nat.log2 (r + 1) +
    ∑ i, ∑ j, (integerBits (L.gram i j) + integerBits (L.action i j))

/-- The required correctness specification. No inhabitant is asserted. -/
def UniversalExactSVPSpec
    (solve : (k r : ℕ) → IntegralCyclotomicLattice k r → Vector (r * 2 ^ k)) : Prop :=
  ∀ k r, 0 < r → ∀ L, IsShortest L (solve k r L)

end Rumor.Problem
