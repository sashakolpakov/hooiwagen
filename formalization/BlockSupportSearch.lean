import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-! Energy-certified support search.  These theorems prove the pruning and
incumbent logic and the graph embedding algebra. They do not postulate a
shortening algorithm, an exact-SVP oracle, or a complexity bound. -/

namespace Rumor.BlockSupportSearch

open scoped BigOperators

section Support

variable {ι : Type*} [Fintype ι]

/-- Every active block pays its actual coarse minimum. -/
theorem support_card_mul_le_energy (active : Finset ι) (energy : ι → ℕ) (mu : ℕ)
    (hblock : ∀ i ∈ active, mu ≤ energy i) :
    active.card * mu ≤ ∑ i, energy i := by
  calc
    active.card * mu = ∑ _i ∈ active, mu := by simp
    _ ≤ ∑ i ∈ active, energy i := Finset.sum_le_sum hblock
    _ ≤ ∑ i, energy i := Finset.sum_le_sum_of_subset_of_nonneg
      (Finset.subset_univ _) (fun _ _ _ => Nat.zero_le _)

/-- Only strict improvements must be searched; ties may retain the incumbent. -/
theorem improving_support_bound (active : Finset ι) (energy : ι → ℕ) (mu U : ℕ)
    (hmu : 0 < mu) (hblock : ∀ i ∈ active, mu ≤ energy i)
    (himproves : (∑ i, energy i) < U) :
    active.card ≤ (U - 1) / mu := by
  apply (Nat.le_div_iff_mul_le hmu).2
  exact (support_card_mul_le_energy active energy mu hblock).trans
    (Nat.le_pred_of_lt himproves)

/-- In particular the one-block competitor `t^2 * mu` limits the support. -/
theorem scaled_incumbent_support (active : Finset ι) (energy : ι → ℕ) (mu t : ℕ)
    (hblock : ∀ i ∈ active, mu ≤ energy i)
    (himproves : (∑ i, energy i) < t ^ 2 * mu) :
    active.card < t ^ 2 := by
  by_contra hnot
  have hcard : t ^ 2 ≤ active.card := le_of_not_gt hnot
  have hbound := (Nat.mul_le_mul_right mu hcard).trans
    (support_card_mul_le_energy active energy mu hblock)
  exact (not_lt_of_ge hbound) himproves

end Support

/-- Searching all supports that can strictly improve a retained incumbent
is a complete exact minimization procedure, including ties at its value. -/
theorem retaining_incumbent_is_exact {X ι : Type*}
    (valid : X → Prop) (q : X → ℕ) (support : X → Finset ι) (mu U : ℕ)
    (hmu : 0 < mu)
    (hlower : ∀ x, valid x → (support x).card * mu ≤ q x)
    (incumbent : X) (_hinc : valid incumbent) (hU : q incumbent = U)
    (best : X) (hbest : valid best) (hkeep : q best ≤ q incumbent)
    (hsearched : ∀ x, valid x → (support x).card ≤ (U - 1) / mu → q best ≤ q x) :
    valid best ∧ ∀ x, valid x → q best ≤ q x := by
  refine ⟨hbest, ?_⟩
  intro x hx
  by_cases hlow : q x < U
  · apply hsearched x hx
    apply (Nat.le_div_iff_mul_le hmu).2
    exact (hlower x hx).trans (Nat.le_pred_of_lt hlow)
  · exact (hkeep.trans_eq hU).trans (le_of_not_gt hlow)

section GraphAlgebra

variable {R S ρ κ : Type*} [CommRing R] [CommRing S] [Fintype ρ]

/-- A coarse graph vector, multiplied by `t` and placed at scalar position
`c`, satisfies the full modulus `t*q0`. The residual matrix may be arbitrary. -/
theorem one_block_multiple_graph
    (f : S →+* R) (A T : κ → ρ → R) (A0 : κ → ρ → S)
    (x : ρ → S) (e z : κ → S) (q0 t : S) (c : R)
    (hA : ∀ j l, A j l = f (A0 j l) + f q0 * T j l)
    (hcoarse : ∀ j, e j - ∑ l, A0 j l * x l = q0 * z j) :
    ∀ j, f (t * q0) ∣
      f t * c * f (e j) - ∑ l, A j l * (f t * c * f (x l)) := by
  intro j
  have hc : f (e j) - ∑ l, f (A0 j l) * f (x l) = f q0 * f (z j) := by
    simpa only [map_sub, map_sum, map_mul] using congrArg f (hcoarse j)
  have hsum : (∑ l, A j l * (f t * c * f (x l))) =
      f t * c * (∑ l, f (A0 j l) * f (x l)) +
        (f t * f q0) * ∑ l, T j l * c * f (x l) := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro l _
    rw [hA j l]
    ring
  refine ⟨c * f (z j) - ∑ l, T j l * c * f (x l), ?_⟩
  rw [hsum, map_mul]
  calc
    _ = f t * c * (f (e j) - ∑ l, f (A0 j l) * f (x l)) -
        (f t * f q0) * ∑ l, T j l * c * f (x l) := by ring
    _ = _ := by rw [hc]; ring

/-- The one-block construction has exactly the expected squared energy. -/
theorem single_block_scaled_energy {ι : Type*} [Fintype ι] [DecidableEq ι]
    (j : ι) (v : ρ → R) (t : R) :
    (∑ i, ∑ a, (if i = j then t * v a else 0) ^ 2) = t ^ 2 * ∑ a, (v a) ^ 2 := by
  classical
  have hlocal (i : ι) : (∑ a, (if i = j then t * v a else 0) ^ 2) =
      if i = j then t ^ 2 * ∑ a, (v a) ^ 2 else 0 := by
    by_cases hi : i = j
    · simp [hi, mul_pow, Finset.mul_sum]
    · simp [hi]
  simp_rw [hlocal]
  simp

end GraphAlgebra

#print axioms support_card_mul_le_energy
#print axioms improving_support_bound
#print axioms scaled_incumbent_support
#print axioms retaining_incumbent_is_exact
#print axioms one_block_multiple_graph
#print axioms single_block_scaled_energy

end Rumor.BlockSupportSearch
