import Mathlib.Algebra.Group.Subgroup.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith

/-! Energy comparisons for a gauged involution and a split lattice. -/

namespace Rumor.ArtificialSymmetryCut

/-- At any phase for which both comparison vectors are feasible and nonzero,
shortestness bounds the absolute cross term. Here their energies are
`(E + F ± 2*c)/2`, with `E` the energy of the shortest vector. -/
theorem shortest_phase_cut {E F c : ℝ}
    (hplus : E ≤ (E + F + 2*c)/2) (hminus : E ≤ (E + F - 2*c)/2) :
    2 * |c| ≤ F - E := by
  rcases le_total 0 c with hc | hc
  · rw [abs_of_nonneg hc]
    linarith
  · rw [abs_of_nonpos hc]
    linarith

/-- A cross-term bound on the two summands implies the averaged energy bound. -/
theorem split_energy_bound {A B c : ℝ} (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hc : |2*c| ≤ Real.sqrt (A*B)) :
    A + B ≤ 2 * (A + B + 2*c) := by
  have hgeom : 2 * Real.sqrt (A*B) ≤ A + B := by
    rw [Real.sqrt_mul hA]
    nlinarith [sq_nonneg (Real.sqrt A - Real.sqrt B),
      Real.sq_sqrt hA, Real.sq_sqrt hB]
  have hneg := (abs_le.mp hc).1
  linarith

theorem min_summand_le {A B E : ℝ} (h : A + B ≤ 2 * E) : min A B ≤ E := by
  rcases le_total A B with hab | hba
  · rw [min_eq_left hab]
    linarith
  · rw [min_eq_right hba]
    linarith

/-- At every threshold a nonzero vector in the split lattice can be replaced
by a nonzero pure summand. Zero summands are handled separately so that a
minimum of the two numerical energies never selects the zero vector. -/
theorem split_pure_iff {V : Type*} [AddCommGroup V] (U W : AddSubgroup V)
    (q : V → ℝ) (h : ∀ u ∈ U, ∀ w ∈ W, q u + q w ≤ 2 * q (u+w)) (T : ℝ) :
    (∃ u ∈ U, ∃ w ∈ W, u+w ≠ 0 ∧ q (u+w) ≤ T) ↔
      ∃ v, (v ∈ U ∨ v ∈ W) ∧ v ≠ 0 ∧ q v ≤ T := by
  constructor
  · rintro ⟨u, hu, w, hw, hn, hT⟩
    by_cases huz : u = 0
    · subst u
      exact ⟨w, Or.inr hw, by simpa using hn, by simpa using hT⟩
    by_cases hwz : w = 0
    · subst w
      exact ⟨u, Or.inl hu, by simpa using hn, by simpa using hT⟩
    have hmin := (min_summand_le (h u hu w hw)).trans hT
    rcases min_le_iff.mp hmin with hl | hr
    · exact ⟨u, Or.inl hu, huz, hl⟩
    · exact ⟨w, Or.inr hw, hwz, hr⟩
  · rintro ⟨v, hv | hv, hn, hT⟩
    · exact ⟨v, hv, 0, W.zero_mem, by simpa using hn, by simpa using hT⟩
    · exact ⟨0, U.zero_mem, v, hv, by simpa using hn, by simpa using hT⟩

/-- The additive group is the lattice, so each projection and its complement
give feasible outputs. For a shortest vector mixed in every split, a convex
mean bound forces *both* outputs of every positive-weight split to tie.
In particular there is a nonzero shortest vector fixed by a chosen projection. -/
theorem shortest_projection_pool {V ι : Type*} [AddCommGroup V] [Fintype ι]
    (q : V → ℝ) (x : V) (hshort : ∀ y, y ≠ 0 → q x ≤ q y)
    (p : ι → V →+ V) (hproj : ∀ i y, p i (p i y) = p i y)
    (hmixed : ∀ i, p i x ≠ 0 ∧ p i x ≠ x)
    (w : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hsum : ∑ i, w i = 1)
    (hmean : ∑ i, w i * (q (p i x) + q (x - p i x)) ≤ 2 * q x) :
    (∀ i, 0 < w i → q (p i x) = q x ∧ q (x - p i x) = q x) ∧
      ∃ i, 0 < w i ∧ ∃ y : V, y ≠ 0 ∧ p i y = y ∧ q y = q x := by
  have hlo (i : ι) := hshort _ (hmixed i).1
  have hhi (i : ι) := hshort _ (sub_ne_zero.mpr (hmixed i).2.symm)
  let gap (i : ι) := q (p i x) + q (x - p i x) - 2 * q x
  have hgap (i : ι) : 0 ≤ gap i := by
    dsimp [gap]
    linarith [hlo i, hhi i]
  have htotal : ∑ i, w i * gap i ≤ 0 := by
    simp only [gap, mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, hsum, one_mul]
    linarith
  have htie (i : ι) (hi : 0 < w i) : q (p i x) = q x ∧ q (x - p i x) = q x := by
    have hsingle := Finset.single_le_sum (fun j _ => mul_nonneg (hw j) (hgap j))
      (Finset.mem_univ i)
    have hz : gap i = 0 := by
      by_contra h
      exact (not_lt_of_ge (hsingle.trans htotal)) (mul_pos hi (lt_of_le_of_ne (hgap i) (Ne.symm h)))
    dsimp [gap] at hz
    constructor <;> linarith [hlo i, hhi i]
  obtain ⟨i, _, hi⟩ := (Finset.sum_pos_iff_of_nonneg (fun j _ => hw j)).mp
    (show 0 < ∑ j, w j by rw [hsum]; exact zero_lt_one)
  exact ⟨htie, i, hi, p i x, (hmixed i).1, hproj i x, (htie i hi).1⟩

/-- An integer lies on or outside the interval between consecutive integers. -/
theorem consecutive_integer_product (z k : ℤ) : 0 ≤ (z - k) * (z - k - 1) := by
  by_cases h : z ≤ k
  · exact mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
  · exact mul_nonneg (by omega) (by omega)

/-- The lifted consecutive-integer inequality gives a lower bound on variance. -/
theorem variance_lower_bound {v frac : ℝ} (h : 0 ≤ v + frac * (frac - 1)) :
    frac * (1 - frac) ≤ v := by
  linarith

#print axioms shortest_phase_cut
#print axioms split_energy_bound
#print axioms min_summand_le
#print axioms split_pure_iff
#print axioms shortest_projection_pool
#print axioms consecutive_integer_product
#print axioms variance_lower_bound

end Rumor.ArtificialSymmetryCut
