import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The integer energy transfer for a dyadic graph lift.  The source and
target types may be the actual original and graph lattices.  The arithmetic
construction of their checks is separate; no field-linear algorithm is an axiom. -/

namespace Rumor.DyadicGraphLift

open scoped BigOperators

theorem quotient_of_energy_band {scale q value : ℕ}
    (hlo : scale * q ≤ value) (hhi : value < scale * (q + 1)) :
    value / scale = q := by
  exact Nat.div_eq_of_lt_le (by simpa only [Nat.mul_comm] using hlo)
    (by simpa only [Nat.mul_comm] using hhi)

theorem energy_le_of_strict_upper {scale a b value : ℕ}
    (hlo : scale * a ≤ value) (hhi : value < scale * (b + 1)) : a ≤ b := by
  by_contra hnot
  have hba : b + 1 ≤ a := Nat.succ_le_iff.mpr (lt_of_not_ge hnot)
  exact (not_lt_of_ge (Nat.mul_le_mul_left scale hba)) (hlo.trans_lt hhi)

/-- The computable `C^2 * B < s^2` budget supplies the strict integral band. -/
theorem canonical_graph_energy_band (s C B q error : ℕ)
    (hq : q ≤ B) (herror : error ≤ C ^ 2 * q) (hmargin : C ^ 2 * B < s ^ 2) :
    s ^ 2 * q ≤ s ^ 2 * q + error ∧
      s ^ 2 * q + error < s ^ 2 * (q + 1) := by
  have he : error < s ^ 2 := herror.trans_lt ((Nat.mul_le_mul_left (C ^ 2) hq).trans_lt hmargin)
  constructor
  · exact Nat.le_add_right _ _
  · nlinarith

/-- Bounded decision transfers with a strict threshold, without assuming a YES input. -/
theorem bounded_decision_iff {X Y : Type*} [Zero X] [Zero Y]
    (q : X → ℕ) (Q : Y → ℕ) (lift : X → Y) (decode : Y → X) (scale B : ℕ)
    (hcanonical : ∀ x, x ≠ 0 → q x ≤ B →
      lift x ≠ 0 ∧ Q (lift x) < scale * (q x + 1))
    (hlow : ∀ y, y ≠ 0 → Q y < scale * (B + 1) →
      decode y ≠ 0 ∧ scale * q (decode y) ≤ Q y) :
    (∃ x, x ≠ 0 ∧ q x ≤ B) ↔ ∃ y, y ≠ 0 ∧ Q y < scale * (B + 1) := by
  constructor
  · rintro ⟨x, hx, hqx⟩
    obtain ⟨hnz, henergy⟩ := hcanonical x hx hqx
    exact ⟨lift x, hnz, henergy.trans_le (Nat.mul_le_mul_left scale (Nat.add_le_add_right hqx 1))⟩
  · rintro ⟨y, hy, hQy⟩
    obtain ⟨hnz, hlo⟩ := hlow y hy hQy
    exact ⟨decode y, hnz, energy_le_of_strict_upper hlo hQy⟩

/-- A known original witness puts every graph minimizer in the faithfully
decoded range. Strict bands then recover both the original value and witness. -/
theorem graph_minimizer_decodes {X Y : Type*} [Zero X] [Zero Y]
    (q : X → ℕ) (Q : Y → ℕ) (lift : X → Y) (decode : Y → X) (scale B : ℕ)
    (hcanonical : ∀ x, x ≠ 0 → q x ≤ B →
      lift x ≠ 0 ∧ decode (lift x) = x ∧ Q (lift x) < scale * (q x + 1))
    (hlow : ∀ y, y ≠ 0 → Q y < scale * (B + 1) →
      decode y ≠ 0 ∧ lift (decode y) = y ∧ scale * q (decode y) ≤ Q y)
    (w : X) (hw : w ≠ 0) (hwB : q w ≤ B)
    (y : Y) (hy : y ≠ 0) (hmin : ∀ z, z ≠ 0 → Q y ≤ Q z) :
    decode y ≠ 0 ∧ lift (decode y) = y ∧ q (decode y) ≤ B ∧
      Q y / scale = q (decode y) ∧ ∀ x, x ≠ 0 → q (decode y) ≤ q x := by
  obtain ⟨hwnz, _, hwupper⟩ := hcanonical w hw hwB
  have hsmall : Q y < scale * (B + 1) :=
    (hmin (lift w) hwnz).trans_lt (hwupper.trans_le
      (Nat.mul_le_mul_left scale (Nat.add_le_add_right hwB 1)))
  obtain ⟨hdnz, hinverse, hlower⟩ := hlow y hy hsmall
  have hdB : q (decode y) ≤ B := energy_le_of_strict_upper hlower hsmall
  obtain ⟨hdliftnz, _, hdupper⟩ := hcanonical (decode y) hdnz hdB
  have hupper : Q y < scale * (q (decode y) + 1) :=
    (hmin (lift (decode y)) hdliftnz).trans_lt hdupper
  refine ⟨hdnz, hinverse, hdB, quotient_of_energy_band hlower hupper, ?_⟩
  intro x hx
  by_cases hxB : q x ≤ B
  · obtain ⟨hxnz, _, hxupper⟩ := hcanonical x hx hxB
    exact energy_le_of_strict_upper hlower ((hmin (lift x) hxnz).trans_lt hxupper)
  · exact hdB.trans (le_of_lt (lt_of_not_ge hxB))

/-- An unscaled graph with relative error at most `delta` preserves the
original integer energy by exact nearest-integer division. -/
theorem unscaled_graph_nearest_integer (K delta B q value : ℕ)
    (hmargin : 4 * delta * (B + 2) < K)
    (hupper : value ≤ (K + delta) * q)
    (hlower : K * q ≤ value + delta * q) (hq : q ≤ B) :
    (2 * value + K) / (2 * K) = q := by
  have hdelta : delta * q ≤ delta * B := Nat.mul_le_mul_left delta hq
  have hsmall : 2 * delta * q < K := by nlinarith
  apply quotient_of_energy_band
  · nlinarith
  · nlinarith

/-- A half-integer cutoff bounds the original energy before it is known.
The cutoff is written without division as `2 * value < K * (2 * B + 1)`. -/
theorem unscaled_graph_low_energy (K delta B q value : ℕ)
    (hmargin : 4 * delta * (B + 2) < K)
    (hlower : K * q ≤ value + delta * q)
    (hcut : 2 * value < K * (2 * B + 1)) : q ≤ B := by
  have hKd : delta ≤ K := by nlinarith
  have hsplit : K = (K - delta) + delta := (Nat.sub_add_cancel hKd).symm
  have hlower' : (K - delta) * q ≤ value := by
    rw [hsplit] at hlower
    nlinarith
  by_contra hnot
  have hBq : B + 1 ≤ q := Nat.succ_le_iff.mpr (lt_of_not_ge hnot)
  have hbound : (K - delta) * (B + 1) ≤ value :=
    (Nat.mul_le_mul_left (K - delta) hBq).trans hlower'
  nlinarith

section CoordinateSeparation

variable {ι : Type*} [Fintype ι]

def squareEnergy (x : ι → ℝ) : ℝ := ∑ i, (x i) ^ 2

theorem squareEnergy_nonneg (x : ι → ℝ) : 0 ≤ squareEnergy x :=
  Finset.sum_nonneg fun _ _ => sq_nonneg _

/-- A concrete triangle estimate in the original finite coefficient coordinates. -/
theorem difference_energy_le_two (e f : ι → ℝ) :
    squareEnergy (fun i => e i - f i) ≤ 2 * squareEnergy e + 2 * squareEnergy f := by
  have hpoint (i : ι) : (e i - f i) ^ 2 ≤ 2 * (e i) ^ 2 + 2 * (f i) ^ 2 := by
    nlinarith [sq_nonneg (e i + f i)]
  have hs := Finset.sum_le_sum (s := Finset.univ) (fun i _ => hpoint i)
  simpa only [squareEnergy, Finset.sum_add_distrib, ← Finset.mul_sum] using hs

/-- Genuine quotient-gap separation. The slightly stronger safe Q condition
costs at most one additional dyadic bit compared with the sharp norm triangle. -/
theorem low_residual_is_zero (e f z : ι → ℝ) (s C B Q d : ℝ)
    (hrelation : ∀ i, Q * z i = e i - f i)
    (he : squareEnergy e < s ^ 2 * (B + 1))
    (hf : squareEnergy f ≤ C ^ 2 * (B + 1))
    (hgap : z ≠ 0 → d ^ 2 ≤ squareEnergy z)
    (hQ : 2 * (s ^ 2 + C ^ 2) * (B + 1) < Q ^ 2 * d ^ 2) : z = 0 := by
  have hscale : Q ^ 2 * squareEnergy z = squareEnergy (fun i => e i - f i) := by
    simp only [squareEnergy, Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    rw [← hrelation i]
    ring
  have hdifference := difference_energy_le_two e f
  have hsmall : squareEnergy (fun i => e i - f i) <
      2 * (s ^ 2 + C ^ 2) * (B + 1) := by nlinarith
  by_contra hnz
  have hlarge := mul_le_mul_of_nonneg_left (hgap hnz) (sq_nonneg Q)
  rw [hscale] at hlarge
  linarith

/-- The low-graph decoding step assembled from the actual total energy,
an error-operator bound, and the quotient separation. -/
theorem short_graph_point_is_canonical {κ : Type*} [Fintype κ]
    (E : (κ → ℝ) → ι → ℝ) (hEzero : E 0 = 0)
    (x : κ → ℝ) (e z : ι → ℝ) (s C B Q d : ℝ)
    (hs : 0 < s) (hnonzero : x ≠ 0 ∨ e ≠ 0)
    (hoperator : squareEnergy (E x) ≤ C ^ 2 * squareEnergy x)
    (htotal : s ^ 2 * squareEnergy x + squareEnergy e < s ^ 2 * (B + 1))
    (hrelation : ∀ i, Q * z i = e i - E x i)
    (hgap : z ≠ 0 → d ^ 2 ≤ squareEnergy z)
    (hQ : 2 * (s ^ 2 + C ^ 2) * (B + 1) < Q ^ 2 * d ^ 2) :
    z = 0 ∧ e = E x ∧ x ≠ 0 ∧ squareEnergy x < B + 1 := by
  have hs2 : 0 < s ^ 2 := sq_pos_of_pos hs
  have he0 := squareEnergy_nonneg e
  have hx0 := squareEnergy_nonneg x
  have hscaled : s ^ 2 * squareEnergy x < s ^ 2 * (B + 1) :=
    (le_add_of_nonneg_right he0).trans_lt htotal
  have hxB : squareEnergy x < B + 1 := (mul_lt_mul_iff_right₀ hs2).mp hscaled
  have heB : squareEnergy e < s ^ 2 * (B + 1) :=
    (le_add_of_nonneg_left (mul_nonneg hs2.le hx0)).trans_lt htotal
  have hfB : squareEnergy (E x) ≤ C ^ 2 * (B + 1) :=
    hoperator.trans (mul_le_mul_of_nonneg_left hxB.le (sq_nonneg C))
  have hz : z = 0 := low_residual_is_zero e (E x) z s C B Q d hrelation heB hfB hgap hQ
  have heq : e = E x := by
    funext i
    have hi := hrelation i
    rw [hz, Pi.zero_apply, mul_zero] at hi
    linarith
  have hx : x ≠ 0 := by
    intro hzero
    have hezero : e = 0 := by rw [heq, hzero, hEzero]
    exact hnonzero.elim (fun h => h hzero) (fun h => h hezero)
  exact ⟨hz, heq, hx, hxB⟩

end CoordinateSeparation

section IntegralFold

variable {ι : Type*} [Fintype ι]

def integerEnergy (x : ι → ℤ) : ℤ := ∑ i, (x i) ^ 2

/-- The integral Hadamard transformation doubles the sum of the two energies. -/
theorem integral_hadamard_energy (w z : ι → ℤ) :
    integerEnergy (fun i => w i - z i) + integerEnergy (fun i => w i + z i) =
      2 * (integerEnergy w + integerEnergy z) := by
  calc
    _ = ∑ i, ((w i - z i) ^ 2 + (w i + z i) ^ 2) := by
      rw [Finset.sum_add_distrib]
      rfl
    _ = ∑ i, 2 * ((w i) ^ 2 + (z i) ^ 2) := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = _ := by rw [← Finset.mul_sum, Finset.sum_add_distrib]; rfl

/-- Exact even error, before reduction modulo two. -/
theorem folded_energy_even_error (u y : ι → ℤ) :
    integerEnergy (fun i => u i + y i) + integerEnergy y =
      integerEnergy u + 2 * ∑ i, y i * (u i + y i) := by
  calc
    _ = ∑ i, ((u i + y i) ^ 2 + (y i) ^ 2) := by
      rw [Finset.sum_add_distrib]
      rfl
    _ = ∑ i, ((u i) ^ 2 + 2 * (y i * (u i + y i))) := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = _ := by rw [Finset.sum_add_distrib, ← Finset.mul_sum]; rfl

/-- In particular, the folded witness has the parity of `q(u)`. -/
theorem folded_energy_mod_two (u y : ι → ℤ) :
    (integerEnergy (fun i => u i + y i) + integerEnergy y) % 2 = integerEnergy u % 2 := by
  rw [folded_energy_even_error]
  simp

end IntegralFold

#print axioms quotient_of_energy_band
#print axioms canonical_graph_energy_band
#print axioms bounded_decision_iff
#print axioms graph_minimizer_decodes
#print axioms unscaled_graph_nearest_integer
#print axioms unscaled_graph_low_energy
#print axioms difference_energy_le_two
#print axioms low_residual_is_zero
#print axioms short_graph_point_is_canonical
#print axioms integral_hadamard_energy
#print axioms folded_energy_even_error
#print axioms folded_energy_mod_two

end Rumor.DyadicGraphLift
