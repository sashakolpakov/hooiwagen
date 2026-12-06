import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-! Exact weighted graph-strip identities and the integer search bound.
The conjugate variables are explicit; the strip parameter `a` is self-conjugate.
No affine optimizer or Plotkin algorithm is assumed or formalized here. -/

namespace Rumor.WeightedGraphStrip

variable {R : Type*} [CommRing R]

def strip (a : R) (p : R × R) : R × R := (p.1 - a * p.2, p.1 + a * p.2)

/-- The actual graph equation after the weighted strip substitution. -/
theorem strip_graph_remainder (a M H P u w : R)
    (hM : M = 2 * a) (hH : H = 1 + M * P) :
    (u + a * w) - H * (u - a * w) = M * ((1 + a * P) * w - P * u) := by
  rw [hH, hM]
  ring

/-- The identity also holds for dense matrix rows, with no commutativity
assumption on matrix multiplication hidden in the scalar proof. -/
theorem dense_strip_graph_remainder {ι : Type*} [Fintype ι]
    (P : ι → ι → R) (u w : ι → R) (a : R) (i : ι) :
    (u i + a * w i) - ((u i - a * w i) +
      (2 * a) * ∑ j, P i j * (u j - a * w j)) =
      (2 * a) * (w i + a * (∑ j, P i j * w j) - ∑ j, P i j * u j) := by
  have hs : (∑ j, P i j * (u j - a * w j)) =
      (∑ j, P i j * u j) - a * ∑ j, P i j * w j := by
    calc
      _ = ∑ j, (P i j * u j - a * (P i j * w j)) := by
        apply Finset.sum_congr rfl
        intro j _
        ring
      _ = _ := by rw [Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [hs]
  ring

/-- The physical energy becomes a positive diagonal weighted energy. -/
theorem strip_energy_identity (u uBar w wBar a : R) :
    (u - a * w) * (uBar - a * wBar) + (u + a * w) * (uBar + a * wBar) =
      2 * (u * uBar + a ^ 2 * (w * wBar)) := by ring

theorem strip_sum_energy_identity {ι : Type*} [Fintype ι]
    (u uBar w wBar : ι → R) (a : R) :
    (∑ i, (u i - a * w i) * (uBar i - a * wBar i)) +
      (∑ i, (u i + a * w i) * (uBar i + a * wBar i)) =
      2 * ((∑ i, u i * uBar i) + a ^ 2 * ∑ i, w i * wBar i) := by
  rw [← Finset.sum_add_distrib]
  simp_rw [strip_energy_identity]
  rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum]

theorem strip_sum_squares {ι : Type*} [Fintype ι] (u w : ι → R) (a : R) :
    (∑ i, (u i - a * w i) ^ 2) + (∑ i, (u i + a * w i) ^ 2) =
      2 * ((∑ i, (u i) ^ 2) + a ^ 2 * ∑ i, (w i) ^ 2) := by
  simpa only [pow_two] using strip_sum_energy_identity u u w w a

/-- The zero-marker hole has exactly twice its original energy. -/
theorem strip_hole_energy (u uBar a : R) :
    (u - a * 0) * (uBar - a * 0) + (u + a * 0) * (uBar + a * 0) = 2 * (u * uBar) := by ring

theorem strip_hole_graph (a M H P u : R)
    (hM : M = 2 * a) (hH : H = 1 + M * P) :
    u - H * u = -M * (P * u) := by rw [hH, hM]; ring

/-- The strip image has an explicit integral inverse from a difference witness. -/
theorem strip_image_iff (a x e : R) :
    (∃ p : R × R, strip a p = (x, e)) ↔ 2 * a ∣ e - x := by
  constructor
  · rintro ⟨p, hp⟩
    refine ⟨p.2, ?_⟩
    have hx := congrArg Prod.fst hp
    have he := congrArg Prod.snd hp
    change p.1 - a * p.2 = x at hx
    change p.1 + a * p.2 = e at he
    rw [← hx, ← he]
    ring
  · rintro ⟨w, hw⟩
    refine ⟨(x + a * w, w), ?_⟩
    apply Prod.ext
    · change x + a * w - a * w = x
      ring
    · change x + a * w + a * w = e
      calc
        _ = x + (2 * a) * w := by ring
        _ = x + (e - x) := by rw [← hw]
        _ = _ := by ring

/-- A verified hole incumbent bounds the numerical squared marker norm. -/
theorem improving_marker_bound (a B uEnergy wEnergy : ℕ) (ha : 0 < a)
    (himproves : 2 * (uEnergy + a ^ 2 * wEnergy) < 2 * B) :
    wEnergy ≤ (B - 1) / (a ^ 2) := by
  have ha2 : 0 < a ^ 2 := Nat.pow_pos ha
  have hw : a ^ 2 * wEnergy < B := by nlinarith
  apply (Nat.le_div_iff_mul_le ha2).2
  simpa only [Nat.mul_comm, Nat.pred_eq_sub_one] using Nat.le_pred_of_lt hw

/-- If the hole is no more expensive than the first nonzero marker,
no nonzero marker can strictly improve it. -/
theorem nonzero_marker_cannot_improve (a B uEnergy wEnergy : ℕ)
    (hB : B ≤ a ^ 2) (hw : 1 ≤ wEnergy) :
    2 * B ≤ 2 * (uEnergy + a ^ 2 * wEnergy) := by
  have hmul := Nat.mul_le_mul_left (a ^ 2) hw
  simp only [Nat.mul_one] at hmul
  nlinarith

#print axioms strip_graph_remainder
#print axioms dense_strip_graph_remainder
#print axioms strip_energy_identity
#print axioms strip_sum_energy_identity
#print axioms strip_image_iff
#print axioms improving_marker_bound
#print axioms nonzero_marker_cannot_improve

end Rumor.WeightedGraphStrip
