import PhaseTowerProblem
import Mathlib.Tactic.FieldSimp

/-!
Algebra behind polynomial-modulus recovery under the primitive gap promise.
The metric bounds and the phase identities are checked here. The published
decoder supplies the algorithmic recovery step; a factory producing a common
unknown short residue is not constructed by these lemmas.
-/

namespace Rumor.SmallModulusRecovery

section Kernel

variable {A : Type*} [AddCommGroup A]

theorem one_sub_geometric (J : AddMonoid.End A) (n : ℕ) (x : A) :
    (1 - J) (PhaseTower.geometric J n x) = x - (J ^ n) x := by
  induction n with
  | zero => simp [PhaseTower.geometric]
  | succ n ih =>
      rw [PhaseTower.geometric, map_add, ih]
      change (x - (J ^ n) x) + ((J ^ n) x - J ((J ^ n) x)) =
        x - (J ^ (n + 1)) x
      rw [pow_succ']
      change (x - (J ^ n) x) + ((J ^ n) x - J ((J ^ n) x)) =
        x - J ((J ^ n) x)
      abel

theorem one_sub_geometric_cyclotomic (J : AddMonoid.End A) (n : ℕ)
    (hJ : J ^ n = -1) (x : A) :
    (1 - J) (PhaseTower.geometric J n x) = 2 • x := by
  rw [one_sub_geometric, hJ]
  change x - -x = 2 • x
  simp [two_nsmul]

/-- Kernel of reduction of pi modulo 2h, described without a free R-basis. -/
theorem kernel_modulus_iff (J : AddMonoid.End A) (n h : ℕ)
    (hJ : J ^ n = -1) (hinj : Function.Injective (1 - J : AddMonoid.End A))
    (x : A) :
    (∃ z, (1 - J) x = (2 * h) • z) ↔
      ∃ z, x = h • PhaseTower.geometric J n z := by
  constructor
  · rintro ⟨z, hz⟩
    refine ⟨z, hinj ?_⟩
    rw [map_nsmul, one_sub_geometric_cyclotomic J n hJ]
    simpa [smul_smul, Nat.mul_comm] using hz
  · rintro ⟨z, rfl⟩
    refine ⟨z, ?_⟩
    rw [map_nsmul, one_sub_geometric_cyclotomic J n hJ]
    simp [smul_smul, Nat.mul_comm]

theorem same_fiber_iff (p T : AddMonoid.End A) (Q : ℕ)
    (hp : Function.Injective p) (hT : ∀ z, p (T z) = Q • z)
    (a x : A) :
    (∃ z, p x = p a + Q • z) ↔ ∃ z, x = a + T z := by
  constructor
  · rintro ⟨z, hz⟩
    exact ⟨z, hp (by rw [map_add, hT]; exact hz)⟩
  · rintro ⟨z, rfl⟩
    exact ⟨z, by rw [map_add, hT]⟩

end Kernel

section PrimitivePromise

open Problem

theorem quadraticForm_neg {d : ℕ} (G : Matrix d) (v : Vector d) :
    quadraticForm G (-v) = quadraticForm G v := by
  simp [quadraticForm, applyMatrix, Finset.sum_neg_distrib]

theorem quadraticForm_parallelogram {d : ℕ} (G : Matrix d) (v w : Vector d) :
    quadraticForm G (v + w) + quadraticForm G (v - w) =
      2 * quadraticForm G v + 2 * quadraticForm G w := by
  simp only [quadraticForm, applyMatrix, Pi.add_apply, Pi.sub_apply, mul_add,
    mul_sub, sub_mul, add_mul, Finset.sum_add_distrib, Finset.sum_sub_distrib]
  ring

theorem quarter_turn_energy {A : Type*} [AddCommGroup A]
    (q : A → ℤ) (I : AddMonoid.End A)
    (hI : I ^ 2 = -1) (hiso : ∀ x, q (I x) = q x)
    (hneg : ∀ x, q (-x) = q x)
    (hpar : ∀ x y, q (x + y) + q (x - y) = 2 * q x + 2 * q y)
    (v : A) : q (v - I v) = 2 * q v := by
  have hIv : I (I v) = -v := by
    have hi := congrArg (fun f : AddMonoid.End A => f v) hI
    change I (I v) = -v at hi
    exact hi
  have he : q (v + I v) = q (v - I v) := by
    calc
      q (v + I v) = q (I (v + I v)) := (hiso _).symm
      _ = q (-(v - I v)) := by rw [map_add, hIv]; congr 1; abel
      _ = q (v - I v) := hneg _
  have hp := hpar v (I v)
  rw [he, hiso] at hp
  omega

theorem action_power_isometry {k r : ℕ} (L : IntegralCyclotomicLattice k r)
    (m : ℕ) (v : Vector (r * 2 ^ k)) :
    quadraticForm L.gram ((L.actionEnd ^ m) v) = quadraticForm L.gram v := by
  induction m generalizing v with
  | zero => rfl
  | succ m ih =>
      rw [pow_succ]
      change quadraticForm L.gram ((L.actionEnd ^ m) (L.actionEnd v)) = _
      exact (ih (L.actionEnd v)).trans (L.isometry v)

/-- The Gaussian prime 1-i gives an explicit vector in pi L with twice the energy. -/
theorem ramified_double_energy {k r : ℕ} (L : IntegralCyclotomicLattice (k + 1) r)
    (v : Vector (r * 2 ^ (k + 1))) :
    quadraticForm L.gram ((1 - L.actionEnd)
      (PhaseTower.geometric L.actionEnd (2 ^ k) v)) = 2 * quadraticForm L.gram v := by
  rw [one_sub_geometric]
  apply quarter_turn_energy (quadraticForm L.gram) (L.actionEnd ^ (2 ^ k))
  · rw [← pow_mul, ← pow_succ, L.actionEnd_cyclotomic]
  · exact action_power_isometry L (2 ^ k)
  · exact quadraticForm_neg L.gram
  · exact quadraticForm_parallelogram L.gram

theorem primitive_gap_lower_bound {k r : ℕ}
    (L : IntegralCyclotomicLattice (k + 1) r) (B : ℤ)
    (hgap : ∀ z, (1 - L.actionEnd) z ≠ 0 →
      B < quadraticForm L.gram ((1 - L.actionEnd) z))
    (v : Vector (r * 2 ^ (k + 1))) (hv : v ≠ 0) :
    B < 2 * quadraticForm L.gram v := by
  have hp := L.positive v hv
  have he := ramified_double_energy L v
  have hn : (1 - L.actionEnd) (PhaseTower.geometric L.actionEnd (2 ^ k) v) ≠ 0 := by
    intro hz
    rw [hz, quadraticForm_zero] at he
    omega
  simpa [he] using hgap _ hn

end PrimitivePromise

section Metric

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-- Scaling K into (Q/2)L and Minkowski's bound give the required radius gap. -/
theorem determinant_radius_gap (D B Q m κ d : F)
    (hD : 0 < D) (hB : 0 < B) (hm : B < 2 * m)
    (hQ : 64 * D ≤ Q ^ 2)
    (hκ : Q ^ 2 * m / 4 ≤ κ) (hd : κ ≤ D * d ^ 2) :
    8 * B < d ^ 2 := by
  have hQpos : 0 < Q ^ 2 := lt_of_lt_of_le (by positivity : 0 < 64 * D) hQ
  have hmul := mul_lt_mul_of_pos_left hm hQpos
  have hlower := mul_le_mul_of_nonneg_right hQ (le_of_lt hB)
  have hscaled : 8 * D * B < D * d ^ 2 := by
    nlinarith
  exact (mul_lt_mul_iff_right₀ hD).mp (by nlinarith : D * (8 * B) < D * d ^ 2)

/-- A short coset has at most one lift once nonzero kernel energies exceed 4B. -/
theorem unique_short_lift {A : Type*} [AddCommGroup A]
    (q : A → F) (B : F) (K : AddSubgroup A)
    (hq : ∀ x, 0 ≤ q x)
    (hpar : ∀ x y, q (x + y) + q (x - y) = 2 * q x + 2 * q y)
    (hgap : ∀ x ∈ K, x ≠ 0 → 4 * B < q x)
    (v w : A) (hv : q v ≤ B) (hw : q w ≤ B) (hcoset : v - w ∈ K) :
    v = w := by
  by_contra hne
  have hn : v - w ≠ 0 := sub_ne_zero.mpr hne
  have hl := hgap (v - w) hcoset hn
  have hp := hpar v w
  have hsum := hq (v + w)
  linarith

end Metric

section Phase

open Problem

theorem dualPair_sub {d : ℕ} (y x z : Vector d) :
    dualPair y (x - z) = dualPair y x - dualPair y z := by
  simp [dualPair, mul_sub, Finset.sum_sub_distrib]

theorem dualPair_neg_left {d : ℕ} (y x : Vector d) :
    dualPair (-y) x = -dualPair y x := by
  simp [dualPair, Finset.sum_neg_distrib]

/-- Measuring adjacent orbit pairs yields a DCP sample for (1-J)v. -/
theorem orbital_adjacent_phase {d : ℕ} (M : Matrix d)
    (J : AddMonoid.End (Vector d)) (hJ : ∀ x, J x = applyMatrix M x)
    (a : ℕ) (y v : Vector d) :
    dualPair y ((J ^ (2 * a + 1)) v) =
      dualPair y ((J ^ (2 * a)) v) +
        dualPair (-((transposeEnd M ^ (2 * a)) y)) ((1 - J) v) := by
  have hadj : ∀ y x, dualPair y (J x) = dualPair (transposeEnd M y) x := by
    intro y x
    rw [hJ]
    exact dualPair_adjoint M y x
  rw [dualPair_neg_left]
  change _ = _ + -dualPair ((transposeEnd M ^ (2 * a)) y) (v - J v)
  rw [dualPair_sub, pow_succ]
  change dualPair y ((J ^ (2 * a)) (J v)) = _
  rw [CoherentPhaseTower.pairing_power dualPair J (transposeEnd M) hadj,
    CoherentPhaseTower.pairing_power dualPair J (transposeEnd M) hadj]
  ring

theorem geometric_adjacent_phase {d : ℕ} (M : Matrix d)
    (J : AddMonoid.End (Vector d)) (hJ : ∀ x, J x = applyMatrix M x)
    (a : ℕ) (y v : Vector d) :
    dualPair y (PhaseTower.geometric J (2 * a + 1) v) =
      dualPair y (PhaseTower.geometric J (2 * a) v) +
        dualPair ((transposeEnd M ^ (2 * a)) y) v := by
  rw [PhaseTower.geometric, dualPair_add]
  congr 1
  exact CoherentPhaseTower.pairing_power dualPair J (transposeEnd M)
    (by intro z x; rw [hJ]; exact dualPair_adjoint M z x) (2 * a) y v

end Phase

end Rumor.SmallModulusRecovery
