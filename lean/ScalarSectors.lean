import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Group.Units.Equiv
import Mathlib.Algebra.GroupWithZero.Action.Defs
import Mathlib.Tactic.Abel

/-!
Exact operator algebra for the trivial Fourier sector of a finite scalar action.

For U a group representation, S = sum_h U(h) is the unnormalized projector.
Compressed translations satisfy an orbit-convolution law. They do not in general
form another translation group. These are algebraic identities, not a quantum
state-preparation algorithm or an SVP runtime theorem.
-/

namespace Rumor.ScalarSectors

variable {H R : Type*} [Group H] [Fintype H] [Ring R]

def symmetrizer (U : H →* R) : R := ∑ h, U h

theorem absorb_left (U : H →* R) (h : H) : U h * symmetrizer U = symmetrizer U := by
  classical
  unfold symmetrizer
  rw [Finset.mul_sum]
  simp only [← U.map_mul]
  exact Equiv.sum_comp (Equiv.mulLeft h) (fun g => U g)

theorem absorb_right (U : H →* R) (h : H) : symmetrizer U * U h = symmetrizer U := by
  classical
  unfold symmetrizer
  rw [Finset.sum_mul]
  simp only [← U.map_mul]
  exact Equiv.sum_comp (Equiv.mulRight h) (fun g => U g)

theorem symmetrizer_square (U : H →* R) :
    symmetrizer U * symmetrizer U = Fintype.card H • symmetrizer U := by
  classical
  conv_lhs => lhs; unfold symmetrizer
  rw [Finset.sum_mul]
  simp only [absorb_left, Finset.sum_const, Finset.card_univ]

/-- Projecting onto one scalar sector removes an unknown scalar orientation. -/
theorem orientation_removed (U : H →* R) (h : H) (rho : R) :
    symmetrizer U * (U h * rho * U h⁻¹) * symmetrizer U =
      symmetrizer U * rho * symmetrizer U := by
  calc
    _ = (symmetrizer U * U h) * rho * (U h⁻¹ * symmetrizer U) := by simp only [mul_assoc]
    _ = _ := by rw [absorb_left, absorb_right]

/-- The same statement for a sum of randomly oriented density operators.
Dividing by |H| and normalizing S gives P twirl(rho) P = P rho P. -/
theorem twirl_compression (U : H →* R) (rho : R) :
    symmetrizer U * (∑ h, U h * rho * U h⁻¹) * symmetrizer U =
      Fintype.card H • (symmetrizer U * rho * symmetrizer U) := by
  classical
  rw [Finset.mul_sum, Finset.sum_mul]
  simp only [orientation_removed, Finset.sum_const, Finset.card_univ]

variable {A : Type*} [AddCommGroup A] [DistribMulAction H A]

structure CovariantTranslations (U : H →* R) where
  shift : A → R
  shift_add : ∀ s t, shift (s + t) = shift s * shift t
  covariance : ∀ h s, U h * shift s = shift (h • s) * U h

def compressed (U : H →* R) (V : CovariantTranslations (A := A) U) (s : A) : R :=
  symmetrizer U * V.shift s * symmetrizer U

theorem compressed_orientation (U : H →* R) (V : CovariantTranslations (A := A) U)
    (h : H) (s : A) : compressed U V (h • s) = compressed U V s := by
  unfold compressed
  calc
    _ = symmetrizer U * V.shift (h • s) * (U h * symmetrizer U) := by rw [absorb_left]
    _ = symmetrizer U * (V.shift (h • s) * U h) * symmetrizer U := by simp only [mul_assoc]
    _ = symmetrizer U * (U h * V.shift s) * symmetrizer U := by rw [V.covariance]
    _ = (symmetrizer U * U h) * V.shift s * symmetrizer U := by simp only [mul_assoc]
    _ = _ := by rw [absorb_right]

theorem compressed_negation (U : H →* R) (V : CovariantTranslations (A := A) U)
    (h : H) (hneg : ∀ s : A, h • s = -s) (s : A) :
    compressed U V (-s) = compressed U V s := by
  rw [← hneg s]
  exact compressed_orientation U V h s

/-- With P=S/|H| and M_s=P V_s P, this is
M_s M_t = (1/|H|) sum_h M_(s+h*t).
The averaging is essential; a single additive hidden shift is not preserved. -/
theorem orbit_convolution (U : H →* R) (V : CovariantTranslations (A := A) U)
    (s t : A) :
    symmetrizer U * V.shift s * symmetrizer U * V.shift t * symmetrizer U =
      ∑ h : H, compressed U V (s + h • t) := by
  classical
  calc
    _ = ∑ h : H, symmetrizer U * V.shift s * U h * V.shift t * symmetrizer U := by
      change (symmetrizer U * V.shift s * (∑ h, U h)) * V.shift t * symmetrizer U = _
      rw [Finset.mul_sum, Finset.sum_mul, Finset.sum_mul]
    _ = _ := by
      apply Finset.sum_congr rfl
      intro h _
      unfold compressed
      calc
        _ = symmetrizer U * V.shift s * (U h * V.shift t) * symmetrizer U := by
          simp only [mul_assoc]
        _ = symmetrizer U * V.shift s * (V.shift (h • t) * U h) * symmetrizer U := by
          rw [V.covariance]
        _ = symmetrizer U * (V.shift s * V.shift (h • t)) * (U h * symmetrizer U) := by
          simp only [mul_assoc]
        _ = _ := by rw [← V.shift_add, absorb_left]

/-- Retaining every intermediate sector restores ordinary operator composition.
For x=V_s and y=V_t, the right hand side is the (a,c) block of V_(s+t).
Single-sector compression omits the sum and instead obeys orbit_convolution. -/
theorem coherent_composition {I : Type*} [Fintype I] (P : I → R)
    (hcomplete : ∑ i, P i = 1) (hidempotent : ∀ i, P i * P i = P i)
    (x y : R) (a c : I) :
    (∑ b, (P a * x * P b) * (P b * y * P c)) = P a * (x * y) * P c := by
  classical
  calc
    _ = ∑ b, P a * x * (P b * P b) * y * P c := by
      apply Finset.sum_congr rfl
      intro b _
      simp only [mul_assoc]
    _ = ∑ b, P a * x * P b * y * P c := by simp only [hidempotent]
    _ = P a * x * (∑ b, P b) * y * P c := by
      rw [Finset.mul_sum, Finset.sum_mul, Finset.sum_mul]
    _ = _ := by rw [hcomplete, mul_one]; simp only [mul_assoc]

/-- Measuring a complete scalar-sector resolution preserves every commuting
observable, in particular every energy-level projector. This identity does not
say that a postselected outcome has the same conditional statistics. -/
theorem commuting_observable_preserved {I : Type*} [Fintype I] (P : I → R)
    (hcomplete : ∑ i, P i = 1) (hidempotent : ∀ i, P i * P i = P i)
    (Q : R) (hcommute : ∀ i, P i * Q = Q * P i) :
    (∑ i, P i * Q * P i) = Q := by
  classical
  calc
    _ = ∑ i, Q * P i := by
      apply Finset.sum_congr rfl
      intro i _
      rw [hcommute, mul_assoc, hidempotent]
    _ = Q * (∑ i, P i) := (Finset.mul_sum _ _ _).symm
    _ = Q := by rw [hcomplete, mul_one]

end Rumor.ScalarSectors
