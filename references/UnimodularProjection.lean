import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.ToLin
import Mathlib.LinearAlgebra.Projection

/-!
An invertible integral Gram matrix gives an integral orthogonal projection.
For R = Z and a positive definite symmetric G, the kernel below is the
orthogonal complement of the columns of S. Thus a Gram determinant of one
forces an orthogonal splitting of the whole lattice. This is the algebraic
part of (9) in TRACE_NORM_LIFT.md, not an algorithm for finding a sublattice.
-/

namespace Rumor.UnimodularProjection

open Matrix

variable {R : Type*} [CommRing R]
variable {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq κ]

theorem gram_split (G : Matrix ι ι R) (S : Matrix ι κ R)
    (h : IsUnit (S.transpose * G * S).det) :
    ∃ P : Matrix ι ι R,
      P * P = P ∧ P * S = S ∧ (S.transpose * G) * P = S.transpose * G ∧
        IsCompl (LinearMap.range S.mulVecLin)
          (LinearMap.ker (S.transpose * G).mulVecLin) := by
  let K := S.transpose * G
  let H := K * S
  let Q := H⁻¹ * K
  let P := S * Q
  have hH : IsUnit H.det := h
  have hQS : Q * S = 1 := by
    dsimp [Q, H]
    rw [Matrix.mul_assoc]
    exact Matrix.nonsing_inv_mul (K * S) hH
  have hPS : P * S = S := by
    dsimp [P]
    rw [Matrix.mul_assoc, hQS, Matrix.mul_one]
  have hKP : K * P = K := by
    change K * (S * (H⁻¹ * K)) = K
    rw [← Matrix.mul_assoc, ← Matrix.mul_assoc]
    change H * H⁻¹ * K = K
    rw [Matrix.mul_nonsing_inv H hH, Matrix.one_mul]
  have hPP : P * P = P := by
    change (P * (S * Q)) = P
    rw [← Matrix.mul_assoc, hPS]
  have hIdempotent : IsIdempotentElem P.mulVecLin := by
    change P.mulVecLin.comp P.mulVecLin = P.mulVecLin
    rw [← Matrix.mulVecLin_mul, hPP]
  have hrange : LinearMap.range P.mulVecLin = LinearMap.range S.mulVecLin := by
    ext x
    constructor
    · rintro ⟨y, hy⟩
      refine ⟨Q *ᵥ y, ?_⟩
      change S *ᵥ (Q *ᵥ y) = x
      rw [Matrix.mulVec_mulVec]
      exact hy
    · rintro ⟨y, hy⟩
      refine ⟨S *ᵥ y, ?_⟩
      change P *ᵥ (S *ᵥ y) = x
      rw [Matrix.mulVec_mulVec, hPS]
      exact hy
  have hker : LinearMap.ker P.mulVecLin = LinearMap.ker K.mulVecLin := by
    ext x
    change P *ᵥ x = 0 ↔ K *ᵥ x = 0
    constructor
    · intro hx
      calc
        K *ᵥ x = (K * P) *ᵥ x := by rw [hKP]
        _ = K *ᵥ (P *ᵥ x) := (Matrix.mulVec_mulVec _ _ _).symm
        _ = 0 := by rw [hx, Matrix.mulVec_zero]
    · intro hx
      change (S * (H⁻¹ * K)) *ᵥ x = 0
      simp only [← Matrix.mulVec_mulVec, hx, Matrix.mulVec_zero]
  refine ⟨P, hPP, hPS, hKP, ?_⟩
  have hc := LinearMap.IsIdempotentElem.isCompl hIdempotent
  rw [hrange, hker] at hc
  exact hc

/-- The integral orthogonal projection is equivariant for an isometry
preserving the sublattice. U is the inverse scalar action on that sublattice. -/
theorem projection_commutes (G J : Matrix ι ι R) (S : Matrix ι κ R)
    (A U : Matrix κ κ R) (hH : IsUnit (S.transpose * G * S).det)
    (hIso : J.transpose * G * J = G) (hJS : J * S = S * A)
    (hAU : A * U = 1) :
    let P := S * ((S.transpose * G * S)⁻¹ * (S.transpose * G))
    P * J = J * P := by
  let K := S.transpose * G
  let H := K * S
  have hH' : IsUnit H.det := hH
  have hAKJ : A.transpose * K * J = K := by
    calc
      A.transpose * K * J = (S * A).transpose * G * J := by
        simp only [K, Matrix.transpose_mul, Matrix.mul_assoc]
      _ = (J * S).transpose * G * J := by rw [hJS]
      _ = S.transpose * (J.transpose * G * J) := by
        simp only [Matrix.transpose_mul, Matrix.mul_assoc]
      _ = K := by rw [hIso]
  have hKJ : K * J = U.transpose * K := by
    calc
      K * J = (U.transpose * A.transpose) * (K * J) := by
        rw [← Matrix.transpose_mul, hAU, Matrix.transpose_one, Matrix.one_mul]
      _ = U.transpose * (A.transpose * K * J) := by simp only [Matrix.mul_assoc]
      _ = U.transpose * K := by rw [hAKJ]
  have hHA : H * A = U.transpose * H := by
    calc
      H * A = K * (S * A) := Matrix.mul_assoc _ _ _
      _ = K * (J * S) := by rw [hJS]
      _ = (K * J) * S := (Matrix.mul_assoc _ _ _).symm
      _ = U.transpose * H := by rw [hKJ, Matrix.mul_assoc]
  have hInv : H⁻¹ * U.transpose = A * H⁻¹ := by
    calc
      H⁻¹ * U.transpose = (H⁻¹ * U.transpose) * (H * H⁻¹) := by
        rw [Matrix.mul_nonsing_inv H hH', Matrix.mul_one]
      _ = (H⁻¹ * (U.transpose * H)) * H⁻¹ := by simp only [Matrix.mul_assoc]
      _ = (H⁻¹ * (H * A)) * H⁻¹ := by rw [hHA]
      _ = A * H⁻¹ := by
        rw [← Matrix.mul_assoc, Matrix.nonsing_inv_mul H hH', Matrix.one_mul]
  change (S * (H⁻¹ * K)) * J = J * (S * (H⁻¹ * K))
  calc
    (S * (H⁻¹ * K)) * J = S * (H⁻¹ * (K * J)) := by simp only [Matrix.mul_assoc]
    _ = S * ((H⁻¹ * U.transpose) * K) := by rw [hKJ]; simp only [Matrix.mul_assoc]
    _ = (S * A) * (H⁻¹ * K) := by rw [hInv]; simp only [Matrix.mul_assoc]
    _ = J * (S * (H⁻¹ * K)) := by rw [← hJS, Matrix.mul_assoc]

/-- A compatible integral retraction transfers surjectivity to the
invariant summand. Applied to pi, this contradicts its nontrivial index. -/
theorem restricted_surjective_of_retraction
    {V W : Type*} [AddCommGroup V] [AddCommGroup W] [Module R V] [Module R W]
    (f : W →ₗ[R] V) (p : V →ₗ[R] W) (t : V →ₗ[R] V) (u : W →ₗ[R] W)
    (hpf : p.comp f = LinearMap.id) (hcomm : p.comp t = u.comp p)
    (hrange : LinearMap.range f ≤ LinearMap.range t) : Function.Surjective u := by
  intro w
  obtain ⟨v, hv⟩ := hrange (show f w ∈ LinearMap.range f from ⟨w, rfl⟩)
  refine ⟨p v, ?_⟩
  calc
    u (p v) = p (t v) := (LinearMap.congr_fun hcomm v).symm
    _ = p (f w) := by rw [hv]
    _ = w := LinearMap.congr_fun hpf w

/-- The usual orthogonal indecomposability condition in lattice coordinates.
For a positive definite symmetric G, an orthogonal direct summand is
therefore either zero or the whole lattice. -/
def OrthogonallyIndecomposable (G : Matrix ι ι R) : Prop :=
  ∀ U V : Submodule R (ι → R), IsCompl U V →
    (∀ u ∈ U, ∀ v ∈ V, u ⬝ᵥ (G *ᵥ v) = 0) → U = ⊥ ∨ U = ⊤

theorem gram_nonunit_of_proper (G : Matrix ι ι R) (S : Matrix ι κ R)
    (hInd : OrthogonallyIndecomposable G)
    (hne : LinearMap.range S.mulVecLin ≠ ⊥)
    (hproper : LinearMap.range S.mulVecLin ≠ ⊤) :
    ¬IsUnit (S.transpose * G * S).det := by
  intro hunit
  obtain ⟨_, _, _, _, hc⟩ := gram_split G S hunit
  have horth : ∀ u ∈ LinearMap.range S.mulVecLin,
      ∀ v ∈ LinearMap.ker (S.transpose * G).mulVecLin,
        u ⬝ᵥ (G *ᵥ v) = 0 := by
    rintro u ⟨y, rfl⟩ v hv
    have hKv : (S.transpose * G) *ᵥ v = 0 := hv
    change (S *ᵥ y) ⬝ᵥ (G *ᵥ v) = 0
    calc
      (S *ᵥ y) ⬝ᵥ (G *ᵥ v) = (G *ᵥ v) ⬝ᵥ (S *ᵥ y) := dotProduct_comm _ _
      _ = y ⬝ᵥ (S.transpose *ᵥ (G *ᵥ v)) :=
        (Matrix.dotProduct_transpose_mulVec S y (G *ᵥ v)).symm
      _ = y ⬝ᵥ ((S.transpose * G) *ᵥ v) := by rw [Matrix.mulVec_mulVec]
      _ = 0 := by rw [hKv, dotProduct_zero]
  exact (hInd _ _ hc horth).elim hne hproper

theorem gram_det_at_least_two (G : Matrix ι ι ℤ) (S : Matrix ι κ ℤ)
    (hInd : OrthogonallyIndecomposable G)
    (hne : LinearMap.range S.mulVecLin ≠ ⊥)
    (hproper : LinearMap.range S.mulVecLin ≠ ⊤)
    (hpos : 0 < (S.transpose * G * S).det) :
    2 ≤ (S.transpose * G * S).det := by
  have hn := gram_nonunit_of_proper G S hInd hne hproper
  have hnotone : (S.transpose * G * S).det ≠ 1 := by
    intro h
    apply hn
    rw [h]
    exact isUnit_one
  omega

end Rumor.UnimodularProjection

#print axioms Rumor.UnimodularProjection.gram_split
#print axioms Rumor.UnimodularProjection.projection_commutes
#print axioms Rumor.UnimodularProjection.restricted_surjective_of_retraction
#print axioms Rumor.UnimodularProjection.gram_nonunit_of_proper
#print axioms Rumor.UnimodularProjection.gram_det_at_least_two
