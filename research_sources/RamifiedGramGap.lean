import Ramified
import UnimodularProjection

/-!
Universal ramified kernel determinant gap, in integer basis coordinates.

S is a basis matrix for a nonzero invariant sublattice K, A is the
restricted cyclotomic action, and S = (1-J) B says K is contained in pi L.
The conclusion needs no indecomposability or freeness over the ring.
This file uses the separate Lean 4.34.1 copy of our Ramified module.
-/

namespace Rumor.RamifiedGramGap

open Matrix

variable {κ : Type*} [Fintype κ] [DecidableEq κ] [Nonempty κ]

theorem one_sub_no_right_inverse (A B : Matrix κ κ ℤ) (k : ℕ)
    (hCyc : A ^ (2 ^ k) = -1) : (1 - A) * B ≠ 1 := by
  intro hAB
  have hp : ∀ m : ℕ, (1 - A) ^ m * B ^ m = 1 := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      calc
        (1 - A) ^ (m + 1) * B ^ (m + 1) =
            ((1 - A) ^ m * ((1 - A) * B)) * B ^ m := by
          rw [pow_succ (1 - A), pow_succ' B]
          simp only [Matrix.mul_assoc]
        _ = (1 - A) ^ m * B ^ m := by rw [hAB, Matrix.mul_one]
        _ = 1 := ih
  obtain ⟨C, hC⟩ := Ramified.ramified_power A k hCyc
  have heq : (C + C) * B ^ (2 ^ k) = 1 := by
    simpa only [hC, two_mul] using hp (2 ^ k)
  rw [Matrix.add_mul] at heq
  let i : κ := Classical.choice inferInstance
  have hi := congrArg (fun M : Matrix κ κ ℤ => M i i) heq
  simp only [Matrix.add_apply, Matrix.one_apply_eq] at hi
  omega

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

theorem kernel_gram_nonunit (G J : Matrix ι ι ℤ) (S B : Matrix ι κ ℤ)
    (A U : Matrix κ κ ℤ) (k : ℕ)
    (hIso : J.transpose * G * J = G) (hJS : J * S = S * A)
    (hAU : A * U = 1) (hCyc : A ^ (2 ^ k) = -1)
    (hS : S = (1 - J) * B) : ¬IsUnit (S.transpose * G * S).det := by
  intro hunit
  let K := S.transpose * G
  let H := K * S
  let Q := H⁻¹ * K
  let P := S * Q
  have hH : IsUnit H.det := hunit
  have hQS : Q * S = 1 := by
    dsimp [Q, H]
    rw [Matrix.mul_assoc]
    exact Matrix.nonsing_inv_mul (K * S) hH
  have hPJ : P * J = J * P :=
    UnimodularProjection.projection_commutes G J S A U hunit hIso hJS hAU
  have hQJ : Q * J = A * Q := by
    calc
      Q * J = (Q * S) * (Q * J) := by rw [hQS, Matrix.one_mul]
      _ = Q * ((S * Q) * J) := by simp only [Matrix.mul_assoc]
      _ = Q * (J * (S * Q)) := by rw [hPJ]
      _ = (Q * (J * S)) * Q := by simp only [Matrix.mul_assoc]
      _ = (Q * (S * A)) * Q := by rw [hJS]
      _ = ((Q * S) * A) * Q := by simp only [Matrix.mul_assoc]
      _ = A * Q := by rw [hQS, Matrix.one_mul]
  have hπQ : (1 - A) * Q = Q * (1 - J) := by
    rw [Matrix.sub_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, hQJ]
  have hright : (1 - A) * (Q * B) = 1 := by
    calc
      (1 - A) * (Q * B) = ((1 - A) * Q) * B := (Matrix.mul_assoc _ _ _).symm
      _ = Q * ((1 - J) * B) := by rw [hπQ, Matrix.mul_assoc]
      _ = Q * S := by rw [← hS]
      _ = 1 := hQS
  exact one_sub_no_right_inverse A (Q * B) k hCyc hright

theorem kernel_gram_det_at_least_two
    (G J : Matrix ι ι ℤ) (S B : Matrix ι κ ℤ) (A U : Matrix κ κ ℤ) (k : ℕ)
    (hIso : J.transpose * G * J = G) (hJS : J * S = S * A)
    (hAU : A * U = 1) (hCyc : A ^ (2 ^ k) = -1) (hS : S = (1 - J) * B)
    (hpos : 0 < (S.transpose * G * S).det) : 2 ≤ (S.transpose * G * S).det := by
  have hn := kernel_gram_nonunit G J S B A U k hIso hJS hAU hCyc hS
  have hnotone : (S.transpose * G * S).det ≠ 1 := by
    intro h
    apply hn
    rw [h]
    exact isUnit_one
  omega

/-- The inverse action is explicit from the cyclotomic relation; no
additional inverse-action promise is needed for the determinant gap. -/
theorem kernel_gram_gap
    (G J : Matrix ι ι ℤ) (S B : Matrix ι κ ℤ) (A : Matrix κ κ ℤ) (k : ℕ)
    (hIso : J.transpose * G * J = G) (hJS : J * S = S * A)
    (hCyc : A ^ (2 ^ k) = -1) (hS : S = (1 - J) * B)
    (hpos : 0 < (S.transpose * G * S).det) : 2 ≤ (S.transpose * G * S).det := by
  have hn : 0 < 2 ^ k := Nat.two_pow_pos k
  have hp : A * A ^ (2 ^ k - 1) = A ^ (2 ^ k) := by
    rw [← pow_succ']
    congr 1
    omega
  have hAU : A * (-A ^ (2 ^ k - 1)) = 1 := by
    rw [Matrix.mul_neg, hp, hCyc, neg_neg]
  exact kernel_gram_det_at_least_two G J S B A (-A ^ (2 ^ k - 1)) k
    hIso hJS hAU hCyc hS hpos

end Rumor.RamifiedGramGap

#print axioms Rumor.RamifiedGramGap.one_sub_no_right_inverse
#print axioms Rumor.RamifiedGramGap.kernel_gram_nonunit
#print axioms Rumor.RamifiedGramGap.kernel_gram_det_at_least_two
#print axioms Rumor.RamifiedGramGap.kernel_gram_gap
