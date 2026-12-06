import Mathlib.Algebra.Polynomial.Inductions
import Mathlib.Algebra.Polynomial.Eval.Coeff
import Mathlib.RingTheory.Ideal.Quotient.Basic

/-!
The algebraic multiplicity step for mixed auxiliary forms.

For a shifted factorization `P = H^r * J`, reduction modulo the
constant coefficient of the shifted `H` makes that factor divisible
by the shift variable. The coefficient of order `r` is then exactly
`H₁^r * J₀`, and every lower coefficient vanishes. If the coefficient
quotient is a domain and both displayed factors are nonzero there,
the coefficient of order `r` remains nonzero.

The shift is supplied as a ring homomorphism into a polynomial ring.
This file does not assert the analytic derivative bounds, construction
of mixed forms, the nondivisibility of a particular directional
derivative, the cap argument, or a complete SVP running-time theorem.
-/

namespace Rumor.MixedFormDescent

open Polynomial

section Coefficients

variable {A : Type*} [CommRing A]

/-- A polynomial with zero constant coefficient has the displayed
factorization by the shift variable. -/
theorem power_mul_eq_X_power_mul (H J : A[X]) (r : ℕ)
    (hH : H.coeff 0 = 0) :
    H ^ r * J = X ^ r * (H.divX ^ r * J) := by
  have hfactor : H = X * H.divX := by
    simpa [hH] using (X_mul_divX_add H).symm
  calc
    H ^ r * J = (X * H.divX) ^ r * J := congrArg (fun p => p ^ r * J) hfactor
    _ = X ^ r * (H.divX ^ r * J) := by rw [mul_pow, mul_assoc]

/-- This is the Hasse-coefficient identity; it uses no factorials
and is valid in every commutative ring. -/
theorem coefficient_at_multiplicity (H J : A[X]) (r : ℕ)
    (hH : H.coeff 0 = 0) :
    (H ^ r * J).coeff r = (H.coeff 1) ^ r * J.coeff 0 := by
  rw [power_mul_eq_X_power_mul H J r hH]
  have hcoeff := coeff_X_pow_mul (H.divX ^ r * J) r 0
  rw [zero_add] at hcoeff
  rw [hcoeff]
  rw [mul_coeff_zero]
  have hpow : (H.divX ^ r).coeff 0 = (H.divX.coeff 0) ^ r :=
    map_pow (Polynomial.constantCoeff (R := A)) H.divX r
  rw [hpow]
  simp only [Polynomial.coeff_divX, zero_add]

/-- Every coefficient strictly below the multiplicity vanishes. -/
theorem coefficient_below_multiplicity (H J : A[X]) (r n : ℕ)
    (hH : H.coeff 0 = 0) (hn : n < r) :
    (H ^ r * J).coeff n = 0 := by
  rw [power_mul_eq_X_power_mul H J r hH, coeff_X_pow_mul']
  simp [not_le.mpr hn]

end Coefficients

section Reduction

variable {A B : Type*} [CommRing A] [CommRing B]

/-- Reducing coefficients commutes with the multiplicity coefficient.
The reduction need not be injective. -/
theorem mapped_coefficient_at_multiplicity (φ : A →+* B)
    (H J : A[X]) (r : ℕ) (hH : φ (H.coeff 0) = 0) :
    φ ((H ^ r * J).coeff r) = φ (H.coeff 1) ^ r * φ (J.coeff 0) := by
  have hzero : (H.map φ).coeff 0 = 0 := by simpa using hH
  have h := coefficient_at_multiplicity (H.map φ) (J.map φ) r hzero
  rw [← Polynomial.map_pow, ← Polynomial.map_mul, Polynomial.coeff_map] at h
  simpa only [Polynomial.coeff_map] using h

theorem mapped_coefficient_below_multiplicity (φ : A →+* B)
    (H J : A[X]) (r n : ℕ) (hH : φ (H.coeff 0) = 0) (hn : n < r) :
    φ ((H ^ r * J).coeff n) = 0 := by
  have hzero : (H.map φ).coeff 0 = 0 := by simpa using hH
  have h := coefficient_below_multiplicity (H.map φ) (J.map φ) r n hzero hn
  rw [← Polynomial.map_pow, ← Polynomial.map_mul, Polynomial.coeff_map] at h
  exact h

/-- In a quotient domain the exact multiplicity coefficient is nonzero
provided the first shifted factor coefficient and residual factor survive. -/
theorem mapped_coefficient_nonzero [IsDomain B]
    (φ : A →+* B) (H J : A[X]) (r : ℕ)
    (hH : φ (H.coeff 0) = 0)
    (hHone : φ (H.coeff 1) ≠ 0) (hJ : φ (J.coeff 0) ≠ 0) :
    φ ((H ^ r * J).coeff r) ≠ 0 := by
  rw [mapped_coefficient_at_multiplicity φ H J r hH]
  exact mul_ne_zero (pow_ne_zero r hHone) hJ

end Reduction

section PrimeQuotient

variable {A : Type*} [CommRing A]

/-- Specialization to reduction by a prime ideal. No irreducibility or
primality theorem for an unspecified mixed factor is assumed implicitly. -/
theorem coefficient_not_mem_prime (I : Ideal A) [I.IsPrime]
    (H J : A[X]) (r : ℕ) (hHzero : H.coeff 0 ∈ I)
    (hHone : H.coeff 1 ∉ I) (hJ : J.coeff 0 ∉ I) :
    (H ^ r * J).coeff r ∉ I := by
  have hzero : Ideal.Quotient.mk I (H.coeff 0) = 0 :=
    Ideal.Quotient.eq_zero_iff_mem.mpr hHzero
  have hone : Ideal.Quotient.mk I (H.coeff 1) ≠ 0 := by
    intro h
    exact hHone (Ideal.Quotient.eq_zero_iff_mem.mp h)
  have hj : Ideal.Quotient.mk I (J.coeff 0) ≠ 0 := by
    intro h
    exact hJ (Ideal.Quotient.eq_zero_iff_mem.mp h)
  intro hmem
  exact mapped_coefficient_nonzero (Ideal.Quotient.mk I) H J r hzero hone hj
    (Ideal.Quotient.eq_zero_iff_mem.mpr hmem)

end PrimeQuotient

section Shift

variable {R A B : Type*} [CommRing R] [CommRing A] [CommRing B]

/-- The shift preserves a factorization because it is a ring map. -/
theorem shifted_factor_coefficient (shift : R →+* A[X]) (φ : A →+* B)
    (P H J : R) (r : ℕ) (hP : P = H ^ r * J)
    (hHzero : φ ((shift H).coeff 0) = 0) :
    φ ((shift P).coeff r) =
      φ ((shift H).coeff 1) ^ r * φ ((shift J).coeff 0) := by
  rw [hP, map_mul, map_pow]
  exact mapped_coefficient_at_multiplicity φ (shift H) (shift J) r hHzero

theorem shifted_factor_coefficient_nonzero [IsDomain B]
    (shift : R →+* A[X]) (φ : A →+* B)
    (P H J : R) (r : ℕ) (hP : P = H ^ r * J)
    (hHzero : φ ((shift H).coeff 0) = 0)
    (hHone : φ ((shift H).coeff 1) ≠ 0)
    (hJ : φ ((shift J).coeff 0) ≠ 0) :
    φ ((shift P).coeff r) ≠ 0 := by
  rw [shifted_factor_coefficient shift φ P H J r hP hHzero]
  exact mul_ne_zero (pow_ne_zero r hHone) hJ

/-- Exact first nonzero order in the reduced shifted polynomial. -/
theorem shifted_factor_exact_multiplicity [IsDomain B]
    (shift : R →+* A[X]) (φ : A →+* B)
    (P H J : R) (r : ℕ) (hP : P = H ^ r * J)
    (hHzero : φ ((shift H).coeff 0) = 0)
    (hHone : φ ((shift H).coeff 1) ≠ 0)
    (hJ : φ ((shift J).coeff 0) ≠ 0) :
    (∀ n < r, φ ((shift P).coeff n) = 0) ∧ φ ((shift P).coeff r) ≠ 0 := by
  constructor
  · intro n hn
    rw [hP, map_mul, map_pow]
    exact mapped_coefficient_below_multiplicity φ (shift H) (shift J) r n hHzero hn
  · exact shifted_factor_coefficient_nonzero shift φ P H J r hP hHzero hHone hJ

end Shift

section FactorIdeal

variable {A : Type*} [CommRing A]

/-- Application to the ideal of the original mixed factor. The zero-order
shift identity is stated for the two actual factors used by the proof. -/
theorem shift_coefficient_not_mem_factor_ideal
    (shift : A →+* A[X]) (H J : A) (r : ℕ)
    [(Ideal.span ({H} : Set A)).IsPrime]
    (hHconstant : (shift H).coeff 0 = H)
    (hJconstant : (shift J).coeff 0 = J)
    (hHone : (shift H).coeff 1 ∉ Ideal.span ({H} : Set A))
    (hJ : J ∉ Ideal.span ({H} : Set A)) :
    (shift (H ^ r * J)).coeff r ∉ Ideal.span ({H} : Set A) := by
  rw [map_mul, map_pow]
  apply coefficient_not_mem_prime (Ideal.span ({H} : Set A)) (shift H) (shift J) r
  · rw [hHconstant]
    exact Ideal.subset_span (Set.mem_singleton H)
  · exact hHone
  · simpa only [hJconstant] using hJ

/-- The multiplicity coefficient has stripped off the original factor. -/
theorem factor_not_dvd_shift_coefficient
    (shift : A →+* A[X]) (H J : A) (r : ℕ)
    [(Ideal.span ({H} : Set A)).IsPrime]
    (hHconstant : (shift H).coeff 0 = H)
    (hJconstant : (shift J).coeff 0 = J)
    (hHone : (shift H).coeff 1 ∉ Ideal.span ({H} : Set A))
    (hJ : J ∉ Ideal.span ({H} : Set A)) :
    ¬ H ∣ (shift (H ^ r * J)).coeff r := by
  simpa only [Ideal.mem_span_singleton] using
    shift_coefficient_not_mem_factor_ideal shift H J r hHconstant hJconstant hHone hJ

end FactorIdeal

#print axioms coefficient_at_multiplicity
#print axioms mapped_coefficient_at_multiplicity
#print axioms mapped_coefficient_nonzero
#print axioms coefficient_not_mem_prime
#print axioms shifted_factor_coefficient_nonzero
#print axioms shifted_factor_exact_multiplicity
#print axioms shift_coefficient_not_mem_factor_ideal
#print axioms factor_not_dvd_shift_coefficient

end Rumor.MixedFormDescent
