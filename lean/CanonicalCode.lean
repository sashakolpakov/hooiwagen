import SmallModulusRecovery
import Mathlib.Data.Int.ModEq

/-!
Exact scalar restoration for the conditioned odd-code interface.

The scalar S is the actual geometric endomorphism 1+J+...+J^(n-1),
with pi=1-J and J^n=-1. On a twice-saturated J-stable additive subgroup
I, it sends delta+pi I exactly to I intersect (S delta + 2 ambient).
For integer coefficient vectors and an odd S delta, this is precisely
the all-odd coefficient code. Transport of the decision predicate and
strict even-kernel gap is included.

Twice-saturation and J-stability are explicit hypotheses, supplied in
the mathematical interface by I=W intersect Z^N. The frame theorem,
rational-subspace construction, spectral bounds and optimizer runtime
are not formalized in this file.
-/

namespace Rumor.CanonicalCode

section Scalar

variable {A : Type*} [AddCommGroup A]

def scalar (J : AddMonoid.End A) (n : ℕ) : AddMonoid.End A where
  toFun := PhaseTower.geometric J n
  map_zero' := by
    induction n with
    | zero => rfl
    | succ n ih => simp only [PhaseTower.geometric, map_zero, ih, add_zero]
  map_add' x y := by
    induction n with
    | zero => simp [PhaseTower.geometric]
    | succ n ih =>
        simp only [PhaseTower.geometric, map_add, ih]
        abel

theorem scalar_commutes (J : AddMonoid.End A) (n : ℕ) (x : A) :
    scalar J n (J x) = J (scalar J n x) := by
  change PhaseTower.geometric J n (J x) = J (PhaseTower.geometric J n x)
  induction n with
  | zero => simp [PhaseTower.geometric]
  | succ n ih =>
      rw [PhaseTower.geometric, ih, PhaseTower.geometric, map_add]
      congr 1
      change ((J ^ n) * J) x = (J * (J ^ n)) x
      rw [← pow_succ, ← pow_succ']

theorem pi_scalar (J : AddMonoid.End A) (n : ℕ)
    (hJ : J ^ n = -1) (x : A) :
    (1 - J) (scalar J n x) = x + x := by
  change (1 - J) (PhaseTower.geometric J n x) = x + x
  simpa only [two_nsmul] using
    SmallModulusRecovery.one_sub_geometric_cyclotomic J n hJ x

theorem scalar_pi (J : AddMonoid.End A) (n : ℕ)
    (hJ : J ^ n = -1) (x : A) :
    scalar J n ((1 - J) x) = x + x := by
  change scalar J n (x - J x) = x + x
  rw [map_sub, scalar_commutes]
  exact pi_scalar J n hJ x

theorem inverse_half_iff (J : AddMonoid.End A) (n : ℕ)
    (hJ : J ^ n = -1) (hdouble : Function.Injective (fun x : A => x + x))
    (x y : A) : scalar J n x = y ↔ (1 - J) y = x + x := by
  constructor
  · intro h
    rw [← h, pi_scalar J n hJ]
  · intro h
    have hh := congrArg (scalar J n) h
    rw [scalar_pi J n hJ, map_add] at hh
    exact (hdouble hh).symm

theorem scalar_injective (J : AddMonoid.End A) (n : ℕ)
    (hJ : J ^ n = -1) (hdouble : Function.Injective (fun x : A => x + x)) :
    Function.Injective (scalar J n) := by
  intro x y h
  apply hdouble
  change x + x = y + y
  rw [← pi_scalar J n hJ x, ← pi_scalar J n hJ y, h]

theorem pi_injective (J : AddMonoid.End A) (n : ℕ)
    (hJ : J ^ n = -1) (hdouble : Function.Injective (fun x : A => x + x)) :
    Function.Injective (1 - J : AddMonoid.End A) := by
  intro x y h
  apply hdouble
  change x + x = y + y
  rw [← scalar_pi J n hJ x, ← scalar_pi J n hJ y, h]

theorem power_mem (I : AddSubgroup A) (J : AddMonoid.End A)
    (hI : ∀ x ∈ I, J x ∈ I) (k : ℕ) (x : A) (hx : x ∈ I) :
    (J ^ k) x ∈ I := by
  induction k with
  | zero => simpa using hx
  | succ k ih =>
      rw [pow_succ']
      exact hI _ ih

theorem scalar_mem (I : AddSubgroup A) (J : AddMonoid.End A)
    (hI : ∀ x ∈ I, J x ∈ I) (n : ℕ) (x : A) (hx : x ∈ I) :
    scalar J n x ∈ I := by
  change PhaseTower.geometric J n x ∈ I
  induction n with
  | zero => exact I.zero_mem
  | succ n ih => exact I.add_mem ih (power_mem I J hI n x hx)

theorem pi_mem (I : AddSubgroup A) (J : AddMonoid.End A)
    (hI : ∀ x ∈ I, J x ∈ I) (x : A) (hx : x ∈ I) :
    (1 - J) x ∈ I := by
  change x - J x ∈ I
  exact I.sub_mem hx (hI x hx)

def Primitive (I : AddSubgroup A) (J : AddMonoid.End A) (δ x : A) : Prop :=
  x ∈ I ∧ ∃ z ∈ I, x = δ + (1 - J) z

def DoubledCoset (I : AddSubgroup A) (a y : A) : Prop :=
  y ∈ I ∧ ∃ z : A, y = a + (z + z)

theorem scalar_coset_image (I : AddSubgroup A) (J : AddMonoid.End A)
    (n : ℕ) (hJ : J ^ n = -1) (hI : ∀ x ∈ I, J x ∈ I)
    (hsat : ∀ z : A, z + z ∈ I → z ∈ I) (δ : A) (hδ : δ ∈ I) (y : A) :
    DoubledCoset I (scalar J n δ) y ↔
      ∃ x, Primitive I J δ x ∧ scalar J n x = y := by
  constructor
  · rintro ⟨hyI, z, hy⟩
    have hz : z ∈ I := by
      apply hsat
      have hh := I.sub_mem hyI (scalar_mem I J hI n δ hδ)
      simpa [hy] using hh
    refine ⟨δ + (1 - J) z, ⟨I.add_mem hδ (pi_mem I J hI z hz), z, hz, rfl⟩, ?_⟩
    rw [map_add, scalar_pi J n hJ]
    exact hy.symm
  · rintro ⟨x, ⟨hxI, z, hz, hx⟩, hxy⟩
    rw [← hxy]
    refine ⟨scalar_mem I J hI n x hxI, z, ?_⟩
    rw [hx, map_add, scalar_pi J n hJ]

theorem kernel_gap_transfer {E : Type*} [Preorder E]
    (I : AddSubgroup A) (J : AddMonoid.End A) (n : ℕ) (hJ : J ^ n = -1)
    (q : A → E) (B : E)
    (hgap : ∀ z ∈ I, z ≠ 0 → B < q (z + z)) :
    ∀ u, (∃ z ∈ I, u = (1 - J) z) → u ≠ 0 → B < q (scalar J n u) := by
  rintro u ⟨z, hz, rfl⟩ hu
  rw [scalar_pi J n hJ]
  apply hgap z hz
  intro hzero
  exact hu (by simp [hzero])

end Scalar

section Coefficients

abbrev Vec (d : ℕ) := Fin d → ℤ

def AllOdd {d : ℕ} (y : Vec d) : Prop := ∀ i, ∃ k : ℤ, y i = 2 * k + 1

theorem allOdd_iff_double_coset {d : ℕ} (a y : Vec d) (ha : AllOdd a) :
    AllOdd y ↔ ∃ z : Vec d, y = a + (z + z) := by
  constructor
  · intro hy
    classical
    choose k hk using hy
    choose l hl using ha
    refine ⟨fun i => k i - l i, ?_⟩
    funext i
    have hki := hk i
    have hli := hl i
    change y i = a i + ((k i - l i) + (k i - l i))
    omega
  · rintro ⟨z, rfl⟩ i
    obtain ⟨k, hk⟩ := ha i
    refine ⟨k + z i, ?_⟩
    change a i + (z i + z i) = 2 * (k + z i) + 1
    omega

theorem double_injective (d : ℕ) :
    Function.Injective (fun x : Vec d => x + x) := by
  intro x y h
  funext i
  have hh := congrArg (fun v : Vec d => v i) h
  change x i + x i = y i + y i at hh
  omega

/-- The actual all-odd coefficient interface, with no assumed optimizer. -/
theorem odd_code_restoration {d : ℕ} (I : AddSubgroup (Vec d))
    (J : AddMonoid.End (Vec d)) (n : ℕ) (hJ : J ^ n = -1)
    (hI : ∀ x ∈ I, J x ∈ I)
    (hsat : ∀ z : Vec d, z + z ∈ I → z ∈ I)
    (δ : Vec d) (hδ : δ ∈ I) (hodd : AllOdd (scalar J n δ)) (y : Vec d) :
    (y ∈ I ∧ AllOdd y) ↔
      ∃ x, Primitive I J δ x ∧ scalar J n x = y := by
  rw [allOdd_iff_double_coset (scalar J n δ) y hodd]
  exact scalar_coset_image I J n hJ hI hsat δ hδ y

theorem odd_code_decision {d : ℕ} {E : Type*} [Preorder E]
    (I : AddSubgroup (Vec d)) (J : AddMonoid.End (Vec d)) (n : ℕ)
    (hJ : J ^ n = -1) (hI : ∀ x ∈ I, J x ∈ I)
    (hsat : ∀ z : Vec d, z + z ∈ I → z ∈ I)
    (δ : Vec d) (hδ : δ ∈ I) (hodd : AllOdd (scalar J n δ))
    (q : Vec d → E) (B : E) :
    (∃ x, Primitive I J δ x ∧ q (scalar J n x) ≤ B) ↔
      ∃ y, y ∈ I ∧ AllOdd y ∧ q y ≤ B := by
  constructor
  · rintro ⟨x, hx, hq⟩
    have hy := (odd_code_restoration I J n hJ hI hsat δ hδ hodd
      (scalar J n x)).mpr ⟨x, hx, rfl⟩
    exact ⟨scalar J n x, hy.1, hy.2, hq⟩
  · rintro ⟨y, hyI, hyodd, hq⟩
    obtain ⟨x, hx, hxy⟩ := (odd_code_restoration I J n hJ hI hsat δ hδ hodd y).mp
      ⟨hyI, hyodd⟩
    exact ⟨x, hx, by simpa only [hxy] using hq⟩

theorem coefficient_inverse_half {d : ℕ} (J : AddMonoid.End (Vec d))
    (n : ℕ) (hJ : J ^ n = -1) (x y : Vec d) :
    scalar J n x = y ↔ (1 - J) y = x + x :=
  inverse_half_iff J n hJ (double_injective d) x y

end Coefficients

end Rumor.CanonicalCode
