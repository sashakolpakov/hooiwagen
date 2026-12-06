import PhaseTower
import Mathlib.Data.ZMod.Basic
import Mathlib.Logic.Equiv.Fin.Basic

/-!
A deterministic quantum scalar lift: every adjacent-pair outcome is retained.
The measured coarse difference changes the known dual label and contributes
only a global phase. No postselection is required. The proof does not create
initial samples hiding an unknown shortest vector from a lattice basis.
-/

namespace Rumor.CoherentPhaseTower

open PhaseTower

variable {A : Type*} [AddCommGroup A]

theorem geometric_mod (J : AddMonoid.End A) (m t : ℕ) (s : A)
    (hm : geometric J m s = 0) (ht : t < 2 * m) :
    geometric J (t % m) s = geometric J t s := by
  by_cases h : t < m
  · rw [Nat.mod_eq_of_lt h]
  · have hle : m ≤ t := by omega
    rw [Nat.mod_eq_sub_mod hle, Nat.mod_eq_of_lt (show t - m < m by omega)]
    have he := geometric_add J (t - m) m s
    rw [Nat.sub_add_cancel hle, hm, map_zero, add_zero] at he
    exact he.symm

theorem pairing_power (B : A → A → ℤ) (J K : AddMonoid.End A)
    (hdual : ∀ y x, B y (J x) = B (K y) x) (d : ℕ) (y x : A) :
    B y ((J ^ d) x) = B ((K ^ d) y) x := by
  induction d generalizing x y with
  | zero => rfl
  | succ d ih =>
      rw [pow_succ]
      change B y ((J ^ d) (J x)) = _
      rw [ih, hdual, pow_succ']
      rfl

theorem shifted_phase (B : A → A → ℤ)
    (hadd : ∀ y x z, B y (x + z) = B y x + B y z)
    (J K : AddMonoid.End A) (hdual : ∀ y x, B y (J x) = B (K y) x)
    (z s : A) (m t d : ℕ) (hm : geometric J m s = 0) (ht : t + d < 2 * m) :
    B z (geometric J ((t + d) % m) s) =
      B z (geometric J d s) + B ((K ^ d) z) (geometric J t s) := by
  rw [geometric_mod J m (t + d) s hm ht, Nat.add_comm t d, geometric_add,
    hadd, pairing_power B J K hdual]

theorem phase_even_with_offset (B : A → A → ℤ)
    (hadd : ∀ y x z, B y (x + z) = B y x + B y z)
    (J K : AddMonoid.End A) (hdual : ∀ y x, B y (J x) = B (K y) x)
    (y z s : A) (m b d : ℕ) (hm : geometric J m s = 0) (hb : b < m) (hd : d < m) :
    B y (geometric J b s) + B z (geometric J ((b + d) % m) s) =
      B z (geometric J d s) + productPairing B ((K ^ d) z, y)
        (geometric (ScalarLift.twist J) (2 * b) (s, 0)) := by
  rw [shifted_phase B hadd J K hdual z s m b d hm (by omega), phase_even]
  omega

theorem phase_odd_with_offset (B : A → A → ℤ)
    (hadd : ∀ y x z, B y (x + z) = B y x + B y z)
    (J K : AddMonoid.End A) (hdual : ∀ y x, B y (J x) = B (K y) x)
    (y z s : A) (m b d : ℕ) (hm : geometric J m s = 0) (hb : b < m) (hd : d < m) :
    B y (geometric J b s) + B z (geometric J ((b + d + 1) % m) s) =
      B z (geometric J d s) + productPairing B ((K ^ d) z, y)
        (geometric (ScalarLift.twist J) (2 * b + 1) (s, 0)) := by
  rw [show b + d + 1 = (b + 1) + d by omega]
  rw [shifted_phase B hadd J K hdual z s m (b + 1) d hm (by omega), phase_odd]
  omega

theorem amplitude_even_with_offset {F : Type*} [Mul F] (χ : ℤ → F)
    (hχ : ∀ a b, χ (a + b) = χ a * χ b) (B : A → A → ℤ)
    (hadd : ∀ y x z, B y (x + z) = B y x + B y z)
    (J K : AddMonoid.End A) (hdual : ∀ y x, B y (J x) = B (K y) x)
    (y z s : A) (m b d : ℕ) (hm : geometric J m s = 0) (hb : b < m) (hd : d < m) :
    χ (B y (geometric J b s)) * χ (B z (geometric J ((b + d) % m) s)) =
      χ (B z (geometric J d s)) * χ (productPairing B ((K ^ d) z, y)
        (geometric (ScalarLift.twist J) (2 * b) (s, 0))) := by
  rw [← hχ, phase_even_with_offset B hadd J K hdual y z s m b d hm hb hd, hχ]

theorem amplitude_odd_with_offset {F : Type*} [Mul F] (χ : ℤ → F)
    (hχ : ∀ a b, χ (a + b) = χ a * χ b) (B : A → A → ℤ)
    (hadd : ∀ y x z, B y (x + z) = B y x + B y z)
    (J K : AddMonoid.End A) (hdual : ∀ y x, B y (J x) = B (K y) x)
    (y z s : A) (m b d : ℕ) (hm : geometric J m s = 0) (hb : b < m) (hd : d < m) :
    χ (B y (geometric J b s)) * χ (B z (geometric J ((b + d + 1) % m) s)) =
      χ (B z (geometric J d s)) * χ (productPairing B ((K ^ d) z, y)
        (geometric (ScalarLift.twist J) (2 * b + 1) (s, 0))) := by
  rw [← hχ, phase_odd_with_offset B hadd J K hdual y z s m b d hm hb hd, hχ]

def cyclicPowerEquiv (K : AddMonoid.End A) (m : ℕ) (hK : K ^ m = 1)
    (d : ℕ) (hd : d ≤ m) : A ≃+ A where
  toFun x := (K ^ d) x
  invFun x := (K ^ (m - d)) x
  left_inv x := by
    change (K ^ (m - d) * K ^ d) x = x
    rw [← pow_add, Nat.sub_add_cancel hd, hK]
    rfl
  right_inv x := by
    change (K ^ d * K ^ (m - d)) x = x
    rw [← pow_add, Nat.add_sub_of_le hd, hK]
    rfl
  map_add' := map_add (K ^ d)

def shiftedLabelEquiv (U : A ≃+ A) : (A × A) ≃ (A × A) where
  toFun p := (U p.2, p.1)
  invFun p := (p.2, U.symm p.1)
  left_inv p := by simp
  right_inv p := by simp

theorem shiftedLabelEquiv_apply (U : A ≃+ A) (y z : A) :
    shiftedLabelEquiv U (y, z) = (U z, y) := rfl

section IndexPermutation

variable {I B : Type*} [AddCommGroup I]

/-- Reversible modular subtraction followed by a permutation of bit fields.
The B register is measured; the Fin 2 register remains coherent. -/
def regroup (split : I ≃ B × Fin 2) : (I × I) ≃ B × (Fin 2 × I) where
  toFun p := let a := split (p.2 - p.1); (a.1, (a.2, p.1))
  invFun p := (p.2.2, p.2.2 + split.symm (p.1, p.2.1))
  left_inv p := by
    change (p.1, p.1 + split.symm (split (p.2 - p.1))) = p
    rw [split.symm_apply_apply]
    apply Prod.ext
    · rfl
    · dsimp; abel
  right_inv p := by
    have h : p.2.2 + split.symm (p.1, p.2.1) - p.2.2 = split.symm (p.1, p.2.1) := by abel
    dsimp
    rw [h, split.apply_symm_apply]

def outcomePairs [Fintype I] [DecidableEq I] (split : I ≃ B × Fin 2) (a : B) :
    Finset (I × I) := Finset.univ.image (fun p : Fin 2 × I => (regroup split).symm (a, p))

theorem outcomePairs_card [Fintype I] [DecidableEq I] (split : I ≃ B × Fin 2) (a : B) :
    (outcomePairs split a).card = 2 * Fintype.card I := by
  have hi : Function.Injective (fun p : Fin 2 × I => (regroup split).symm (a, p)) := by
    intro p q h
    exact (Prod.mk.inj ((regroup split).symm.injective h)).2
  rw [outcomePairs, Finset.card_image_of_injective _ hi]
  simp

theorem outcomePairs_iff [Fintype I] [DecidableEq I]
    (split : I ≃ B × Fin 2) (a : B) (p : I × I) :
    p ∈ outcomePairs split a ↔ (regroup split p).1 = a := by
  constructor
  · intro h
    obtain ⟨q, _, rfl⟩ := Finset.mem_image.mp h
    simp
  · intro h
    apply Finset.mem_image.mpr
    refine ⟨(regroup split p).2, Finset.mem_univ _, ?_⟩
    apply (regroup split).injective
    simp only [Equiv.apply_symm_apply]
    exact Prod.ext h.symm rfl

end IndexPermutation

def cyclicSplit (n : ℕ) : ZMod ((n + 1) * 2) ≃ Fin (n + 1) × Fin 2 :=
  (ZMod.finEquiv _).symm.toEquiv.trans finProdFinEquiv.symm

theorem cyclicSplit_reconstruct (n : ℕ) (a : Fin (n + 1)) (c : Fin 2) :
    (cyclicSplit n).symm (a, c) = (c.val + 2 * a.val : ZMod ((n + 1) * 2)) := by
  apply ZMod.val_injective
  change ((ZMod.finEquiv ((n + 1) * 2)) (finProdFinEquiv (a, c))).val = _
  have hv : ((ZMod.finEquiv ((n + 1) * 2)) (finProdFinEquiv (a, c))).val =
      c.val + 2 * a.val := by rfl
  rw [hv]
  have hc : (c.val + 2 * a.val : ZMod ((n + 1) * 2)) =
      ((c.val + 2 * a.val : ℕ) : ZMod ((n + 1) * 2)) := by simp
  rw [hc, ZMod.val_natCast]
  exact (Nat.mod_eq_of_lt (show c.val + 2 * a.val < (n + 1) * 2 by omega)).symm

theorem regroup_cyclic_inverse (n : ℕ) (a : Fin (n + 1)) (c : Fin 2)
    (b : ZMod ((n + 1) * 2)) :
    (regroup (cyclicSplit n)).symm (a, (c, b)) =
      (b, b + (c.val + 2 * a.val : ZMod ((n + 1) * 2))) := by
  change (b, b + (cyclicSplit n).symm (a, c)) = _
  rw [cyclicSplit_reconstruct]

/-- There are exactly two fresh inputs per output at each tower level. -/
def deterministicCopies : ℕ → ℕ
  | 0 => 1
  | k + 1 => 2 * deterministicCopies k

theorem deterministicCopies_eq (k : ℕ) : deterministicCopies k = 2 ^ k := by
  induction k with
  | zero => rfl
  | succ k ih => rw [deterministicCopies, ih, pow_succ]; omega

end Rumor.CoherentPhaseTower
