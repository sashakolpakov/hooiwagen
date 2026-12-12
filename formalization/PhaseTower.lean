import ScalarLift
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Finset.Card

/-!
An explicit coherent scalar-extension step for cyclotomic phase states.
Two m-branch states are projected onto the UNION of two modular diagonals,
retaining their relative coherence, then interleaved into a 2m-branch state.
This file checks the underlying trajectories, phase labels, accepted-branch
count, and sample recurrence. It neither supplies unknown shortest-vector
phase samples nor proves the universal quantum exact-SVP theorem.
-/

namespace Rumor.PhaseTower

variable {A : Type*} [AddCommGroup A]

def geometric (J : AddMonoid.End A) : ℕ → A → A
  | 0, _ => 0
  | b + 1, s => geometric J b s + (J ^ b) s

theorem geometric_add (J : AddMonoid.End A) (b c : ℕ) (s : A) :
    geometric J (b + c) s = geometric J b s + (J ^ b) (geometric J c s) := by
  induction c with
  | zero => simp [geometric]
  | succ c ih =>
      rw [Nat.add_succ, geometric, ih, geometric, map_add, pow_add]
      exact add_assoc _ _ _

theorem geometric_full_turn (J : AddMonoid.End A) (n : ℕ)
    (hJ : J ^ n = -1) (s : A) : geometric J (2 * n) s = 0 := by
  rw [two_mul, geometric_add, hJ]
  change geometric J n s + -geometric J n s = 0
  exact add_neg_cancel _

theorem twist_power_odd (J : AddMonoid.End A) (b : ℕ) (s : A) :
    (ScalarLift.twist J ^ (2 * b + 1)) (s, 0) = (0, (J ^ b) s) := by
  rw [pow_succ]
  change (ScalarLift.twist J ^ (2 * b)) (J 0, s) = _
  rw [map_zero]
  rw [ScalarLift.twist_power_even]
  simp

theorem geometric_twist_even (J : AddMonoid.End A) (b : ℕ) (s : A) :
    geometric (ScalarLift.twist J) (2 * b) (s, 0) =
      (geometric J b s, geometric J b s) := by
  induction b with
  | zero => rfl
  | succ b ih =>
      rw [show 2 * (b + 1) = (2 * b + 1) + 1 by omega]
      rw [geometric, geometric, ih, twist_power_odd, ScalarLift.twist_power_even]
      simp only [map_zero, geometric]
      ext <;> simp

theorem geometric_twist_odd (J : AddMonoid.End A) (b : ℕ) (s : A) :
    geometric (ScalarLift.twist J) (2 * b + 1) (s, 0) =
      (geometric J (b + 1) s, geometric J b s) := by
  rw [geometric, geometric_twist_even, ScalarLift.twist_power_even]
  simp only [map_zero, geometric]
  ext <;> simp

/-- The modular successor causes no phase error at the wraparound branch. -/
theorem geometric_wrap (J : AddMonoid.End A) (m : ℕ) (s : A)
    (hm : geometric J m s = 0) (b : Fin m) :
    geometric J ((b.val + 1) % m) s = geometric J (b.val + 1) s := by
  by_cases hb : b.val + 1 < m
  · rw [Nat.mod_eq_of_lt hb]
  · have he : b.val + 1 = m := by omega
    rw [he, Nat.mod_self, geometric, hm]

def productPairing {C : Type*} [AddCommMonoid C] (B : A → A → C)
    (y x : A × A) : C := B y.1 x.1 + B y.2 x.2

theorem phase_even {C : Type*} [AddCommMonoid C] (B : A → A → C)
    (J : AddMonoid.End A) (y z s : A) (b : ℕ) :
    productPairing B (z, y) (geometric (ScalarLift.twist J) (2 * b) (s, 0)) =
      B y (geometric J b s) + B z (geometric J b s) := by
  rw [geometric_twist_even]
  exact add_comm _ _

theorem phase_odd {C : Type*} [AddCommMonoid C] (B : A → A → C)
    (J : AddMonoid.End A) (y z s : A) (b : ℕ) :
    productPairing B (z, y) (geometric (ScalarLift.twist J) (2 * b + 1) (s, 0)) =
      B y (geometric J b s) + B z (geometric J (b + 1) s) := by
  rw [geometric_twist_odd]
  exact add_comm _ _

theorem phase_odd_modular {C : Type*} [AddCommMonoid C] (B : A → A → C)
    (J : AddMonoid.End A) (y z s : A) (m : ℕ)
    (hm : geometric J m s = 0) (b : Fin m) :
    productPairing B (z, y) (geometric (ScalarLift.twist J) (2 * b.val + 1) (s, 0)) =
      B y (geometric J b.val s) + B z (geometric J ((b.val + 1) % m) s) := by
  rw [geometric_wrap J m s hm b]
  exact phase_odd B J y z s b.val

/-- Pointwise tensor amplitudes agree after the coherent two-diagonal map.
For actual phase states, chi(t)=exp(2*pi*i*t/Q). -/
theorem amplitude_even {K : Type*} [Mul K] (χ : ℤ → K)
    (hχ : ∀ a b, χ (a + b) = χ a * χ b) (B : A → A → ℤ)
    (J : AddMonoid.End A) (y z s : A) (b : ℕ) :
    χ (B y (geometric J b s)) * χ (B z (geometric J b s)) =
      χ (productPairing B (z, y)
        (geometric (ScalarLift.twist J) (2 * b) (s, 0))) := by
  rw [← hχ, phase_even]

theorem amplitude_odd {K : Type*} [Mul K] (χ : ℤ → K)
    (hχ : ∀ a b, χ (a + b) = χ a * χ b) (B : A → A → ℤ)
    (J : AddMonoid.End A) (y z s : A) (m : ℕ)
    (hm : geometric J m s = 0) (b : Fin m) :
    χ (B y (geometric J b.val s)) * χ (B z (geometric J ((b.val + 1) % m) s)) =
      χ (productPairing B (z, y)
        (geometric (ScalarLift.twist J) (2 * b.val + 1) (s, 0))) := by
  rw [← hχ, phase_odd_modular B J y z s m hm b]

def labelSwap : (A × A) ≃ (A × A) := Equiv.prodComm A A

omit [AddCommGroup A] in
theorem labelSwap_apply (y z : A) : labelSwap (y, z) = (z, y) := rfl

omit [AddCommGroup A] in
theorem labelSwap_involution (p : A × A) : labelSwap (labelSwap p) = p := rfl

section BranchCount

variable {I : Type*} [AddGroup I] [DecidableEq I] [Fintype I]

def diagonalPair (step : I) (cb : Bool × I) : I × I :=
  (cb.2, cb.2 + if cb.1 then step else 0)

omit [DecidableEq I] [Fintype I] in
theorem diagonalPair_injective (step : I) (hs : step ≠ 0) :
    Function.Injective (diagonalPair step) := by
  rintro ⟨c, b⟩ ⟨d, t⟩ h
  have hb := congrArg Prod.fst h
  change b = t at hb
  subst t
  have hc := congrArg Prod.snd h
  change b + (if c then step else 0) = b + (if d then step else 0) at hc
  have he := add_left_cancel hc
  cases c <;> cases d <;> simp_all

def acceptedPairs (step : I) : Finset (I × I) :=
  Finset.univ.image (diagonalPair step)

theorem acceptedPairs_iff (step : I) (p : I × I) :
    p ∈ acceptedPairs step ↔ p.2 = p.1 ∨ p.2 = p.1 + step := by
  constructor
  · intro h
    obtain ⟨⟨c, b⟩, _, hp⟩ := Finset.mem_image.mp h
    subst p
    cases c <;> simp [diagonalPair]
  · intro h
    apply Finset.mem_image.mpr
    rcases h with h | h
    · exact ⟨(false, p.1), Finset.mem_univ _, Prod.ext rfl (by simp [diagonalPair, h])⟩
    · exact ⟨(true, p.1), Finset.mem_univ _, Prod.ext rfl (by simp [diagonalPair, h])⟩

theorem acceptedPairs_card (step : I) (hs : step ≠ 0) :
    (acceptedPairs step).card = 2 * Fintype.card I := by
  rw [acceptedPairs, Finset.card_image_of_injective _ (diagonalPair_injective step hs)]
  simp

end BranchCount

/-- Expected raw-copy recurrence for heralded fresh-input retries. Its
probabilistic interpretation is separate from the arithmetic bound below. -/
def inputCopies : ℕ → ℕ
  | 0 => 1
  | k + 1 => 2 ^ (k + 1) * inputCopies k

theorem inputCopies_le (k : ℕ) : inputCopies k ≤ 2 ^ (k ^ 2) := by
  induction k with
  | zero => simp [inputCopies]
  | succ k ih =>
      rw [inputCopies]
      calc
        2 ^ (k + 1) * inputCopies k ≤ 2 ^ (k + 1) * 2 ^ (k ^ 2) := Nat.mul_le_mul_left _ ih
        _ = 2 ^ ((k + 1) + k ^ 2) := (pow_add ..).symm
        _ ≤ 2 ^ ((k + 1) ^ 2) := by
          apply Nat.pow_le_pow_right (by decide : 0 < (2 : ℕ))
          nlinarith

def extensionCopies (n : ℕ) : ℕ → ℕ
  | 0 => 1
  | k + 1 => (2 * n * 2 ^ k) * extensionCopies n k

theorem extensionCopies_eq (n k : ℕ) : extensionCopies n k = n ^ k * inputCopies k := by
  induction k with
  | zero => simp [extensionCopies, inputCopies]
  | succ k ih =>
      rw [extensionCopies, ih, inputCopies, pow_succ, pow_succ]
      ring

theorem extensionCopies_le (n k : ℕ) :
    extensionCopies n k ≤ n ^ k * 2 ^ (k ^ 2) := by
  rw [extensionCopies_eq]
  exact Nat.mul_le_mul_left _ (inputCopies_le k)

end Rumor.PhaseTower
