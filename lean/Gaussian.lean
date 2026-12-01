import Mathlib.Data.Int.ModEq
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! A rank-one test family in Z[i], represented by its real and imaginary parts.
All parameters below are arbitrary integers, not finite numerical tests. -/

namespace Rumor.Gaussian

def normSq (v : ℤ × ℤ) : ℤ := v.1 ^ 2 + v.2 ^ 2

/-- Multiplication by a+i. Its image is the principal ideal (a+i)Z[i]. -/
def mulGenerator (a : ℤ) (v : ℤ × ℤ) : ℤ × ℤ :=
  (a * v.1 - v.2, v.1 + a * v.2)

def inIdeal (a : ℤ) (v : ℤ × ℤ) : Prop := ∃ u, mulGenerator a u = v

/-- Exact norm multiplicativity for this family. -/
theorem norm_mulGenerator (a : ℤ) (v : ℤ × ℤ) :
    normSq (mulGenerator a v) = (a ^ 2 + 1) * normSq v := by
  simp only [normSq, mulGenerator]
  ring

theorem normSq_ge_one {v : ℤ × ℤ} (hv : v ≠ (0, 0)) : 1 ≤ normSq v := by
  rcases v with ⟨x, y⟩
  have hv' : x ≠ 0 ∨ y ≠ 0 := by
    by_cases hx : x = 0
    · right
      intro hy
      exact hv (Prod.ext hx hy)
    · exact Or.inl hx
  rcases hv' with hx | hy
  · have h := sq_pos_of_ne_zero hx
    have := sq_nonneg y
    dsimp [normSq]
    omega
  · have h := sq_pos_of_ne_zero hy
    have := sq_nonneg x
    dsimp [normSq]
    omega

/-- An actual exact SVP solution, with no oracle: return a+i. -/
theorem generator_is_shortest (a : ℤ) :
    inIdeal a (a, 1) ∧ (a, (1 : ℤ)) ≠ (0, 0) ∧
      ∀ v, inIdeal a v → v ≠ (0, 0) → normSq (a, 1) ≤ normSq v := by
  refine ⟨?_, by simp, ?_⟩
  · exact ⟨(1, 0), by simp [mulGenerator]⟩
  · intro v hv hn
    obtain ⟨u, rfl⟩ := hv
    have hu : u ≠ (0, 0) := by
      intro hu
      apply hn
      simp [hu, mulGenerator]
    have hnorm := normSq_ge_one hu
    have hpos : 0 ≤ a ^ 2 + 1 := by nlinarith [sq_nonneg a]
    have hmul := mul_le_mul_of_nonneg_left hnorm hpos
    rw [norm_mulGenerator]
    simpa [normSq] using hmul

/-- Exact gluing condition after splitting Z[i] = Z ⊕ i Z. -/
theorem membership_iff_congruence (a x y : ℤ) :
    inIdeal a (x, y) ↔ (a ^ 2 + 1) ∣ x - a * y := by
  constructor
  · rintro ⟨⟨s, t⟩, h⟩
    have hx : a * s - t = x := congrArg Prod.fst h
    have hy : s + a * t = y := congrArg Prod.snd h
    refine ⟨-t, ?_⟩
    rw [← hx, ← hy]
    ring
  · rintro ⟨d, hd⟩
    refine ⟨(y + a * d, -d), ?_⟩
    apply Prod.ext <;> dsimp [mulGenerator] <;> nlinarith

theorem first_projection_surjective (a x : ℤ) : ∃ y, inIdeal a (x, y) := by
  exact ⟨-a * x, (-0, -x), by simp [mulGenerator]⟩

theorem second_projection_surjective (a y : ℤ) : ∃ x, inIdeal a (x, y) := by
  exact ⟨a * y, (y, 0), by simp [mulGenerator]⟩

theorem first_kernel (a x : ℤ) : inIdeal a (x, 0) ↔ (a ^ 2 + 1) ∣ x := by
  simpa using membership_iff_congruence a x 0

theorem second_kernel (a y : ℤ) : inIdeal a (0, y) ↔ (a ^ 2 + 1) ∣ y := by
  constructor
  · intro h
    obtain ⟨⟨s, t⟩, he⟩ := h
    have hs : a * s - t = 0 := congrArg Prod.fst he
    have ht : s + a * t = y := congrArg Prod.snd he
    refine ⟨s, ?_⟩
    have hst : t = a * s := by omega
    rw [hst] at ht
    nlinarith
  · rintro ⟨d, rfl⟩
    refine ⟨(d, a * d), ?_⟩
    apply Prod.ext <;> dsimp [mulGenerator] <;> ring

/-- The gluing quotient really is represented by residues modulo a²+1. -/
theorem membership_iff_syndrome (a : ℕ) (x y : ℤ) :
    inIdeal a (x, y) ↔ (x : ZMod (a ^ 2 + 1)) = (a : ZMod (a ^ 2 + 1)) * y := by
  rw [membership_iff_congruence, ← sub_eq_zero]
  have hcast : ((a ^ 2 + 1 : ℕ) : ℤ) = (a : ℤ) ^ 2 + 1 := by
    simp only [pow_two, Int.natCast_add, Int.natCast_mul, Int.natCast_one]
  have h := (ZMod.intCast_zmod_eq_zero_iff_dvd (x - (a : ℤ) * y) (a ^ 2 + 1)).symm
  rw [hcast] at h
  simpa only [Int.cast_sub, Int.cast_mul, Int.cast_natCast] using h

theorem quotient_card (a : ℕ) : Nat.card (ZMod (a ^ 2 + 1)) = a ^ 2 + 1 := by
  have : NeZero (a ^ 2 + 1) := ⟨by omega⟩
  rw [Nat.card_eq_fintype_card, ZMod.card]

/-- With a=2^b, the quotient modulus is already exponential in the input bits. -/
theorem quotient_size_at_power (b : ℕ) : ((2 : ℕ) ^ b) ^ 2 + 1 = 2 ^ (2 * b) + 1 := by
  rw [← pow_mul]
  congr 2
  omega

end Rumor.Gaussian
