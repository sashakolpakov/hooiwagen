import GibbsLift
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-!
The two-dimensional amplitude-amplification recurrence, with unknown initial
success probability. Weighted coordinates avoid square roots and trigonometry.
These are algebraic probability bounds, not an operational circuit semantics.
-/

namespace Rumor.RotationAmplification

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

def step (p : F) (v : F × F) : F × F :=
  ((1 - 2 * p) * v.1 + 2 * (1 - p) * v.2,
    -2 * p * v.1 + (1 - 2 * p) * v.2)

def weightedNorm (p : F) (v : F × F) : F := p * v.1 ^ 2 + (1 - p) * v.2 ^ 2

def potential (p : F) (v : F × F) : F :=
  -p * v.1 ^ 2 / 2 - (1 - 2 * p) * v.1 * v.2 / 4

def orbit (p : F) : ℕ → F × F
  | 0 => (1, 1)
  | n + 1 => step p (orbit p n)

def goodMass (p : F) (n : ℕ) : F := ∑ j ∈ Finset.range n, p * (orbit p j).1 ^ 2

def mixedRound (p : F) (n : ℕ) : F := p / 2 + (goodMass p n / (n : F)) / 2

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem norm_step (p : F) (v : F × F) :
    weightedNorm p (step p v) = weightedNorm p v := by
  simp only [weightedNorm, step]
  ring

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem norm_orbit (p : F) (n : ℕ) : weightedNorm p (orbit p n) = 1 := by
  induction n with
  | zero => simp [orbit, weightedNorm]
  | succ n ih => rw [orbit, norm_step, ih]

theorem potential_step (p : F) (v : F × F) :
    potential p (step p v) = potential p v + p * v.1 ^ 2 - weightedNorm p v / 2 := by
  simp only [potential, step, weightedNorm]
  ring

/-- The entire sum telescopes to one bounded quadratic observable. -/
theorem mass_telescope (p : F) (n : ℕ) :
    potential p (orbit p n) + 1 / 4 = goodMass p n - (n : F) / 2 := by
  induction n with
  | zero => simp [orbit, potential, goodMass]; ring
  | succ n ih =>
      rw [orbit, potential_step, norm_orbit]
      simp only [goodMass, Finset.sum_range_succ, Nat.cast_add, Nat.cast_one] at *
      linarith

theorem potential_bound (p : F) (v : F × F) (hv : weightedNorm p v = 1) :
    64 * p * (1 - p) * (potential p v + 1 / 4) ^ 2 ≤ 1 := by
  have hc : (1 - 2 * p * v.1 ^ 2) ^ 2 + 4 * p * (1 - p) * (v.1 * v.2) ^ 2 = 1 := by
    calc
      _ = 1 + 4 * p * v.1 ^ 2 * (weightedNorm p v - 1) := by
        simp only [weightedNorm]
        ring
      _ = 1 := by rw [hv]; ring
  have hidentity :
      64 * p * (1 - p) * (potential p v + 1 / 4) ^ 2 +
          ((1 - 2 * p) * (1 - 2 * p * v.1 ^ 2) +
            4 * p * (1 - p) * v.1 * v.2) ^ 2 =
        (4 * p * (1 - p) + (1 - 2 * p) ^ 2) *
          ((1 - 2 * p * v.1 ^ 2) ^ 2 + 4 * p * (1 - p) * (v.1 * v.2) ^ 2) := by
    simp only [potential]
    ring
  have hunit : 4 * p * (1 - p) + (1 - 2 * p) ^ 2 = 1 := by ring
  rw [hunit, hc, one_mul] at hidentity
  nlinarith [sq_nonneg ((1 - 2 * p) * (1 - 2 * p * v.1 ^ 2) +
    4 * p * (1 - p) * v.1 * v.2)]

theorem mass_deviation_bound (p : F) (n : ℕ) :
    64 * p * (1 - p) * (goodMass p n - (n : F) / 2) ^ 2 ≤ 1 := by
  rw [← mass_telescope]
  exact potential_bound p _ (norm_orbit p n)

theorem randomized_mass_lower (p : F) (hp : 0 < p) (hp1 : p < 1)
    (n : ℕ) (hn : 0 < n)
    (hbudget : (1 / 4 : F) ≤ (n : F) ^ 2 * p * (1 - p)) :
    (n : F) / 4 ≤ goodMass p n := by
  have hn0 : 0 < (n : F) := Nat.cast_pos.mpr hn
  have hp0 : 0 < p * (1 - p) := mul_pos hp (sub_pos.mpr hp1)
  have hb := mass_deviation_bound p n
  by_contra h
  have hh : goodMass p n < (n : F) / 4 := lt_of_not_ge h
  have hsq : (n : F) ^ 2 / 16 < (goodMass p n - (n : F) / 2) ^ 2 := by
    nlinarith
  have hmul := mul_lt_mul_of_pos_left hsq (show 0 < 64 * p * (1 - p) by nlinarith)
  nlinarith

theorem goodMass_nonnegative (p : F) (hp : 0 ≤ p) (n : ℕ) : 0 ≤ goodMass p n := by
  apply Finset.sum_nonneg
  intro j _
  exact mul_nonneg hp (sq_nonneg _)

/-- The original attempt handles large p; randomized Grover handles small p. -/
theorem mixed_round_lower (p p0 : F) (hp0 : 0 < p0) (hp : p0 ≤ p) (_hp1 : p ≤ 1)
    (n : ℕ) (hn : 0 < n) (hbudget : 1 ≤ (n : F) ^ 2 * p0) :
    (1 / 8 : F) ≤ mixedRound p n := by
  have hn0 : 0 < (n : F) := Nat.cast_pos.mpr hn
  have hppos : 0 < p := lt_of_lt_of_le hp0 hp
  by_cases hhalf : p ≤ 1 / 2
  · have hp1' : p < 1 := by linarith
    have hprod : 1 ≤ (n : F) ^ 2 * p :=
      le_trans hbudget (mul_le_mul_of_nonneg_left hp (sq_nonneg _))
    have hmul := mul_le_mul_of_nonneg_left (show 1 / 2 ≤ 1 - p by linarith)
      (show 0 ≤ (n : F) ^ 2 * p by nlinarith)
    have hmass := randomized_mass_lower p hppos hp1' n hn (by nlinarith)
    have havg : (1 / 4 : F) ≤ goodMass p n / (n : F) :=
      (le_div_iff₀ hn0).mpr (by linarith)
    unfold mixedRound
    linarith
  · have hnonneg := div_nonneg (goodMass_nonnegative p (le_of_lt hppos) n) (le_of_lt hn0)
    unfold mixedRound
    linarith

end Rumor.RotationAmplification
