import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Rat.Lemmas
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
The rational reconstruction precision gate for actual uniform integer
moments.  A nonempty finite shell with at most N points has every integer
feature average of the form a/p, 1 <= p <= N.  The proof verifies uniform
separation and uniqueness from an approximation, including the degree-two
and degree-four coordinate products used for shell moments.  No shell,
moment factory, or global-minimum identification algorithm is constructed.
-/

namespace Rumor.IntegerMomentRecovery

/-- A uniform average of an actual integer feature on a finite shell. -/
def uniformAverage {A : Type*} (shell : Finset A) (feature : A → ℤ) : ℚ :=
  ((∑ x ∈ shell, feature x : ℤ) : ℚ) / (shell.card : ℚ)

/-- Distinct fractions with bounded positive denominators are separated. -/
theorem bounded_denominator_separation (a b : ℤ) (p q N : ℕ)
    (hp : 1 ≤ p) (hq : 1 ≤ q) (hpN : p ≤ N) (hqN : q ≤ N)
    (hne : (a : ℚ) / (p : ℚ) ≠ (b : ℚ) / (q : ℚ)) :
    1 / (N : ℚ) ^ 2 ≤ |(a : ℚ) / (p : ℚ) - (b : ℚ) / (q : ℚ)| := by
  have hpQ : (0 : ℚ) < (p : ℚ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hp)
  have hqQ : (0 : ℚ) < (q : ℚ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hq)
  have hpNQ : (p : ℚ) ≤ (N : ℚ) := by exact_mod_cast hpN
  have hqNQ : (q : ℚ) ≤ (N : ℚ) := by exact_mod_cast hqN
  have hNQ : (0 : ℚ) < (N : ℚ) := lt_of_lt_of_le hpQ hpNQ
  have hcross : a * (q : ℤ) - b * (p : ℤ) ≠ 0 := by
    intro hz
    apply hne
    apply (div_eq_div_iff (ne_of_gt hpQ) (ne_of_gt hqQ)).2
    exact_mod_cast (sub_eq_zero.mp hz)
  have hone : (1 : ℚ) ≤ |(a : ℚ) * (q : ℚ) - (b : ℚ) * (p : ℚ)| := by
    exact_mod_cast (Int.one_le_abs hcross)
  have hid : (a : ℚ) * (q : ℚ) - (b : ℚ) * (p : ℚ) =
      ((a : ℚ) / (p : ℚ) - (b : ℚ) / (q : ℚ)) * (p : ℚ) * (q : ℚ) := by
    field_simp
  rw [hid, abs_mul, abs_mul, abs_of_pos hpQ, abs_of_pos hqQ] at hone
  have hpq : (p : ℚ) * (q : ℚ) ≤ (N : ℚ) ^ 2 := by
    nlinarith [mul_le_mul hpNQ hqNQ (le_of_lt hqQ) (le_of_lt hNQ)]
  have hmul := mul_le_mul_of_nonneg_left hpq
    (abs_nonneg ((a : ℚ) / (p : ℚ) - (b : ℚ) / (q : ℚ)))
  apply (div_le_iff₀ (sq_pos_of_pos hNQ)).2
  nlinarith

/-- A common approximation at radius 1/(4N^2) identifies a bounded fraction. -/
theorem bounded_denominator_unique (a b : ℤ) (p q N : ℕ) (z : ℚ)
    (hp : 1 ≤ p) (hq : 1 ≤ q) (hpN : p ≤ N) (hqN : q ≤ N)
    (ha : |(a : ℚ) / (p : ℚ) - z| < 1 / (4 * (N : ℚ) ^ 2))
    (hb : |(b : ℚ) / (q : ℚ) - z| < 1 / (4 * (N : ℚ) ^ 2)) :
    (a : ℚ) / (p : ℚ) = (b : ℚ) / (q : ℚ) := by
  by_contra hne
  have hsep := bounded_denominator_separation a b p q N hp hq hpN hqN hne
  have hN : (0 : ℚ) < (N : ℚ) := by
    exact_mod_cast (lt_of_lt_of_le (lt_of_lt_of_le Nat.zero_lt_one hp) hpN)
  have hpos : (0 : ℚ) < 1 / (N : ℚ) ^ 2 := by positivity
  have hscale : (1 : ℚ) / (4 * (N : ℚ) ^ 2) = (1 / (N : ℚ) ^ 2) / 4 := by
    ring
  rw [hscale] at ha hb
  have htri := abs_sub_le ((a : ℚ) / (p : ℚ)) z ((b : ℚ) / (q : ℚ))
  rw [abs_sub_comm z ((b : ℚ) / (q : ℚ))] at htri
  linarith

/-- The separation theorem instantiated with genuine finite feature averages. -/
theorem uniform_average_unique {A B : Type*}
    (S : Finset A) (T : Finset B) (f : A → ℤ) (g : B → ℤ)
    (N : ℕ) (z : ℚ) (hS : S.Nonempty) (hT : T.Nonempty)
    (hSN : S.card ≤ N) (hTN : T.card ≤ N)
    (hSf : |uniformAverage S f - z| < 1 / (4 * (N : ℚ) ^ 2))
    (hTg : |uniformAverage T g - z| < 1 / (4 * (N : ℚ) ^ 2)) :
    uniformAverage S f = uniformAverage T g := by
  exact bounded_denominator_unique (∑ x ∈ S, f x) (∑ x ∈ T, g x)
    S.card T.card N z (Finset.card_pos.mpr hS) (Finset.card_pos.mpr hT)
    hSN hTN hSf hTg

/-- The 2D-point frame bound gives the explicit precision radius 1/(16D^2). -/
theorem frame_average_unique {A B : Type*}
    (S : Finset A) (T : Finset B) (f : A → ℤ) (g : B → ℤ)
    (D : ℕ) (z : ℚ) (hD : 0 < D) (hS : S.Nonempty) (hT : T.Nonempty)
    (hSD : S.card ≤ 2 * D) (hTD : T.card ≤ 2 * D)
    (hSf : |uniformAverage S f - z| < 1 / (16 * (D : ℚ) ^ 2))
    (hTg : |uniformAverage T g - z| < 1 / (16 * (D : ℚ) ^ 2)) :
    uniformAverage S f = uniformAverage T g := by
  have hrad : (1 : ℚ) / (4 * ((2 * D : ℕ) : ℚ) ^ 2) =
      1 / (16 * (D : ℚ) ^ 2) := by
    have hD0 : (D : ℚ) ≠ 0 := by exact_mod_cast (ne_of_gt hD)
    push_cast
    field_simp
    ring
  apply uniform_average_unique S T f g (2 * D) z hS hT hSD hTD
  · simpa only [hrad] using hSf
  · simpa only [hrad] using hTg

def secondFeature {D : ℕ} (i j : Fin D) (v : Fin D → ℤ) : ℤ := v i * v j

def fourthFeature {D : ℕ} (i j k l : Fin D) (v : Fin D → ℤ) : ℤ :=
  v i * v j * v k * v l

def secondMoment {D : ℕ} (S : Finset (Fin D → ℤ)) (i j : Fin D) : ℚ :=
  uniformAverage S (secondFeature i j)

def fourthMoment {D : ℕ} (S : Finset (Fin D → ℤ)) (i j k l : Fin D) : ℚ :=
  uniformAverage S (fourthFeature i j k l)

/-- Uniqueness applies to each actual degree-two tensor entry. -/
theorem second_moment_unique {D : ℕ} (hD : 0 < D)
    (S T : Finset (Fin D → ℤ)) (i j : Fin D) (z : ℚ)
    (hS : S.Nonempty) (hT : T.Nonempty)
    (hSD : S.card ≤ 2 * D) (hTD : T.card ≤ 2 * D)
    (hSf : |secondMoment S i j - z| < 1 / (16 * (D : ℚ) ^ 2))
    (hTg : |secondMoment T i j - z| < 1 / (16 * (D : ℚ) ^ 2)) :
    secondMoment S i j = secondMoment T i j :=
  frame_average_unique S T (secondFeature i j) (secondFeature i j)
    D z hD hS hT hSD hTD hSf hTg

/-- Uniqueness applies to each actual degree-four tensor entry. -/
theorem fourth_moment_unique {D : ℕ} (hD : 0 < D)
    (S T : Finset (Fin D → ℤ)) (i j k l : Fin D) (z : ℚ)
    (hS : S.Nonempty) (hT : T.Nonempty)
    (hSD : S.card ≤ 2 * D) (hTD : T.card ≤ 2 * D)
    (hSf : |fourthMoment S i j k l - z| < 1 / (16 * (D : ℚ) ^ 2))
    (hTg : |fourthMoment T i j k l - z| < 1 / (16 * (D : ℚ) ^ 2)) :
    fourthMoment S i j k l = fourthMoment T i j k l :=
  frame_average_unique S T (fourthFeature i j k l) (fourthFeature i j k l)
    D z hD hS hT hSD hTD hSf hTg

end Rumor.IntegerMomentRecovery

#print axioms Rumor.IntegerMomentRecovery.bounded_denominator_separation
#print axioms Rumor.IntegerMomentRecovery.bounded_denominator_unique
#print axioms Rumor.IntegerMomentRecovery.uniform_average_unique
#print axioms Rumor.IntegerMomentRecovery.frame_average_unique
#print axioms Rumor.IntegerMomentRecovery.second_moment_unique
#print axioms Rumor.IntegerMomentRecovery.fourth_moment_unique
