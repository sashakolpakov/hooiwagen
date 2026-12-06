import Mathlib.Data.Int.Basic
import Mathlib.Data.List.Range
import Mathlib.Tactic.Linarith
import Lean.Elab.Tactic.Omega

/-!
A sound, finite certificate checker for exact integer quadratic enumeration.
The triangular form is a sum of nonnegative integer-weighted squares. Interval
endpoints certify that every omitted integer violates the energy threshold.
The checker has no floating-point operations and asserts no fast running time.
-/

namespace Rumor.ExactEnumeration

structure Row where
  weight : ℤ
  pivot : ℤ
  previous : List ℤ
  deriving DecidableEq

def dot : List ℤ → List ℤ → ℤ
  | a :: as, b :: bs => a * b + dot as bs
  | _, _ => 0

def linear (r : Row) (chosen : List ℤ) (x : ℤ) : ℤ :=
  r.pivot * x + dot r.previous chosen

def energy : List Row → List ℤ → List ℤ → ℤ
  | r :: rs, chosen, x :: xs =>
      r.weight * linear r chosen x ^ 2 + energy rs (x :: chosen) xs
  | _, _, _ => 0

inductive Certificate where
  | leaf
  | branch (lower upper : ℤ) (children : List Certificate)
  deriving Inhabited

def check (good : List ℤ → Bool) :
    List Row → List ℤ → ℤ → Certificate → Bool
  | [], chosen, bound, _ => if 0 ≤ bound then good chosen else true
  | r :: rs, chosen, bound, cert =>
      if bound < 0 then true else
      match cert with
      | .leaf => false
      | .branch lo hi children =>
          decide (0 < r.pivot ∧ linear r chosen (lo - 1) ≤ 0 ∧
            bound < r.weight * linear r chosen (lo - 1) ^ 2 ∧
            0 ≤ linear r chosen (hi + 1) ∧
            bound < r.weight * linear r chosen (hi + 1) ^ 2) &&
          (List.range (hi - lo + 1).toNat).all (fun i =>
            check good rs ((lo + i) :: chosen)
              (bound - r.weight * linear r chosen (lo + i) ^ 2)
              (children[i]?.getD .leaf))

theorem energy_nonneg (rs : List Row) (hw : ∀ r ∈ rs, 0 ≤ r.weight)
    (chosen xs : List ℤ) : 0 ≤ energy rs chosen xs := by
  induction rs generalizing chosen xs with
  | nil => simp [energy]
  | cons r rs ih =>
      cases xs with
      | nil => simp [energy]
      | cons x xs =>
          have hr := hw r (by simp)
          have ht := ih (fun s hs => hw s (by simp [hs])) (x :: chosen) xs
          exact add_nonneg (mul_nonneg hr (sq_nonneg _)) ht

theorem interval_sound (r : Row) (chosen : List ℤ) (bound lo hi x : ℤ)
    (hw : 0 ≤ r.weight)
    (hc : 0 < r.pivot ∧ linear r chosen (lo - 1) ≤ 0 ∧
      bound < r.weight * linear r chosen (lo - 1) ^ 2 ∧
      0 ≤ linear r chosen (hi + 1) ∧
      bound < r.weight * linear r chosen (hi + 1) ^ 2)
    (hx : r.weight * linear r chosen x ^ 2 ≤ bound) : lo ≤ x ∧ x ≤ hi := by
  obtain ⟨hp, hl, hbl, hu, hbu⟩ := hc
  constructor
  · by_contra! h
    have hh : x ≤ lo - 1 := by omega
    have hm := mul_le_mul_of_nonneg_left hh (le_of_lt hp)
    have hv : linear r chosen x ≤ linear r chosen (lo - 1) := by
      dsimp [linear]
      omega
    have hs : linear r chosen (lo - 1) ^ 2 ≤ linear r chosen x ^ 2 := by
      nlinarith
    have he := mul_le_mul_of_nonneg_left hs hw
    omega
  · by_contra! h
    have hh : hi + 1 ≤ x := by omega
    have hm := mul_le_mul_of_nonneg_left hh (le_of_lt hp)
    have hv : linear r chosen (hi + 1) ≤ linear r chosen x := by
      dsimp [linear]
      omega
    have hs : linear r chosen (hi + 1) ^ 2 ≤ linear r chosen x ^ 2 := by
      nlinarith
    have he := mul_le_mul_of_nonneg_left hs hw
    omega

theorem check_sound (good : List ℤ → Bool) (rs : List Row)
    (hw : ∀ r ∈ rs, 0 ≤ r.weight) :
    ∀ (chosen xs : List ℤ) (bound : ℤ) (cert : Certificate),
      xs.length = rs.length → energy rs chosen xs ≤ bound →
      check good rs chosen bound cert = true →
      good (xs.reverse ++ chosen) = true := by
  induction rs with
  | nil =>
      intro chosen xs bound cert hlen he hc
      have hx : xs = [] := List.eq_nil_of_length_eq_zero hlen
      subst xs
      have hb : 0 ≤ bound := by simpa [energy] using he
      simpa [check, hb] using hc
  | cons r rs ih =>
      intro chosen xs bound cert hlen he hc
      have hw' : ∀ s ∈ rs, 0 ≤ s.weight := fun s hs => hw s (by simp [hs])
      have hb : ¬ bound < 0 := by
        have hn := energy_nonneg (r :: rs) hw chosen xs
        omega
      cases xs with
      | nil => simp at hlen
      | cons x xs =>
          have hlen' : xs.length = rs.length := by simpa using hlen
          have hn := energy_nonneg rs hw' (x :: chosen) xs
          have hx : r.weight * linear r chosen x ^ 2 ≤ bound := by
            dsimp [energy] at he
            omega
          cases cert with
          | leaf => simp [check, hb] at hc
          | branch lo hi children =>
              simp only [check, ite_eq_right hb, Bool.and_eq_true, decide_eq_true_eq] at hc
              obtain ⟨hinterval, hchildren⟩ := hc
              obtain ⟨hlo, hhi⟩ := interval_sound r chosen bound lo hi x
                (hw r (by simp)) hinterval hx
              let i : ℕ := (x - lo).toNat
              have hi' : i < (hi - lo + 1).toNat := by dsimp [i]; omega
              have hxi : lo + (i : ℤ) = x := by dsimp [i]; omega
              have hchild := (List.all_eq_true.mp hchildren) i (List.mem_range.mpr hi')
              rw [hxi] at hchild
              have he' : energy rs (x :: chosen) xs ≤
                  bound - r.weight * linear r chosen x ^ 2 := by
                dsimp [energy] at he
                omega
              have hg := ih hw' (x :: chosen) xs _ _ hlen' he' hchild
              simpa only [List.reverse_cons, List.append_assoc, List.singleton_append] using hg

end Rumor.ExactEnumeration
