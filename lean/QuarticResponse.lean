import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Pi
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Finset.Max
import Mathlib.Data.Int.Interval
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FinCases

/-!
Global correctness of the 625-point exact affine-CVP response window for a
reduced free quartic coefficient metric, including either coefficient-sum
parity. Targets and metric coefficients are real; lattice points are integral.
The finite window is centered at the actual coordinatewise half-up rounding.

This proves exact bounded-decision equivalence and existence of a global
minimizer in that window. Unit reduction is proved separately; no growing-
degree optimizer or quantum runtime theorem is asserted here.
-/

namespace Rumor.QuarticResponse

noncomputable section

abbrev RVec := Fin 4 → ℝ
abbrev ZVec := Fin 4 → ℤ

def normSq (v : RVec) : ℝ := ∑ i, (v i) ^ 2
def correlation (v : RVec) : ℝ :=
  v 0 * v 1 + v 1 * v 2 + v 2 * v 3 - v 3 * v 0
def energy (c a : ℝ) (v : RVec) : ℝ := c * normSq v + 2 * a * correlation v
def displacement (t : RVec) (z : ZVec) : RVec := fun i => (z i : ℝ) - t i
def roundPoint (t : RVec) : ZVec := fun i => ⌊t i + 1 / 2⌋
def Parity (p : ℤ) (z : ZVec) : Prop := (∑ i, z i) % 2 = p % 2
def Window (t : RVec) (z : ZVec) : Prop :=
  ∀ i, -2 ≤ z i - roundPoint t i ∧ z i - roundPoint t i ≤ 2

def lower (c a : ℝ) : ℝ := c - 10 * |a| / 7
def upper (c a : ℝ) : ℝ := c + 10 * |a| / 7

theorem normSq_nonneg (v : RVec) : 0 ≤ normSq v :=
  Finset.sum_nonneg (fun _ _ => sq_nonneg _)

theorem normSq_expand (v : RVec) :
    normSq v = (v 0) ^ 2 + (v 1) ^ 2 + (v 2) ^ 2 + (v 3) ^ 2 := by
  simp [normSq, Fin.sum_univ_succ]
  ring

/-- Rational spectral sandwich, obtained from the actual quartic form. -/
theorem correlation_bounds (v : RVec) :
    -10 * normSq v ≤ 14 * correlation v ∧
      14 * correlation v ≤ 10 * normSq v := by
  rw [normSq_expand]
  dsimp [correlation]
  constructor
  · nlinarith [sq_nonneg (7 * (v 1 - v 3) + 10 * v 0),
      sq_nonneg (7 * (v 0 + v 2) + 10 * v 1),
      sq_nonneg (7 * (v 1 + v 3) + 10 * v 2),
      sq_nonneg (7 * (v 2 - v 0) + 10 * v 3),
      sq_nonneg (v 0), sq_nonneg (v 1), sq_nonneg (v 2), sq_nonneg (v 3)]
  · nlinarith [sq_nonneg (7 * (v 1 - v 3) - 10 * v 0),
      sq_nonneg (7 * (v 0 + v 2) - 10 * v 1),
      sq_nonneg (7 * (v 1 + v 3) - 10 * v 2),
      sq_nonneg (7 * (v 2 - v 0) - 10 * v 3),
      sq_nonneg (v 0), sq_nonneg (v 1), sq_nonneg (v 2), sq_nonneg (v 3)]

theorem energy_sandwich (c a : ℝ) (v : RVec) :
    lower c a * normSq v ≤ energy c a v ∧
      energy c a v ≤ upper c a * normSq v := by
  obtain ⟨hl, hu⟩ := correlation_bounds v
  by_cases ha : 0 ≤ a
  · have hla := mul_le_mul_of_nonneg_left hl ha
    have hua := mul_le_mul_of_nonneg_left hu ha
    dsimp [lower, upper, energy]
    rw [abs_of_nonneg ha]
    constructor <;> nlinarith
  · have han : 0 ≤ -a := by linarith
    have hla := mul_le_mul_of_nonneg_left hl han
    have hua := mul_le_mul_of_nonneg_left hu han
    dsimp [lower, upper, energy]
    rw [abs_of_neg (by linarith : a < 0)]
    constructor <;> nlinarith

theorem reduced_sandwich_constants (c a : ℝ) (hc : 0 < c) (hr : 2 * |a| ≤ c) :
    0 < lower c a ∧ 0 ≤ upper c a ∧ upper c a ≤ 6 * lower c a := by
  dsimp [lower, upper]
  have habs := abs_nonneg a
  constructor
  · nlinarith
  constructor <;> nlinarith

theorem round_error (t : RVec) (i : Fin 4) :
    |displacement t (roundPoint t) i| ≤ 1 / 2 := by
  have hl := Int.floor_le (t i + 1 / 2)
  have hu := Int.lt_floor_add_one (t i + 1 / 2)
  dsimp [displacement, roundPoint]
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem sum_update (z : ZVec) (j : Fin 4) (s : ℤ) :
    (∑ i, Function.update z j (z j + s) i) = (∑ i, z i) + s := by
  classical
  rw [Finset.sum_update_of_mem (Finset.mem_univ j)]
  rw [Finset.sdiff_singleton_eq_erase]
  have h := Finset.add_sum_erase Finset.univ z (Finset.mem_univ j)
  omega

theorem normSq_update (v : RVec) (j : Fin 4) (w : ℝ) :
    normSq (Function.update v j w) = normSq v - (v j) ^ 2 + w ^ 2 := by
  classical
  have heq : (fun i => (Function.update v j w i) ^ 2) =
      Function.update (fun i => (v i) ^ 2) j (w ^ 2) := by
    funext i
    by_cases hi : i = j
    · subst i
      simp
    · simp [Function.update_of_ne hi]
  dsimp [normSq]
  rw [heq, Finset.sum_update_of_mem (Finset.mem_univ j)]
  rw [Finset.sdiff_singleton_eq_erase]
  have h := Finset.add_sum_erase Finset.univ (fun i => (v i) ^ 2) (Finset.mem_univ j)
  linarith

theorem displacement_update (t : RVec) (z : ZVec) (j : Fin 4) (s : ℤ) :
    displacement t (Function.update z j (z j + s)) =
      Function.update (displacement t z) j (displacement t z j + (s : ℝ)) := by
  funext i
  by_cases hi : i = j
  · subst i
    simp [displacement, Int.cast_add]
    ring
  · simp [displacement, Function.update_of_ne hi]

theorem coordinate_sq_le_norm (v : RVec) (i : Fin 4) : (v i) ^ 2 ≤ normSq v := by
  exact Finset.single_le_sum (fun j _ => sq_nonneg (v j)) (Finset.mem_univ i)

theorem normSq_le_four_max (v : RVec) (j : Fin 4)
    (hj : ∀ i, |v i| ≤ |v j|) : normSq v ≤ 4 * |v j| ^ 2 := by
  have hh (i : Fin 4) : (v i) ^ 2 ≤ |v j| ^ 2 := by
    have hi := mul_self_le_mul_self (abs_nonneg (v i)) (hj i)
    simpa only [← sq, sq_abs] using hi
  have h0 := hh 0
  have h1 := hh 1
  have h2 := hh 2
  have h3 := hh 3
  rw [normSq_expand]
  linarith

/-- Both integral coefficient-sum parity cosets have covering radius one in
four real dimensions. The witness is the actual rounded point or one flip. -/
theorem parity_covering (t : RVec) (p : ℤ) :
    ∃ z : ZVec, Parity p z ∧ Window t z ∧ normSq (displacement t z) ≤ 1 := by
  classical
  let r := roundPoint t
  let e := displacement t r
  have herr (i : Fin 4) : |e i| ≤ 1 / 2 := round_error t i
  obtain ⟨j, _, hj⟩ := Finset.exists_max_image Finset.univ (fun i => |e i|)
    (show (Finset.univ : Finset (Fin 4)).Nonempty from ⟨0, Finset.mem_univ 0⟩)
  have hmax (i : Fin 4) : |e i| ≤ |e j| := hj i (Finset.mem_univ i)
  have hn := normSq_le_four_max e j hmax
  by_cases hp : Parity p r
  · refine ⟨r, hp, ?_, ?_⟩
    · intro i
      change -2 ≤ r i - r i ∧ r i - r i ≤ 2
      omega
    · change normSq e ≤ 1
      have hhalf := herr j
      have hn0 := abs_nonneg (e j)
      nlinarith
  · let s : ℤ := if 0 ≤ e j then -1 else 1
    have hs : s = -1 ∨ s = 1 := by
      dsimp [s]
      split_ifs <;> simp
    have hflip : (e j + (s : ℝ)) ^ 2 = (e j) ^ 2 + 1 - 2 * |e j| := by
      dsimp [s]
      split_ifs with h
      · rw [abs_of_nonneg h]
        norm_num
        ring
      · rw [abs_of_neg (by linarith : e j < 0)]
        norm_num
        ring
    refine ⟨Function.update r j (r j + s), ?_, ?_, ?_⟩
    · unfold Parity at hp ⊢
      rw [sum_update]
      rcases hs with hs | hs <;> omega
    · intro i
      change -2 ≤ Function.update r j (r j + s) i - r i ∧
        Function.update r j (r j + s) i - r i ≤ 2
      by_cases hi : i = j
      · subst i
        simp only [Function.update_self]
        rcases hs with hs | hs <;> omega
      · simp [Function.update_of_ne hi]
    · rw [displacement_update, normSq_update]
      change normSq e - (e j) ^ 2 + (e j + (s : ℝ)) ^ 2 ≤ 1
      rw [hflip]
      have hhalf := herr j
      have hn0 := abs_nonneg (e j)
      have hprod := mul_nonneg hn0 (show 0 ≤ 1 / 2 - |e j| by linarith)
      nlinarith

/-- Squared displacement at most six forces membership in the actual integer
window. No existence assumption about a closest point is used. -/
theorem norm_le_six_window (t : RVec) (z : ZVec)
    (hn : normSq (displacement t z) ≤ 6) : Window t z := by
  intro i
  have hsq := (coordinate_sq_le_norm (displacement t z) i).trans hn
  obtain ⟨hrl, hru⟩ := abs_le.mp (round_error t i)
  dsimp [displacement] at hsq hrl hru
  constructor
  · by_contra h
    have hi : z i - roundPoint t i ≤ -3 := by omega
    have hic : (z i : ℝ) - (roundPoint t i : ℝ) ≤ -3 := by exact_mod_cast hi
    nlinarith
  · by_contra h
    have hi : 3 ≤ z i - roundPoint t i := by omega
    have hic : (3 : ℝ) ≤ (z i : ℝ) - (roundPoint t i : ℝ) := by exact_mod_cast hi
    nlinarith

/-- Every excluded lattice point is strictly worse than an explicitly
available point of the requested parity inside the finite window. -/
theorem outside_strict_improvement (c a : ℝ) (hc : 0 < c)
    (hr : 2 * |a| ≤ c) (t : RVec) (p : ℤ) (z : ZVec) (hz : ¬ Window t z) :
    ∃ w : ZVec, Parity p w ∧ Window t w ∧
      energy c a (displacement t w) < energy c a (displacement t z) := by
  obtain ⟨hl, hu, hratio⟩ := reduced_sandwich_constants c a hc hr
  obtain ⟨w, hwp, hww, hwn⟩ := parity_covering t p
  have hqw : energy c a (displacement t w) ≤ upper c a := by
    have he := (energy_sandwich c a (displacement t w)).2
    have hm := mul_le_mul_of_nonneg_left hwn hu
    nlinarith
  have hzn : 6 < normSq (displacement t z) := by
    by_contra! h
    exact hz (norm_le_six_window t z h)
  have hqz : upper c a < energy c a (displacement t z) := by
    have he := (energy_sandwich c a (displacement t z)).1
    have hm := mul_lt_mul_of_pos_left hzn hl
    nlinarith
  exact ⟨w, hwp, hww, hqw.trans_lt hqz⟩

/-- Exact global bounded-CVP decision is equivalent to the finite window
decision at EVERY threshold, for either coefficient-sum parity. -/
theorem window_decision_iff (c a : ℝ) (hc : 0 < c) (hr : 2 * |a| ≤ c)
    (t : RVec) (p : ℤ) (B : ℝ) :
    (∃ z : ZVec, Parity p z ∧ energy c a (displacement t z) ≤ B) ↔
      ∃ z : ZVec, Parity p z ∧ Window t z ∧ energy c a (displacement t z) ≤ B := by
  classical
  constructor
  · rintro ⟨z, hzp, hzB⟩
    by_cases hz : Window t z
    · exact ⟨z, hzp, hz, hzB⟩
    · obtain ⟨w, hwp, hww, hwz⟩ := outside_strict_improvement c a hc hr t p z hz
      exact ⟨w, hwp, hww, hwz.le.trans hzB⟩
  · rintro ⟨z, hzp, _, hzB⟩
    exact ⟨z, hzp, hzB⟩

def windowFinset (t : RVec) : Finset ZVec :=
  Fintype.piFinset (fun i => Finset.Icc (roundPoint t i - 2) (roundPoint t i + 2))

theorem mem_windowFinset (t : RVec) (z : ZVec) : z ∈ windowFinset t ↔ Window t z := by
  simp only [windowFinset, Fintype.mem_piFinset, Finset.mem_Icc, Window]
  constructor <;> intro h i <;> have hi := h i <;> omega

theorem windowFinset_card (t : RVec) : (windowFinset t).card = 625 := by
  have hcard (i : Fin 4) :
      (Finset.Icc (roundPoint t i - 2) (roundPoint t i + 2)).card = 5 := by
    rw [Int.card_Icc]
    have hi : roundPoint t i + 2 + 1 - (roundPoint t i - 2) = 5 := by omega
    rw [hi]
    norm_num
  simp only [windowFinset, Fintype.card_piFinset, hcard]
  norm_num

/-- A finite argmin is an actual global parity-restricted closest point. -/
theorem global_minimizer_in_window (c a : ℝ) (hc : 0 < c) (hr : 2 * |a| ≤ c)
    (t : RVec) (p : ℤ) :
    ∃ z : ZVec, Parity p z ∧ Window t z ∧
      ∀ w : ZVec, Parity p w →
        energy c a (displacement t z) ≤ energy c a (displacement t w) := by
  classical
  let candidates := (windowFinset t).filter (Parity p)
  have hne : candidates.Nonempty := by
    obtain ⟨z, hzp, hzw, _⟩ := parity_covering t p
    exact ⟨z, Finset.mem_filter.mpr ⟨(mem_windowFinset t z).mpr hzw, hzp⟩⟩
  obtain ⟨z, hz, hmin⟩ := Finset.exists_min_image candidates
    (fun z => energy c a (displacement t z)) hne
  obtain ⟨hzw, hzp⟩ := Finset.mem_filter.mp hz
  refine ⟨z, hzp, (mem_windowFinset t z).mp hzw, ?_⟩
  intro w hwp
  obtain ⟨v, hvp, hvw, hvq⟩ := (window_decision_iff c a hc hr t p
    (energy c a (displacement t w))).mp ⟨w, hwp, le_rfl⟩
  exact (hmin v (Finset.mem_filter.mpr ⟨(mem_windowFinset t v).mpr hvw, hvp⟩)).trans hvq

theorem every_global_minimizer_in_window (c a : ℝ) (hc : 0 < c)
    (hr : 2 * |a| ≤ c) (t : RVec) (p : ℤ) (z : ZVec)
    (hmin : ∀ w : ZVec, Parity p w →
      energy c a (displacement t z) ≤ energy c a (displacement t w)) : Window t z := by
  by_contra hz
  obtain ⟨w, hwp, _, hwq⟩ := outside_strict_improvement c a hc hr t p z hz
  exact (not_lt_of_ge (hmin w hwp)) hwq

end
end Rumor.QuarticResponse
