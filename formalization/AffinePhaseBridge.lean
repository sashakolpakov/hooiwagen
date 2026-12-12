import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-! Exact finite collision energies.  Vectors are real coefficient functions,
so no analytic or quantum-state preparation assumption enters these identities. -/

namespace Rumor.AffinePhaseBridge

open scoped BigOperators

variable {α κ γ : Type*} [Fintype κ]

def energy (v : κ → ℝ) : ℝ := ∑ i, (v i) ^ 2

theorem energy_nonneg (v : κ → ℝ) : 0 ≤ energy v :=
  Finset.sum_nonneg fun _ _ => sq_nonneg _

/-- The collision cross term is a square, including arbitrary real weights. -/
theorem weighted_cross_term (s : Finset α) (w z : α → ℝ) :
    (∑ a ∈ s, ∑ b ∈ s, w a * w b * (z a * z b)) =
      (∑ a ∈ s, w a * z a) ^ 2 := by
  rw [pow_two, Finset.sum_mul_sum]
  apply Finset.sum_congr rfl
  intro a _
  apply Finset.sum_congr rfl
  intro b _
  ring

theorem weighted_scalar_collision (s : Finset α) (w z : α → ℝ) :
    (∑ a ∈ s, ∑ b ∈ s, w a * w b * (z a - z b) ^ 2) =
      2 * (∑ a ∈ s, w a) * (∑ a ∈ s, w a * (z a) ^ 2) -
      2 * (∑ a ∈ s, w a * z a) ^ 2 := by
  have hpoint (a b : α) :
      w a * w b * (z a - z b) ^ 2 =
        (w a * (z a) ^ 2) * w b + w a * (w b * (z b) ^ 2) -
          2 * (w a * w b * (z a * z b)) := by ring
  simp_rw [hpoint, Finset.sum_sub_distrib, Finset.sum_add_distrib]
  simp_rw [← Finset.mul_sum, ← Finset.sum_mul]
  rw [weighted_cross_term]
  ring

/-- Exact same-distribution distance identity: the mean cross term is nonnegative. -/
theorem weighted_vector_collision (s : Finset α) (w : α → ℝ) (v : α → κ → ℝ) :
    (∑ a ∈ s, ∑ b ∈ s, w a * w b * energy (fun i => v a i - v b i)) =
      2 * (∑ a ∈ s, w a) * (∑ a ∈ s, w a * energy (v a)) -
      2 * energy (fun i => ∑ a ∈ s, w a * v a i) := by
  have he : (∑ i, ∑ a ∈ s, w a * (v a i) ^ 2) = ∑ a ∈ s, w a * energy (v a) := by
    rw [Finset.sum_comm]
    simp only [energy, Finset.mul_sum]
  calc
    _ = ∑ a ∈ s, ∑ i, ∑ b ∈ s, w a * w b * (v a i - v b i) ^ 2 := by
      simp only [energy, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro a _
      exact Finset.sum_comm
    _ = ∑ i, ∑ a ∈ s, ∑ b ∈ s, w a * w b * (v a i - v b i) ^ 2 := Finset.sum_comm
    _ = ∑ i, (2 * (∑ a ∈ s, w a) * (∑ a ∈ s, w a * (v a i) ^ 2) -
        2 * (∑ a ∈ s, w a * v a i) ^ 2) := by
      apply Finset.sum_congr rfl
      intro i _
      exact weighted_scalar_collision s w (fun a => v a i)
    _ = _ := by
      rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, he]
      rfl

/-- A conditional second-moment bound, without assuming that the conditional mean is zero. -/
theorem weighted_collision_upper_bound (s : Finset α) (w : α → ℝ)
    (v : α → κ → ℝ) (r : ℝ)
    (hw : ∀ a ∈ s, 0 ≤ w a)
    (hmoment : (∑ a ∈ s, w a * energy (v a)) ≤ r * (∑ a ∈ s, w a)) :
    (∑ a ∈ s, ∑ b ∈ s, w a * w b * energy (fun i => v a i - v b i)) ≤
      2 * r * (∑ a ∈ s, w a) ^ 2 := by
  rw [weighted_vector_collision]
  have hmass : 0 ≤ ∑ a ∈ s, w a := Finset.sum_nonneg hw
  have hsquare := energy_nonneg (fun i => ∑ a ∈ s, w a * v a i)
  have hm := mul_le_mul_of_nonneg_left hmoment (show 0 ≤ 2 * ∑ a ∈ s, w a by positivity)
  nlinarith

/-- The actual number of equal-syndrome ordered pairs is the sum of squared bin sizes. -/
theorem equal_syndrome_pair_count [DecidableEq γ] (s : Finset α) (syndrome : α → γ) :
    ((s ×ˢ s).filter fun ab => syndrome ab.1 = syndrome ab.2).card =
      ∑ c ∈ s.image syndrome, ((s.filter fun a => syndrome a = c).card) ^ 2 := by
  let pairs := (s ×ˢ s).filter fun ab => syndrome ab.1 = syndrome ab.2
  have hf (ab : α × α) (hab : ab ∈ pairs) : syndrome ab.1 ∈ s.image syndrome := by
    exact Finset.mem_image_of_mem syndrome (Finset.mem_product.mp (Finset.mem_filter.mp hab).1).1
  have hc := Finset.card_eq_sum_card_fiberwise hf
  change pairs.card = _
  rw [hc]
  apply Finset.sum_congr rfl
  intro c _
  have he : pairs.filter (fun ab => syndrome ab.1 = c) =
      (s.filter fun a => syndrome a = c) ×ˢ (s.filter fun a => syndrome a = c) := by
    ext ⟨a, b⟩
    simp only [pairs, Finset.mem_filter, Finset.mem_product]
    constructor
    · rintro ⟨⟨⟨ha, hb⟩, hab⟩, hac⟩
      exact ⟨⟨ha, hac⟩, ⟨hb, hab.symm.trans hac⟩⟩
    · rintro ⟨⟨ha, hac⟩, ⟨hb, hbc⟩⟩
      exact ⟨⟨⟨ha, hb⟩, hac.trans hbc.symm⟩, hac⟩
  rw [he, Finset.card_product, pow_two]

/-- Equal-syndrome conditioning of an energy-bounded source costs at most `2 * r`
in mean difference energy. The denominator is the exact ordered-pair count. -/
theorem equal_syndrome_collision_mean [DecidableEq γ]
    (s : Finset α) (hs : s.Nonempty) (syndrome : α → γ)
    (v : α → κ → ℝ) (r : ℝ) (hv : ∀ a ∈ s, energy (v a) ≤ r) :
    (∑ c ∈ s.image syndrome,
      ∑ a ∈ s.filter (fun a => syndrome a = c),
      ∑ b ∈ s.filter (fun b => syndrome b = c), energy (fun i => v a i - v b i)) /
      (((s ×ˢ s).filter fun ab => syndrome ab.1 = syndrome ab.2).card : ℝ) ≤ 2 * r := by
  have hb (c : γ) :
      (∑ a ∈ s.filter (fun a => syndrome a = c),
        ∑ b ∈ s.filter (fun b => syndrome b = c), energy (fun i => v a i - v b i)) ≤
        2 * r * (((s.filter fun a => syndrome a = c).card : ℝ) ^ 2) := by
    let bin := s.filter fun a => syndrome a = c
    have hm : (∑ a ∈ bin, (1 : ℝ) * energy (v a)) ≤ r * (∑ _a ∈ bin, (1 : ℝ)) := by
      calc
        _ ≤ ∑ _a ∈ bin, r := Finset.sum_le_sum fun a ha => by
          simpa only [one_mul] using hv a (Finset.mem_filter.mp ha).1
        _ = _ := by simp [mul_comm]
    simpa only [one_mul, Finset.sum_const, nsmul_eq_mul, mul_one] using
      weighted_collision_upper_bound bin (fun _ => 1) v r (by intros; norm_num) hm
  have hbound := Finset.sum_le_sum (s := s.image syndrome) (fun c _ => hb c)
  have hpos : (0 : ℝ) <
      (((s ×ˢ s).filter fun ab => syndrome ab.1 = syndrome ab.2).card : ℝ) := by
    obtain ⟨a, ha⟩ := hs
    have hn : 0 < ((s ×ˢ s).filter fun ab => syndrome ab.1 = syndrome ab.2).card := by
      exact Finset.card_pos.mpr ⟨(a, a), by simp [ha]⟩
    exact_mod_cast hn
  apply (div_le_iff₀ hpos).2
  rw [equal_syndrome_pair_count]
  simpa only [← Finset.mul_sum, Nat.cast_sum, Nat.cast_pow] using hbound

#print axioms weighted_cross_term
#print axioms weighted_scalar_collision
#print axioms weighted_vector_collision
#print axioms weighted_collision_upper_bound
#print axioms equal_syndrome_pair_count
#print axioms equal_syndrome_collision_mean

end Rumor.AffinePhaseBridge
