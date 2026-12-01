import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Two steps of the lower-field direction search.
The determinant statement uses logarithms of normalized covolumes.
The threshold equivalence keeps the original energy on each restricted child. -/

namespace Rumor.ConductorDirections

/-- The normalized determinant of an inverse image bounds the quotient slope.
Here m is the integer dimension of the line and d that of the quotient term. -/
theorem quotient_slope {m d g c z : ℝ} (hm : 0 < m) (hmd : m ≤ d)
    (hgc : g ≤ c) (hpre : (m + d) * g ≤ m * c + d * z) :
    2 * g - c ≤ z := by
  by_contra! h
  have hneg := mul_pos (lt_of_lt_of_le hm hmd) (sub_pos.mpr h)
  have hcmp := mul_nonneg (sub_nonneg.mpr hmd) (sub_nonneg.mpr hgc)
  nlinarith

/-- Raising the local modulus beyond X² separates the entire quotient
strictly from every requested line, including lines exactly at the cutoff. -/
theorem modified_slope {m d g c z t shift : ℝ} (hm : 0 < m) (hmd : m ≤ d)
    (hgc : g ≤ c) (hct : c ≤ t) (hpre : (m + d) * g ≤ m * c + d * z)
    (hshift : 2 * (t - g) < shift) : t < shift + z := by
  have hz := quotient_slope hm hmd hgc hpre
  linarith

/-- Either a kernel child or a listed nonzero direction contains a feasible
rotation. The reverse implication uses actual child inclusions. -/
theorem eligible_direction_decision_iff {X Y I : Type*} [Zero Y]
    (eligible : X → Prop)
    (q : X → ℝ) (energy : Y → ℝ) (rotate : X → X) (residual : X → Y)
    (inLine : I → Y → Prop) (B rho : ℝ) (hrho : 0 ≤ rho)
    (hisometry : ∀ x, q (rotate x) = q x)
    (hpreserve : ∀ x, eligible x → eligible (rotate x))
    (hpair : ∀ x, energy (residual x) + energy (residual (rotate x)) ≤ rho * q x)
    (hcover : ∀ y, y ≠ 0 → energy y ≤ rho * B / 2 → ∃ i, inLine i y) :
    (∃ x, eligible x ∧ q x ≤ B) ↔
      (∃ x, eligible x ∧ q x ≤ B ∧ residual x = 0) ∨
      (∃ i x, eligible x ∧ q x ≤ B ∧ inLine i (residual x)) := by
  constructor
  · rintro ⟨x, hx, hB⟩
    have select (v : X) (hv : eligible v) (hV : q v ≤ B)
        (hsmall : energy (residual v) ≤ rho * B / 2) :
        (∃ w, eligible w ∧ q w ≤ B ∧ residual w = 0) ∨
        (∃ i w, eligible w ∧ q w ≤ B ∧ inLine i (residual w)) := by
      by_cases hzero : residual v = 0
      · exact Or.inl ⟨v, hv, hV, hzero⟩
      · obtain ⟨i, hi⟩ := hcover _ hzero hsmall
        exact Or.inr ⟨i, v, hv, hV, hi⟩
    by_cases h : energy (residual x) ≤ rho * B / 2
    · exact select x hx hB h
    · apply select (rotate x) (hpreserve x hx) ((hisometry x).le.trans hB)
      linarith [hpair x, mul_le_mul_of_nonneg_left hB hrho]
  · rintro (⟨x, hx, hB, _⟩ | ⟨_, x, hx, hB, _⟩)
    all_goals exact ⟨x, hx, hB⟩

/-- Specialization to ordinary nonzero SVP. -/
theorem direction_decision_iff {X Y I : Type*} [Zero X] [Zero Y]
    (q : X → ℝ) (energy : Y → ℝ) (rotate : X → X) (residual : X → Y)
    (inLine : I → Y → Prop) (B rho : ℝ) (hrho : 0 ≤ rho)
    (hisometry : ∀ x, q (rotate x) = q x)
    (hnonzero : ∀ x, x ≠ 0 → rotate x ≠ 0)
    (hpair : ∀ x, energy (residual x) + energy (residual (rotate x)) ≤ rho * q x)
    (hcover : ∀ y, y ≠ 0 → energy y ≤ rho * B / 2 → ∃ i, inLine i y) :
    (∃ x, x ≠ 0 ∧ q x ≤ B) ↔
      (∃ x, x ≠ 0 ∧ q x ≤ B ∧ residual x = 0) ∨
      (∃ i x, x ≠ 0 ∧ q x ≤ B ∧ inLine i (residual x)) := by
  exact eligible_direction_decision_iff (fun x => x ≠ 0) q energy rotate residual
    inLine B rho hrho hisometry hnonzero hpair hcover

/-- Terminal prefixes on one residual line modulo `p` have all two-by-two
minors divisible by `p`. These are actual coordinate lift equations;
neither primality nor a domain hypothesis is needed. -/
theorem terminal_prefix_minors_dvd {R I : Type*} [CommRing R]
    (p a b : R) (v x y e f : I → R)
    (hx : ∀ i, x i = a * v i + p * e i)
    (hy : ∀ i, y i = b * v i + p * f i) (i j : I) :
    p ∣ x i * y j - x j * y i := by
  refine ⟨a * (v i * f j - v j * f i) +
    b * (e i * v j - e j * v i) + p * (e i * f j - e j * f i), ?_⟩
  rw [hx i, hy j, hx j, hy i]
  ring

/-- The same terminal-prefix mechanism stated directly as congruences. -/
theorem terminal_prefix_minors_dvd_of_dvd {R I : Type*} [CommRing R]
    (p a b : R) (v x y : I → R)
    (hx : ∀ i, p ∣ x i - a * v i)
    (hy : ∀ i, p ∣ y i - b * v i) (i j : I) :
    p ∣ x i * y j - x j * y i := by
  obtain ⟨ei, hei⟩ := hx i
  obtain ⟨ej, hej⟩ := hx j
  obtain ⟨fi, hfi⟩ := hy i
  obtain ⟨fj, hfj⟩ := hy j
  have hxi : x i = a * v i + p * ei := by
    calc
      x i = (x i - a * v i) + a * v i := by ring
      _ = a * v i + p * ei := by rw [hei]; ring
  have hxj : x j = a * v j + p * ej := by
    calc
      x j = (x j - a * v j) + a * v j := by ring
      _ = a * v j + p * ej := by rw [hej]; ring
  have hyi : y i = b * v i + p * fi := by
    calc
      y i = (y i - b * v i) + b * v i := by ring
      _ = b * v i + p * fi := by rw [hfi]; ring
  have hyj : y j = b * v j + p * fj := by
    calc
      y j = (y j - b * v j) + b * v j := by ring
      _ = b * v j + p * fj := by rw [hfj]; ring
  refine ⟨a * (v i * fj - v j * fi) +
    b * (ei * v j - ej * v i) + p * (ei * fj - ej * fi), ?_⟩
  rw [hxi, hyj, hxj, hyi]
  ring

/-- Over a field, vanishing minors and a nonzero pivot give an explicit
proportionality scalar. This requires no abstract projective-space cover. -/
theorem proportional_of_zero_minors {F I : Type*} [Field F]
    (x y : I → F) (k : I) (hk : x k ≠ 0)
    (hminor : ∀ i j, x i * y j - x j * y i = 0) :
    ∃ c : F, ∀ i, y i = c * x i := by
  refine ⟨(x k)⁻¹ * y k, ?_⟩
  intro i
  have hm : x k * y i = x i * y k := sub_eq_zero.mp (hminor k i)
  calc
    y i = ((x k)⁻¹ * x k) * y i := by rw [inv_mul_cancel₀ hk, one_mul]
    _ = (x k)⁻¹ * (x k * y i) := by ring
    _ = (x k)⁻¹ * (x i * y k) := by rw [hm]
    _ = ((x k)⁻¹ * y k) * x i := by ring

end Rumor.ConductorDirections

#print axioms Rumor.ConductorDirections.quotient_slope
#print axioms Rumor.ConductorDirections.modified_slope
#print axioms Rumor.ConductorDirections.eligible_direction_decision_iff
#print axioms Rumor.ConductorDirections.direction_decision_iff
#print axioms Rumor.ConductorDirections.terminal_prefix_minors_dvd
#print axioms Rumor.ConductorDirections.terminal_prefix_minors_dvd_of_dvd
#print axioms Rumor.ConductorDirections.proportional_of_zero_minors
