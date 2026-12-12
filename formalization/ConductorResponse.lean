import Mathlib.Algebra.Group.Units.Defs
import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
Exact coefficient responses for multiplication by `u + zeta`, where
`zeta^2 = eta`, and an abstract coefficient spectral gate.

The image and coset statements are ring identities. Cancellation from the
first coefficient requires the explicitly stated hypothesis `IsUnit eta`.
The response statements transport an existential energy threshold; they do
not assume or construct a CVP optimizer. The final spectral theorem assumes
its weight and energy certificates, and does not certify them for an input.
-/

namespace Rumor.ConductorResponse

section RingIdentities

variable {R : Type*} [CommRing R]

def modulus (u eta : R) : R := u ^ 2 - eta

def generatorMap (u eta : R) (p : R × R) : R × R :=
  (u * p.1 + eta * p.2, p.1 + u * p.2)

def InImage (u eta a b : R) : Prop :=
  ∃ c d : R, a = u * c + eta * d ∧ b = c + u * d

theorem inImage_iff_range (u eta a b : R) :
    InImage u eta a b ↔ ∃ p : R × R, generatorMap u eta p = (a, b) := by
  constructor
  · rintro ⟨c, d, ha, hb⟩
    exact ⟨(c, d), Prod.ext ha.symm hb.symm⟩
  · rintro ⟨⟨c, d⟩, hp⟩
    exact ⟨c, d, (congrArg Prod.fst hp).symm, (congrArg Prod.snd hp).symm⟩

/-- Exact image of multiplication by `u + zeta`; no domain assumption. -/
theorem inImage_iff_dvd (u eta a b : R) :
    InImage u eta a b ↔ modulus u eta ∣ u * b - a := by
  constructor
  · rintro ⟨c, d, rfl, rfl⟩
    refine ⟨d, ?_⟩
    simp only [modulus]
    ring
  · rintro ⟨d, hd⟩
    refine ⟨b - u * d, d, ?_, ?_⟩
    · calc
        a = u * b - (u * b - a) := by ring
        _ = u * b - modulus u eta * d := by rw [hd]
        _ = u * (b - u * d) + eta * d := by simp only [modulus]; ring
    · ring

/-- Both conductor residuals have independent generator parameters. -/
theorem generator_residuals (u eta c d : R) :
    (u * c + eta * d - u * (c + u * d),
      eta * (c + u * d) - u * (u * c + eta * d)) =
    (-modulus u eta * d, -modulus u eta * c) := by
  apply Prod.ext <;> simp only [modulus] <;> ring

/-- Prescribing the second coefficient class leaves two independent cosets. -/
theorem second_class_iff_independent (u eta a b s : R) :
    (InImage u eta a b ∧ modulus u eta ∣ b - s) ↔
      ∃ c d : R, a = u * s + modulus u eta * c ∧
        b = s + modulus u eta * d := by
  constructor
  · rintro ⟨hi, ⟨d, hd⟩⟩
    obtain ⟨t, ht⟩ := (inImage_iff_dvd u eta a b).mp hi
    have hb : b = s + modulus u eta * d := by
      calc
        b = (b - s) + s := by ring
        _ = s + modulus u eta * d := by rw [hd]; ring
    refine ⟨u * d - t, d, ?_, hb⟩
    calc
      a = u * b - (u * b - a) := by ring
      _ = u * (s + modulus u eta * d) - modulus u eta * t := by rw [ht, hb]
      _ = u * s + modulus u eta * (u * d - t) := by ring
  · rintro ⟨c, d, rfl, rfl⟩
    constructor
    · apply (inImage_iff_dvd _ _ _ _).mpr
      exact ⟨u * d - c, by ring⟩
    · exact ⟨d, by ring⟩

/-- `u` is invertible modulo `u^2 - eta` when `eta` is a unit. -/
theorem cancel_u_modulus (u eta z : R) (heta : IsUnit eta)
    (hz : modulus u eta ∣ u * z) : modulus u eta ∣ z := by
  obtain ⟨v, hv⟩ := heta.exists_right_inv
  obtain ⟨t, ht⟩ := hz
  have he : eta * z = modulus u eta * (u * t - z) := by
    calc
      eta * z = u * (u * z) - modulus u eta * z := by simp only [modulus]; ring
      _ = modulus u eta * (u * t - z) := by rw [ht]; ring
  refine ⟨(u * t - z) * v, ?_⟩
  calc
    z = z * (eta * v) := by rw [hv]; ring
    _ = (eta * z) * v := by ring
    _ = modulus u eta * ((u * t - z) * v) := by rw [he]; ring

/-- The corresponding first-coefficient conditioning needs the unit hypothesis. -/
theorem first_class_iff_independent (u eta a b s : R) (heta : IsUnit eta) :
    (InImage u eta a b ∧ modulus u eta ∣ a - u * s) ↔
      ∃ c d : R, a = u * s + modulus u eta * c ∧
        b = s + modulus u eta * d := by
  constructor
  · rintro ⟨hi, ⟨c, hc⟩⟩
    obtain ⟨t, ht⟩ := (inImage_iff_dvd u eta a b).mp hi
    have hu : modulus u eta ∣ u * (b - s) := by
      refine ⟨t + c, ?_⟩
      calc
        u * (b - s) = (u * b - a) + (a - u * s) := by ring
        _ = modulus u eta * (t + c) := by rw [ht, hc]; ring
    exact (second_class_iff_independent u eta a b s).mp
      ⟨hi, cancel_u_modulus u eta (b - s) heta hu⟩
  · intro h
    have hb := (second_class_iff_independent u eta a b s).mpr h
    rcases h with ⟨c, d, ha, hd⟩
    exact ⟨hb.1, c, by rw [ha]; ring⟩

/-- A conditioned coefficient response is exactly a pair of independent
coset variables. No minimizer or closest-point oracle is assumed. -/
theorem second_response_iff (u eta s : R) (q0 q1 : R → ℝ) (B : ℝ) :
    (∃ a b : R, InImage u eta a b ∧ modulus u eta ∣ b - s ∧
      q0 a + q1 b ≤ B) ↔
    ∃ c d : R, q0 (u * s + modulus u eta * c) +
      q1 (s + modulus u eta * d) ≤ B := by
  constructor
  · rintro ⟨a, b, hi, hs, he⟩
    obtain ⟨c, d, ha, hb⟩ := (second_class_iff_independent u eta a b s).mp ⟨hi, hs⟩
    exact ⟨c, d, by simpa only [ha, hb] using he⟩
  · rintro ⟨c, d, he⟩
    have hp := (second_class_iff_independent u eta
      (u * s + modulus u eta * c) (s + modulus u eta * d) s).mpr ⟨c, d, rfl, rfl⟩
    exact ⟨_, _, hp.1, hp.2, he⟩

theorem first_response_iff (u eta s : R) (heta : IsUnit eta)
    (q0 q1 : R → ℝ) (B : ℝ) :
    (∃ a b : R, InImage u eta a b ∧ modulus u eta ∣ a - u * s ∧
      q0 a + q1 b ≤ B) ↔
    ∃ c d : R, q0 (u * s + modulus u eta * c) +
      q1 (s + modulus u eta * d) ≤ B := by
  constructor
  · rintro ⟨a, b, hi, hs, he⟩
    obtain ⟨c, d, ha, hb⟩ := (first_class_iff_independent u eta a b s heta).mp ⟨hi, hs⟩
    exact ⟨c, d, by simpa only [ha, hb] using he⟩
  · rintro ⟨c, d, he⟩
    have hp := (first_class_iff_independent u eta
      (u * s + modulus u eta * c) (s + modulus u eta * d) s heta).mpr ⟨c, d, rfl, rfl⟩
    exact ⟨_, _, hp.1, hp.2, he⟩

end RingIdentities

section SpectralGate

variable {X : Type*} [Zero X]

/-- The explicit certificates needed to classify the shortest-vector set. -/
structure CoefficientGate (X : Type*) [Zero X] where
  energy : X → ℝ
  weight : X → ℝ
  orbit : X → Prop
  lower : ℝ
  upper : ℝ
  orbitEnergy : ℝ
  lower_pos : 0 < lower
  weight_zero : weight 0 = 0
  lower_bound : ∀ x, lower * weight x ≤ energy x
  orbit_nonempty : ∃ x, orbit x
  orbit_weight : ∀ x, orbit x → weight x = 1
  orbit_energy : ∀ x, orbit x → energy x = orbitEnergy
  orbitEnergy_le : orbitEnergy ≤ upper
  outside_weight : ∀ x, x ≠ 0 → ¬orbit x → 2 ≤ weight x
  gap : upper < 2 * lower

def IsShortest (q : X → ℝ) (x : X) : Prop :=
  x ≠ 0 ∧ ∀ y, y ≠ 0 → q x ≤ q y

theorem orbit_ne_zero (c : CoefficientGate X) {x : X} (hx : c.orbit x) : x ≠ 0 := by
  intro hzero
  have hw := c.orbit_weight x hx
  rw [hzero, c.weight_zero] at hw
  norm_num at hw

theorem orbitEnergy_pos (c : CoefficientGate X) : 0 < c.orbitEnergy := by
  obtain ⟨x, hx⟩ := c.orbit_nonempty
  have h := c.lower_bound x
  rw [c.orbit_weight x hx, c.orbit_energy x hx, mul_one] at h
  exact lt_of_lt_of_le c.lower_pos h

/-- Every nonzero point outside the orbit is strictly above its common energy. -/
theorem outside_strict (c : CoefficientGate X) {x : X}
    (hx : x ≠ 0) (hout : ¬c.orbit x) : c.orbitEnergy < c.energy x := by
  have hw := c.outside_weight x hx hout
  have hl := c.lower_bound x
  have hm := mul_le_mul_of_nonneg_left hw c.lower_pos.le
  have hg := c.gap
  have hu := c.orbitEnergy_le
  nlinarith

/-- A threshold at the spectral upper bound contains no nonzero outsider. -/
theorem below_upper_in_orbit (c : CoefficientGate X) {x : X}
    (hx : x ≠ 0) (he : c.energy x ≤ c.upper) : c.orbit x := by
  by_contra hout
  have hw := c.outside_weight x hx hout
  have hl := c.lower_bound x
  have hm := mul_le_mul_of_nonneg_left hw c.lower_pos.le
  have hg := c.gap
  nlinarith

/-- Exact classification of the global shortest vectors from the certificates. -/
theorem isShortest_iff_orbit (c : CoefficientGate X) (x : X) :
    IsShortest c.energy x ↔ c.orbit x := by
  constructor
  · rintro ⟨hx, hmin⟩
    by_contra hout
    obtain ⟨y, hy⟩ := c.orbit_nonempty
    have hxy := hmin y (orbit_ne_zero c hy)
    have hstrict := outside_strict c hx hout
    rw [c.orbit_energy y hy] at hxy
    linarith
  · intro hx
    refine ⟨orbit_ne_zero c hx, ?_⟩
    intro y hy
    by_cases hyo : c.orbit y
    · rw [c.orbit_energy x hx, c.orbit_energy y hyo]
    · rw [c.orbit_energy x hx]
      exact (outside_strict c hy hyo).le

theorem exists_shortest (c : CoefficientGate X) : ∃ x, IsShortest c.energy x := by
  obtain ⟨x, hx⟩ := c.orbit_nonempty
  exact ⟨x, (isShortest_iff_orbit c x).mpr hx⟩

end SpectralGate

end Rumor.ConductorResponse
