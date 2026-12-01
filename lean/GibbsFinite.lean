import GibbsSpectral
import DyadicUnits
import RotationAmplification
import Mathlib.Data.Fintype.Card

/-!
Finite Gibbs concentration and a finite-coordinate implementation of the
norm-97 benchmark. This supplies neither a universal sampler nor a uniform
quasipolynomial complexity theorem.
-/

namespace Rumor.GibbsFinite

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

def upperWeight {A : Type*} [Fintype A] (t : F) (E : A → ℕ) (minimum : ℕ) : F :=
  ∑ x, if minimum < E x then t ^ E x else 0

def nonzeroWeight {A : Type*} [Fintype A] (t : F) (E : A → ℕ) : F :=
  ∑ x, if E x = 0 then 0 else t ^ E x

theorem upperWeight_bound {A : Type*} [Fintype A] (t : F)
    (ht : 0 ≤ t) (ht1 : t ≤ 1) (E : A → ℕ) (minimum gap : ℕ)
    (hgap : ∀ x, minimum < E x → minimum + gap ≤ E x) :
    upperWeight t E minimum ≤ (Fintype.card A : F) * t ^ (minimum + gap) := by
  classical
  calc
    upperWeight t E minimum ≤ ∑ _x : A, t ^ (minimum + gap) := by
      apply Finset.sum_le_sum
      intro x _
      by_cases hx : minimum < E x
      · simpa only [hx, ite_true] using
          pow_le_pow_of_le_one ht ht1 (hgap x hx)
      · simp only [hx, ite_false]
        exact pow_nonneg ht _
    _ = (Fintype.card A : F) * t ^ (minimum + gap) := by simp

theorem minimumWeight_lower {A : Type*} [Fintype A] (t : F) (ht : 0 ≤ t)
    (E : A → ℕ) (minimum : ℕ) (x : A) (hx : E x = minimum) :
    t ^ minimum ≤ GibbsLift.minimumWeight t E minimum := by
  classical
  simpa only [GibbsLift.minimumWeight, hx, ite_true] using
    (Finset.single_le_sum
      (f := fun y : A => if E y = minimum then t ^ minimum else 0)
      (fun y _ => by split_ifs <;> positivity) (Finset.mem_univ x))

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem nonzeroWeight_split {A : Type*} [Fintype A] (t : F) (E : A → ℕ)
    (minimum : ℕ) (hm : 0 < minimum)
    (hmin : ∀ x, E x ≠ 0 → minimum ≤ E x) :
    nonzeroWeight t E = GibbsLift.minimumWeight t E minimum + upperWeight t E minimum := by
  classical
  unfold nonzeroWeight GibbsLift.minimumWeight upperWeight
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro x _
  by_cases hz : E x = 0
  · simp [hz, Nat.ne_of_lt hm]
  · by_cases he : E x = minimum
    · simp [he, Nat.ne_of_gt hm]
    · have hl : minimum < E x := lt_of_le_of_ne (hmin x hz) (Ne.symm he)
      simp [hz, he, hl]

/-- A finite energy gap bounds all excited weight, without enumerating points. -/
theorem conditional_minimum_lower {A : Type*} [Fintype A] (t : F)
    (ht : 0 < t) (ht1 : t ≤ 1) (E : A → ℕ) (minimum gap : ℕ)
    (hm : 0 < minimum) (hmin : ∀ x, E x ≠ 0 → minimum ≤ E x)
    (hgap : ∀ x, minimum < E x → minimum + gap ≤ E x)
    (x : A) (hx : E x = minimum) :
    1 / (1 + (Fintype.card A : F) * t ^ gap) ≤
      GibbsLift.minimumWeight t E minimum / nonzeroWeight t E := by
  have hW := minimumWeight_lower t (le_of_lt ht) E minimum x hx
  have hB := upperWeight_bound t (le_of_lt ht) ht1 E minimum gap hgap
  have hp : 0 < t ^ minimum := pow_pos ht _
  have hN : 0 ≤ (Fintype.card A : F) * t ^ gap :=
    mul_nonneg (Nat.cast_nonneg _) (pow_nonneg (le_of_lt ht) _)
  have hB0 : 0 ≤ upperWeight t E minimum := by
    classical
    apply Finset.sum_nonneg
    intro y _
    split_ifs <;> positivity
  have hden : 0 < nonzeroWeight t E := by
    rw [nonzeroWeight_split t E minimum hm hmin]
    linarith
  apply (div_le_div_iff₀ (by linarith : (0 : F) < 1 + (Fintype.card A : F) * t ^ gap)
      hden).mpr
  rw [one_mul, nonzeroWeight_split t E minimum hm hmin]
  rw [pow_add] at hB
  have hmul := mul_le_mul_of_nonneg_right hW hN
  nlinarith

namespace Norm97

open DyadicCounterexample GibbsSpectral

abbrev Point := Fin 16 → Fin 9

def decode (x : Point) : Vec := fun i => (x i).val - 4

def E (x : Point) : ℕ := (q (decode x)).toNat

def witnessPoint : Point := fun i =>
  if i.val = 0 then 5 else if i.val = 1 then 3 else if i.val = 3 then 5 else 4

theorem decode_witness : decode witnessPoint = witness := by
  ext i
  fin_cases i <;> decide +kernel

theorem witness_energy : E witnessPoint = 10 := by
  rw [E, decode_witness, DyadicCounterexample.witness_energy]
  decide

theorem energy_nonnegative (v : Vec) : 0 ≤ q v := by
  by_cases hv : v = 0
  · subst v
    decide +kernel
  · have := exact_lower_bound v hv
    omega

theorem energy_zero_iff (v : Vec) : q v = 0 ↔ v = 0 := by
  constructor
  · intro h
    by_contra hv
    have := exact_lower_bound v hv
    omega
  · rintro rfl
    decide +kernel

theorem energy_lower (x : Point) (hx : E x ≠ 0) : 10 ≤ E x := by
  have hv : decode x ≠ 0 := by
    intro h
    have he := (energy_zero_iff (decode x)).mpr h
    simp [E, he] at hx
  have := exact_lower_bound (decode x) hv
  dsimp [E]
  omega

theorem energy_gap (x : Point) (hx : 10 < E x) : 10 + 2 ≤ E x := by
  have := energy_nonnegative (decode x)
  have := energy_even (decode x)
  dsimp [E] at *
  omega

theorem normSquared_eq_sum (v : Vec) : normSquared v = ∑ i : Fin 16, (v i) ^ 2 := by
  simp [normSquared, coordinates, Fin.sum_univ_succ]

theorem coordinate_squared_le_norm (v : Vec) (i : Fin 16) :
    (v i) ^ 2 ≤ normSquared v := by
  rw [normSquared_eq_sum]
  exact Finset.single_le_sum (fun j _ => sq_nonneg (v j)) (Finset.mem_univ i)

/-- The finite box contains every shortest vector of the infinite lattice. -/
theorem shortest_in_box (v : Vec) (hv : q v ≤ 10) :
    ∀ i : Fin 16, -4 ≤ v i ∧ v i ≤ 4 := by
  intro i
  have hcoord := coordinate_squared_le_norm v i
  have hspec := euclidean_lower_bound v
  constructor <;> nlinarith

theorem decode_covers_shortest (v : Vec) (hv : q v ≤ 10) : ∃ x : Point, decode x = v := by
  have hb := shortest_in_box v hv
  let x : Point := fun i => ⟨(v i + 4).toNat, by have := hb i; omega⟩
  refine ⟨x, ?_⟩
  ext i
  have := hb i
  change (((v i + 4).toNat : ℤ) - 4) = v i
  omega

theorem point_card : Fintype.card Point = 9 ^ 16 := by
  simp [Point]

theorem conditional_accuracy (t : F) (ht : 0 < t) (ht1 : t ≤ 1) :
    1 / (1 + (9 ^ 16 : F) * t ^ 2) ≤
      GibbsLift.minimumWeight t E 10 / nonzeroWeight t E := by
  have h := conditional_minimum_lower t ht ht1 E 10 2 (by decide)
    energy_lower energy_gap witnessPoint witness_energy
  simpa only [point_card, Nat.cast_pow, Nat.cast_ofNat] using h

def coordinateWeight (s : F) (j : Fin 9) : F := s ^ (((j.val : ℤ) - 4) ^ 2).toNat

def theta (s : F) : F := ∑ j : Fin 9, coordinateWeight s j

def proposalWeight (s : F) (x : Point) : F := ∏ i : Fin 16, coordinateWeight s (x i)

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem proposal_partition (s : F) : ∑ x : Point, proposalWeight s x = theta s ^ 16 := by
  unfold proposalWeight
  rw [← Fintype.prod_sum]
  simp [theta]

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem proposal_eq_norm (s : F) (x : Point) :
    proposalWeight s x = s ^ (normSquared (decode x)).toNat := by
  have hcast : ((∑ i : Fin 16, ((decode x i) ^ 2).toNat : ℕ) : ℤ) =
      normSquared (decode x) := by
    rw [normSquared_eq_sum, Nat.cast_sum]
    apply Finset.sum_congr rfl
    intro i _
    exact Int.toNat_of_nonneg (sq_nonneg _)
  have hn : (∑ i : Fin 16, ((decode x i) ^ 2).toNat) =
      (normSquared (decode x)).toNat := by omega
  unfold proposalWeight coordinateWeight
  rw [Finset.prod_pow_eq_pow_sum]
  change s ^ (∑ i : Fin 16, ((decode x i) ^ 2).toNat) = _
  rw [hn]

def acceptance (s t : F) (x : Point) : F :=
  if decode x = 0 then 0 else
    (t / s ^ 2) ^ (E x - 10) * s ^ (2 * E x - (normSquared (decode x)).toNat)

theorem acceptance_probability (s t : F) (hs : 0 < s) (hs1 : s ≤ 1)
    (ht : 0 ≤ t) (hts : t ≤ s ^ 2) (x : Point) :
    0 ≤ acceptance s t x ∧ acceptance s t x ≤ 1 := by
  unfold acceptance
  split_ifs
  · exact ⟨le_rfl, zero_le_one⟩
  · exact GibbsLift.shifted_rejection_probability s t hs hs1 2 ht hts _ _

def acceptedWeight (s t : F) (x : Point) : F := proposalWeight s x * acceptance s t x

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem accepted_weight_shift (s t : F) (hs : s ≠ 0) (x : Point)
    (hx : decode x ≠ 0) :
    acceptedWeight s t x = s ^ 20 * t ^ (E x - 10) := by
  unfold acceptedWeight acceptance
  rw [ite_eq_right_iff.mpr (fun h => (hx h).elim), proposal_eq_norm]
  simpa only [E, mul_assoc] using shifted_weight_correct s t hs (decode x) hx

theorem accepted_weight_nonnegative (s t : F) (hs : 0 ≤ s) (ht : 0 ≤ t) (x : Point) :
    0 ≤ acceptedWeight s t x := by
  unfold acceptedWeight acceptance
  rw [proposal_eq_norm]
  split_ifs
  · simp
  · exact mul_nonneg (pow_nonneg hs _) (mul_nonneg
      (pow_nonneg (div_nonneg ht (pow_nonneg hs _)) _) (pow_nonneg hs _))

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem accepted_witness (s t : F) (hs : s ≠ 0) :
    acceptedWeight s t witnessPoint = s ^ 20 := by
  have hw : decode witnessPoint ≠ 0 := by rw [decode_witness]; exact witness_nonzero
  rw [accepted_weight_shift s t hs witnessPoint hw, witness_energy]
  simp

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem accepted_weight_gibbs (s t : F) (hs : s ≠ 0) (ht : t ≠ 0) (x : Point) :
    acceptedWeight s t x =
      (s ^ 20 / t ^ 10) * (if E x = 0 then 0 else t ^ E x) := by
  by_cases hx : decode x = 0
  · have he : E x = 0 := by simp [E, (energy_zero_iff _).mpr hx]
    simp [acceptedWeight, acceptance, hx, he]
  · have he : 10 ≤ E x := by
      have h := exact_lower_bound (decode x) hx
      dsimp [E]
      omega
    have he0 : E x ≠ 0 := by omega
    rw [accepted_weight_shift s t hs x hx, ite_eq_right_iff.mpr (fun h => (he0 h).elim)]
    calc
      s ^ 20 * t ^ (E x - 10) =
          (s ^ 20 / t ^ 10) * (t ^ 10 * t ^ (E x - 10)) := by
        have hp : t ^ 10 ≠ 0 := pow_ne_zero _ ht
        field_simp
      _ = _ := by rw [GibbsLift.rejection_weight t (E x) 10 he]

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem accepted_partition (s t : F) (hs : s ≠ 0) (ht : t ≠ 0) :
    (∑ x : Point, acceptedWeight s t x) = (s ^ 20 / t ^ 10) * nonzeroWeight t E := by
  simp_rw [accepted_weight_gibbs s t hs ht]
  rw [← Finset.mul_sum]
  rfl

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem accepted_minimum_mass (s t : F) (hs : s ≠ 0) (ht : t ≠ 0) :
    (∑ x : Point, if E x = 10 then acceptedWeight s t x else 0) =
      (s ^ 20 / t ^ 10) * GibbsLift.minimumWeight t E 10 := by
  classical
  unfold GibbsLift.minimumWeight
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro x _
  rw [accepted_weight_gibbs s t hs ht]
  by_cases he : E x = 10 <;> simp [he]

omit [LinearOrder F] [IsStrictOrderedRing F] in
/-- Conditioning the finite rejection circuit gives exactly the nonzero Gibbs law. -/
theorem accepted_conditional_minimum (s t : F) (hs : s ≠ 0) (ht : t ≠ 0) :
    (∑ x : Point, if E x = 10 then acceptedWeight s t x else 0) /
        (∑ x : Point, acceptedWeight s t x) =
      GibbsLift.minimumWeight t E 10 / nonzeroWeight t E := by
  rw [accepted_minimum_mass s t hs ht, accepted_partition s t hs ht]
  have hfactor : s ^ 20 / t ^ 10 ≠ 0 := div_ne_zero (pow_ne_zero _ hs) (pow_ne_zero _ ht)
  exact mul_div_mul_left _ _ hfactor

theorem theta_positive (s : F) (hs : 0 ≤ s) : 0 < theta s := by
  have h : (1 : F) ≤ theta s := by
    have h := Finset.single_le_sum (s := (Finset.univ : Finset (Fin 9)))
      (f := coordinateWeight s) (fun j _ => pow_nonneg hs _) (Finset.mem_univ (4 : Fin 9))
    simpa [theta, coordinateWeight] using h
  linarith

/-- A witness bounds success; the witness is not an input to the sampler. -/
theorem acceptance_mass_lower (s t : F) (hs : 0 < s) (ht : 0 ≤ t) :
    s ^ 20 / theta s ^ 16 ≤ (∑ x : Point, acceptedWeight s t x) / theta s ^ 16 := by
  apply (div_le_div_iff_of_pos_right (pow_pos (theta_positive s (le_of_lt hs)) _)).mpr
  have h := Finset.single_le_sum
    (f := acceptedWeight s t) (fun x _ => accepted_weight_nonnegative s t (le_of_lt hs) ht x)
    (Finset.mem_univ witnessPoint)
  rwa [accepted_witness s t (ne_of_gt hs)] at h

theorem acceptance_mass_upper (s t : F) (hs : 0 < s) (hs1 : s ≤ 1)
    (ht : 0 ≤ t) (hts : t ≤ s ^ 2) :
    (∑ x : Point, acceptedWeight s t x) / theta s ^ 16 ≤ 1 := by
  apply (div_le_one₀ (pow_pos (theta_positive s (le_of_lt hs)) _)).mpr
  calc
    (∑ x : Point, acceptedWeight s t x) ≤ ∑ x : Point, proposalWeight s x := by
      apply Finset.sum_le_sum
      intro x _
      have hA := (acceptance_probability s t hs hs1 ht hts x).2
      have hw : 0 ≤ proposalWeight s x := by
        rw [proposal_eq_norm]
        exact pow_nonneg (le_of_lt hs) _
      simpa only [acceptedWeight, mul_one] using mul_le_mul_of_nonneg_left hA hw
    _ = _ := proposal_partition s

theorem finite_temperature_accuracy :
    (99999999 / 100000000 : ℚ) ≤
      GibbsLift.minimumWeight (1 / 2 ^ 40 : ℚ) E 10 /
        nonzeroWeight (1 / 2 ^ 40 : ℚ) E := by
  apply le_trans _ (conditional_accuracy (1 / 2 ^ 40 : ℚ) (by norm_num) (by norm_num))
  norm_num

theorem amplification_budget :
    (1 : ℚ) ≤ (2 ^ 18) ^ 2 * ((2 / 3 : ℚ) ^ 20 / theta (2 / 3 : ℚ) ^ 16) := by
  decide +kernel

/-- The concrete finite sampler satisfies the unknown-probability Grover bound. -/
theorem sampler_round_lower :
    (1 / 8 : ℚ) ≤ RotationAmplification.mixedRound
      ((∑ x : Point, acceptedWeight (2 / 3 : ℚ) (1 / 2 ^ 40 : ℚ) x) /
        theta (2 / 3 : ℚ) ^ 16) (2 ^ 18) := by
  apply RotationAmplification.mixed_round_lower _
    ((2 / 3 : ℚ) ^ 20 / theta (2 / 3 : ℚ) ^ 16)
  · decide +kernel
  · exact acceptance_mass_lower _ _ (by norm_num) (by norm_num)
  · exact acceptance_mass_upper _ _ (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  · decide
  · simpa only [Nat.cast_pow, Nat.cast_ofNat] using amplification_budget

theorem repetition_budget : (7 / 8 : ℚ) ^ 80 < 1 / 40000 := by decide +kernel

theorem total_error_budget :
    (9999 / 10000 : ℚ) <
      (1 - (7 / 8 : ℚ) ^ 80) * (1 / (1 + 9 ^ 16 * (1 / 2 ^ 40 : ℚ) ^ 2)) -
        2 * (80 * (2 * 2 ^ 18 + 1)) / 2 ^ 80 := by
  decide +kernel

end Norm97

end Rumor.GibbsFinite
