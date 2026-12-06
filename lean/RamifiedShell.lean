import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Pi
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Finset.Max
import Mathlib.Data.Int.Interval
import Mathlib.Algebra.Module.LinearMap.End
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

/-!
Certified finite-radius transport for an actual ramified affine image.

P=1+J, pi=1-J, S=1-J^2 are the actual integer linear operations.
The original quadratic energy is defined by q_original(x)=q_H(Px),
where q_H is an explicit finite real matrix quadratic form.

A feasible binary witness and real spectral inequalities are explicit
verification certificates. They imply global bounded-decision equivalence
to the bounded integral image, without assuming a global minimizer or an
optimization oracle. Construction of the binary syndrome witness and any
universal conditioning theorem are NOT formalized here.
-/

namespace Rumor.RamifiedShell

noncomputable section

abbrev ZVec (d : ℕ) := Fin d → ℤ
abbrev RVec (d : ℕ) := Fin d → ℝ
abbrev Mat (d : ℕ) := Fin d → Fin d → ℝ

def castVec {d : ℕ} (y : ZVec d) : RVec d := fun i => (y i : ℝ)
def realNormSq {d : ℕ} (y : RVec d) : ℝ := ∑ i, (y i) ^ 2
def normSq {d : ℕ} (y : ZVec d) : ℝ := realNormSq (castVec y)
def quadratic {d : ℕ} (H : Mat d) (y : RVec d) : ℝ :=
  ∑ i, ∑ j, y i * H i j * y j
def energy {d : ℕ} (H : Mat d) (y : ZVec d) : ℝ := quadratic H (castVec y)

def plus {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d) (x : ZVec d) : ZVec d := x + J x
def pi {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d) (x : ZVec d) : ZVec d := x - J x
def evenPi {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d) (x : ZVec d) : ZVec d := x - J (J x)

def InCoset {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d) (δ x : ZVec d) : Prop :=
  ∃ z, x = δ + pi J z
def InImage {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d) (δ y : ZVec d) : Prop :=
  ∃ z, y = plus J δ + evenPi J z
def originalEnergy {d : ℕ} (H : Mat d) (J : ZVec d →ₗ[ℤ] ZVec d)
    (x : ZVec d) : ℝ := energy H (plus J x)
def Binary {d : ℕ} (y : ZVec d) : Prop := ∀ i, y i = 0 ∨ y i = 1

/-- Exact real PSD/spectral inequalities, to be verified for the actual H. -/
def SpectralCertificate {d : ℕ} (H : Mat d) (a b : ℝ) : Prop :=
  ∀ y : RVec d, a * realNormSq y ≤ quadratic H y ∧
    quadratic H y ≤ b * realNormSq y

/-- A supplied witness, including its exact integral affine-image identity. -/
structure BinaryWitness {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k : ℕ) where
  vector : ZVec d
  binary : Binary vector
  feasible : InImage J δ vector
  norm_bound : normSq vector ≤ (k : ℝ)

theorem scalar_transport {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d) (δ z : ZVec d) :
    plus J (δ + pi J z) = plus J δ + evenPi J z := by
  dsimp [plus, pi, evenPi]
  rw [map_add, map_sub]
  abel

theorem image_iff_scalar_image {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d)
    (δ y : ZVec d) :
    InImage J δ y ↔ ∃ x, InCoset J δ x ∧ plus J x = y := by
  constructor
  · rintro ⟨z, hz⟩
    exact ⟨δ + pi J z, ⟨z, rfl⟩, (scalar_transport J δ z).trans hz.symm⟩
  · rintro ⟨x, ⟨z, rfl⟩, hxy⟩
    exact ⟨z, hxy.symm.trans (scalar_transport J δ z)⟩

theorem original_decision_iff_image {d : ℕ} (H : Mat d)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (B : ℝ) :
    (∃ x, InCoset J δ x ∧ originalEnergy H J x ≤ B) ↔
      ∃ y, InImage J δ y ∧ energy H y ≤ B := by
  constructor
  · rintro ⟨x, hx, hq⟩
    exact ⟨plus J x, (image_iff_scalar_image J δ _).mpr ⟨x, hx, rfl⟩, hq⟩
  · rintro ⟨y, hy, hq⟩
    obtain ⟨x, hx, hxy⟩ := (image_iff_scalar_image J δ y).mp hy
    exact ⟨x, hx, by simpa only [originalEnergy, hxy] using hq⟩

theorem normSq_nonneg {d : ℕ} (y : ZVec d) : 0 ≤ normSq y := by
  change 0 ≤ ∑ i, (y i : ℝ) ^ 2
  exact Finset.sum_nonneg (fun _ _ => sq_nonneg _)

theorem spectral_on_integer_points {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (y : ZVec d) :
    a * normSq y ≤ energy H y ∧ energy H y ≤ b * normSq y :=
  h (castVec y)

theorem witness_energy_bound {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (hb : 0 ≤ b)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k : ℕ)
    (w : BinaryWitness J δ k) : energy H w.vector ≤ b * (k : ℝ) := by
  exact (spectral_on_integer_points H a b h w.vector).2.trans
    (mul_le_mul_of_nonneg_left w.norm_bound hb)

theorem witness_inside_radius {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a) (hb : 0 ≤ b)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k) (hcut : b * (k : ℝ) ≤ a * (K : ℝ)) :
    normSq w.vector ≤ (K : ℝ) := by
  have hl := (spectral_on_integer_points H a b h w.vector).1
  have hu := witness_energy_bound H a b h hb J δ k w
  nlinarith

/-- Every out-of-radius point is strictly dominated by the supplied witness.
No minimum-existence, search, or nearest-vector hypothesis occurs. -/
theorem outside_strict_domination {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a) (hb : 0 ≤ b)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k) (hcut : b * (k : ℝ) ≤ a * (K : ℝ))
    (y : ZVec d) (hy : (K : ℝ) < normSq y) :
    energy H w.vector < energy H y := by
  have hw := witness_energy_bound H a b h hb J δ k w
  have hl := (spectral_on_integer_points H a b h y).1
  have hm := mul_lt_mul_of_pos_left hy ha
  nlinarith

/-- Global image feasibility at every threshold is equivalent to the bounded
integer image ball. Its center and radius are actual, not oracle outputs. -/
theorem image_decision_iff_ball {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a) (hb : 0 ≤ b)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k) (hcut : b * (k : ℝ) ≤ a * (K : ℝ)) (B : ℝ) :
    (∃ y, InImage J δ y ∧ energy H y ≤ B) ↔
      ∃ y, InImage J δ y ∧ normSq y ≤ (K : ℝ) ∧ energy H y ≤ B := by
  constructor
  · rintro ⟨y, hy, hq⟩
    by_cases hyn : normSq y ≤ (K : ℝ)
    · exact ⟨y, hy, hyn, hq⟩
    · have hi := witness_inside_radius H a b h ha hb J δ k K w hcut
      have hdom := outside_strict_domination H a b h ha hb J δ k K w hcut y (lt_of_not_ge hyn)
      exact ⟨w.vector, w.feasible, hi, hdom.le.trans hq⟩
  · rintro ⟨y, hy, _, hq⟩
    exact ⟨y, hy, hq⟩

/-- The complete original-coset-to-bounded-image decision theorem. -/
theorem original_decision_iff_image_ball {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a) (hb : 0 ≤ b)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k) (hcut : b * (k : ℝ) ≤ a * (K : ℝ)) (B : ℝ) :
    (∃ x, InCoset J δ x ∧ originalEnergy H J x ≤ B) ↔
      ∃ y, InImage J δ y ∧ normSq y ≤ (K : ℝ) ∧ energy H y ≤ B := by
  exact (original_decision_iff_image H J δ B).trans
    (image_decision_iff_ball H a b h ha hb J δ k K w hcut B)

/-- The squared norm on the actual integer image has no fractional levels. -/
theorem normSq_integral {d : ℕ} (y : ZVec d) :
    normSq y = ((∑ i, (y i) ^ 2 : ℤ) : ℝ) := by
  simp [normSq, realNormSq, castVec]

theorem integer_norm_gap {d : ℕ} (K : ℕ) (y : ZVec d)
    (hy : (K : ℝ) < normSq y) : (K : ℝ) + 1 ≤ normSq y := by
  rw [normSq_integral] at hy ⊢
  have hi : (K : ℤ) < ∑ i, (y i) ^ 2 := by exact_mod_cast hy
  have hi' : (K : ℤ) + 1 ≤ ∑ i, (y i) ^ 2 := by omega
  exact_mod_cast hi'

/-- The sharp integer shell cutoff uses the ACTUAL feasible witness energy.
It covers K=floor(energy(w)/a) whenever a>0. -/
theorem sharp_outside_strict_domination {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k)
    (hsharp : energy H w.vector < a * ((K : ℝ) + 1))
    (y : ZVec d) (hy : (K : ℝ) < normSq y) :
    energy H w.vector < energy H y := by
  have hgap := integer_norm_gap K y hy
  have hm := mul_le_mul_of_nonneg_left hgap (le_of_lt ha)
  have hl := (spectral_on_integer_points H a b h y).1
  exact hsharp.trans_le (hm.trans hl)

theorem sharp_witness_inside_radius {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k)
    (hsharp : energy H w.vector < a * ((K : ℝ) + 1)) :
    normSq w.vector ≤ (K : ℝ) := by
  by_contra hn
  exact (lt_irrefl (energy H w.vector))
    (sharp_outside_strict_domination H a b h ha J δ k K w hsharp w.vector
      (lt_of_not_ge hn))

/-- Exact global image decision with the sharp floor-compatible radius. -/
theorem sharp_image_decision_iff_ball {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k)
    (hsharp : energy H w.vector < a * ((K : ℝ) + 1)) (B : ℝ) :
    (∃ y, InImage J δ y ∧ energy H y ≤ B) ↔
      ∃ y, InImage J δ y ∧ normSq y ≤ (K : ℝ) ∧ energy H y ≤ B := by
  constructor
  · rintro ⟨y, hy, hq⟩
    by_cases hyn : normSq y ≤ (K : ℝ)
    · exact ⟨y, hy, hyn, hq⟩
    · have hi := sharp_witness_inside_radius H a b h ha J δ k K w hsharp
      have hdom := sharp_outside_strict_domination H a b h ha J δ k K w hsharp y
        (lt_of_not_ge hyn)
      exact ⟨w.vector, w.feasible, hi, hdom.le.trans hq⟩
  · rintro ⟨y, hy, _, hq⟩
    exact ⟨y, hy, hq⟩

theorem sharp_original_decision_iff_image_ball {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k)
    (hsharp : energy H w.vector < a * ((K : ℝ) + 1)) (B : ℝ) :
    (∃ x, InCoset J δ x ∧ originalEnergy H J x ≤ B) ↔
      ∃ y, InImage J δ y ∧ normSq y ≤ (K : ℝ) ∧ energy H y ≤ B := by
  exact (original_decision_iff_image H J δ B).trans
    (sharp_image_decision_iff_ball H a b h ha J δ k K w hsharp B)

theorem sharp_every_image_minimizer_inside {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k)
    (hsharp : energy H w.vector < a * ((K : ℝ) + 1)) (y : ZVec d)
    (hmin : ∀ v, InImage J δ v → energy H y ≤ energy H v) :
    normSq y ≤ (K : ℝ) := by
  by_contra hn
  have hdom := sharp_outside_strict_domination H a b h ha J δ k K w hsharp y
    (lt_of_not_ge hn)
  exact (not_lt_of_ge (hmin w.vector w.feasible)) hdom

theorem integer_square_bounds (z : ℤ) : -(z ^ 2) ≤ z ∧ z ≤ z ^ 2 := by
  by_cases hz : z = 0
  · simp [hz]
  have hcases : z ≤ -1 ∨ 1 ≤ z := by omega
  rcases hcases with hn | hp
  · have hm := mul_nonneg (show 0 ≤ -z by omega) (show 0 ≤ -z - 1 by omega)
    constructor <;> nlinarith [sq_nonneg z]
  · have hm := mul_nonneg (show 0 ≤ z by omega) (show 0 ≤ z - 1 by omega)
    constructor <;> nlinarith [sq_nonneg z]

def integerGrid (d K : ℕ) : Finset (ZVec d) :=
  Fintype.piFinset (fun _ => Finset.Icc (-(K : ℤ)) (K : ℤ))

theorem ball_subset_integerGrid {d : ℕ} (K : ℕ) (y : ZVec d)
    (hy : normSq y ≤ (K : ℝ)) : y ∈ integerGrid d K := by
  rw [integerGrid, Fintype.mem_piFinset]
  intro i
  rw [Finset.mem_Icc]
  have hsq : (y i : ℝ) ^ 2 ≤ normSq y :=
    Finset.single_le_sum (fun j _ => sq_nonneg (y j : ℝ)) (Finset.mem_univ i)
  have hzi : (y i) ^ 2 ≤ (K : ℤ) := by exact_mod_cast (hsq.trans hy)
  obtain ⟨hl, hu⟩ := integer_square_bounds (y i)
  constructor <;> omega

def imageBall {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (K : ℕ) :
    Finset (ZVec d) := by
  classical
  exact (integerGrid d K).filter (fun y => InImage J δ y ∧ normSq y ≤ (K : ℝ))

theorem mem_imageBall {d : ℕ} (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d)
    (K : ℕ) (y : ZVec d) :
    y ∈ imageBall J δ K ↔ InImage J δ y ∧ normSq y ≤ (K : ℝ) := by
  classical
  simp only [imageBall, Finset.mem_filter]
  constructor
  · exact fun h => h.2
  · intro h
    exact ⟨ball_subset_integerGrid K y h.2, h⟩

/-- The bounded image really is a finite set, and a finite argmin is GLOBAL.
The global optimizer is concluded from certificates, not assumed. -/
theorem image_global_minimizer {d : ℕ} (H : Mat d) (a b : ℝ)
    (h : SpectralCertificate H a b) (ha : 0 < a) (hb : 0 ≤ b)
    (J : ZVec d →ₗ[ℤ] ZVec d) (δ : ZVec d) (k K : ℕ)
    (w : BinaryWitness J δ k) (hcut : b * (k : ℝ) ≤ a * (K : ℝ)) :
    ∃ y, InImage J δ y ∧ normSq y ≤ (K : ℝ) ∧
      ∀ v, InImage J δ v → energy H y ≤ energy H v := by
  classical
  have hne : (imageBall J δ K).Nonempty := by
    exact ⟨w.vector, (mem_imageBall J δ K w.vector).mpr
      ⟨w.feasible, witness_inside_radius H a b h ha hb J δ k K w hcut⟩⟩
  obtain ⟨y, hy, hmin⟩ := Finset.exists_min_image (imageBall J δ K) (energy H) hne
  obtain ⟨hyI, hyN⟩ := (mem_imageBall J δ K y).mp hy
  refine ⟨y, hyI, hyN, ?_⟩
  intro v hv
  obtain ⟨u, huI, huN, huq⟩ := (image_decision_iff_ball H a b h ha hb J δ k K w hcut
    (energy H v)).mp ⟨v, hv, le_rfl⟩
  exact (hmin u ((mem_imageBall J δ K u).mpr ⟨huI, huN⟩)).trans huq

end
end Rumor.RamifiedShell
