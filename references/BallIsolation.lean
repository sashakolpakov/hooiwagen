import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.MeasureTheory.Measure.Real
import Mathlib.Data.Finset.Max
import Mathlib.Algebra.Order.Ring.Pow
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Abel

/-!
Uniform-ball isolation of separated points on a sphere. This proves the
geometric probability bound with Haar measure, not a Gaussian moment
algorithm, a quantum sampler, or the full lattice/number-field reduction.
Checked separately with the pinned complete Lean 4.34.1 setup.
-/

open Set Metric MeasureTheory MeasureTheory.Measure
open scoped InnerProductSpace ENNReal

namespace Rumor.BallIsolation

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

def cell (S : Finset E) (v : E) : Set E :=
  closedBall 0 1 ∩ {g | ∀ w ∈ S, 0 ≤ ⟪g, v - w⟫_ℝ}

def shiftedCell (S : Finset E) (v : E) (R ε : ℝ) : Set E :=
  (fun g => g - (ε / R) • v) ⁻¹' cell S v

def goodSet (S : Finset E) (γ : ℝ) : Set E :=
  {g | ∃ v ∈ S, ∀ w ∈ S, w ≠ v → γ ≤ ⟪g, v - w⟫_ℝ}

theorem cell_isClosed (S : Finset E) (v : E) : IsClosed (cell S v) := by
  have h : {g | ∀ w ∈ S, 0 ≤ ⟪g, v - w⟫_ℝ} =
      ⋂ w ∈ S, {g | 0 ≤ ⟪g, v - w⟫_ℝ} := by ext; simp
  rw [cell, h]
  exact isClosed_closedBall.inter (isClosed_biInter (fun _ _ =>
    isClosed_le continuous_const (by fun_prop)))

theorem shiftedCell_isClosed (S : Finset E) (v : E) (R ε : ℝ) :
    IsClosed (shiftedCell S v R ε) :=
  (cell_isClosed S v).preimage (by fun_prop)

theorem goodSet_isClosed (S : Finset E) (γ : ℝ) : IsClosed (goodSet S γ) := by
  have h : goodSet S γ = ⋃ v ∈ S,
      ⋂ w ∈ S, ⋂ (_ : w ≠ v), {g | γ ≤ ⟪g, v - w⟫_ℝ} := by
    ext; simp [goodSet]
  rw [h]
  exact isClosed_biUnion_finset (fun _ _ => isClosed_biInter (fun _ _ =>
    isClosed_iInter (fun _ => isClosed_le continuous_const (by fun_prop))))

theorem cells_cover (S : Finset E) (hS : S.Nonempty) :
    (⋃ v : S, cell S v) = closedBall (0 : E) 1 := by
  classical
  ext g
  constructor
  · intro hu
    obtain ⟨_, hg⟩ := mem_iUnion.mp hu
    exact hg.1
  · intro hg
    obtain ⟨v, hv, hmax⟩ := S.exists_max_image (fun v => ⟪g, v⟫_ℝ) hS
    refine mem_iUnion.mpr ⟨⟨v, hv⟩, hg, ?_⟩
    intro w hw
    rw [inner_sub_right]
    linarith [hmax w hw]

theorem sphere_inner_difference (v w : E) (heq : ‖v‖ = ‖w‖) :
    ⟪v, v - w⟫_ℝ = ‖v - w‖ ^ 2 / 2 := by
  rw [inner_sub_right, real_inner_self_eq_norm_sq]
  have h := norm_sub_sq_real v w
  rw [heq] at *
  linarith

theorem shifted_margin (S : Finset E) {v w g : E} {R ε b : ℝ}
    (hR : 0 < R) (hε : 0 ≤ ε) (heq : ‖v‖ = ‖w‖)
    (hsep : b ≤ ‖v - w‖ ^ 2) (hw : w ∈ S)
    (hg : g ∈ shiftedCell S v R ε) : ε * b / (2 * R) ≤ ⟪g, v - w⟫_ℝ := by
  have hold := hg.2 w hw
  have hrewrite : g = (g - (ε / R) • v) + (ε / R) • v := by abel
  rw [hrewrite, inner_add_left, real_inner_smul_left, sphere_inner_difference v w heq]
  have hc : 0 ≤ ε / (2 * R) := by positivity
  have hm := mul_le_mul_of_nonneg_left hsep hc
  have hi : ε / R * (‖v - w‖ ^ 2 / 2) = ε / (2 * R) * ‖v - w‖ ^ 2 := by ring
  rw [hi]
  have hi' : ε * b / (2 * R) = ε / (2 * R) * b := by ring
  rw [hi']
  linarith

theorem shiftedCell_subset_ball (S : Finset E) {v : E} {R ε : ℝ}
    (hR : 0 < R) (hε : 0 ≤ ε) (hv : ‖v‖ = R) :
    shiftedCell S v R ε ⊆ closedBall 0 (1 + ε) := by
  intro g hg
  have hold : ‖g - (ε / R) • v‖ ≤ 1 := by simpa using hg.1
  have hn : ‖(ε / R) • v‖ = ε := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (div_nonneg hε (le_of_lt hR)), hv]
    field_simp
  have ht := norm_add_le (g - (ε / R) • v) ((ε / R) • v)
  simp only [sub_add_cancel, hn] at ht
  have hg : ‖g‖ ≤ 1 + ε := by linarith
  simpa using hg

theorem shifted_cells_disjoint (S : Finset E) {R ε b : ℝ}
    (hR : 0 < R) (hε : 0 < ε) (hb : 0 < b)
    (hnorm : ∀ v ∈ S, ‖v‖ = R)
    (hsep : ∀ v ∈ S, ∀ w ∈ S, v ≠ w → b ≤ ‖v - w‖ ^ 2) :
    Pairwise (fun v w : S => Disjoint (shiftedCell S v R ε) (shiftedCell S w R ε)) := by
  intro v w hvw
  apply Set.disjoint_left.mpr
  intro g hgv hgw
  have hne : (v : E) ≠ w := fun h => hvw (Subtype.ext h)
  have hm₁ := shifted_margin S hR hε.le ((hnorm v v.2).trans (hnorm w w.2).symm)
    (hsep v v.2 w w.2 hne) w.2 hgv
  have hm₂ := shifted_margin S hR hε.le ((hnorm w w.2).trans (hnorm v v.2).symm)
    (hsep w w.2 v v.2 hne.symm) v.2 hgw
  rw [inner_sub_right] at hm₁ hm₂
  have hp : 0 < ε * b / (2 * R) := by positivity
  linarith

theorem shifted_cells_good (S : Finset E) {R ε b : ℝ}
    (hR : 0 < R) (hε : 0 ≤ ε) (hnorm : ∀ v ∈ S, ‖v‖ = R)
    (hsep : ∀ v ∈ S, ∀ w ∈ S, v ≠ w → b ≤ ‖v - w‖ ^ 2) :
    (⋃ v : S, shiftedCell S v R ε) ⊆
      goodSet S (ε * b / (2 * R)) ∩ closedBall 0 (1 + ε) := by
  intro g hu
  obtain ⟨v, hg⟩ := mem_iUnion.mp hu
  refine ⟨⟨v, v.2, ?_⟩, shiftedCell_subset_ball S hR hε (hnorm v v.2) hg⟩
  intro w hw hne
  exact shifted_margin S hR hε ((hnorm v v.2).trans (hnorm w hw).symm)
    (hsep v v.2 w hw hne.symm) hw hg

section Measure

variable [MeasurableSpace E] [BorelSpace E] [FiniteDimensional ℝ E]
variable (μ : Measure E) [MeasureTheory.Measure.IsAddHaarMeasure μ]

omit [FiniteDimensional ℝ E] in
theorem shiftedCell_measure (S : Finset E) (v : E) (R ε : ℝ) :
    μ.real (shiftedCell S v R ε) = μ.real (cell S v) := by
  simp only [shiftedCell, measureReal_def, sub_eq_add_neg, measure_preimage_add_right]

theorem good_volume_lower (S : Finset E) (hS : S.Nonempty) {R ε b : ℝ}
    (hR : 0 < R) (hε : 0 < ε) (hb : 0 < b)
    (hnorm : ∀ v ∈ S, ‖v‖ = R)
    (hsep : ∀ v ∈ S, ∀ w ∈ S, v ≠ w → b ≤ ‖v - w‖ ^ 2) :
    μ.real (closedBall (0 : E) 1) ≤
      μ.real (goodSet S (ε * b / (2 * R)) ∩ closedBall 0 (1 + ε)) := by
  classical
  have hcover := measureReal_iUnion_fintype_le (μ := μ) (fun v : S => cell S v)
  rw [cells_cover S hS] at hcover
  have hfinite (v : S) : μ (shiftedCell S v R ε) ≠ ∞ := by
    exact ne_of_lt ((measure_mono (shiftedCell_subset_ball S hR hε.le (hnorm v v.2))).trans_lt
      measure_closedBall_lt_top)
  have hmass := measureReal_iUnion_fintype (μ := μ)
    (shifted_cells_disjoint S hR hε hb hnorm hsep)
    (fun v => (shiftedCell_isClosed S v R ε).measurableSet) hfinite
  have hgoodfinite : μ (goodSet S (ε * b / (2 * R)) ∩ closedBall 0 (1 + ε)) ≠ ∞ :=
    ne_of_lt ((measure_mono inter_subset_right).trans_lt measure_closedBall_lt_top)
  calc
    _ ≤ ∑ v : S, μ.real (cell S v) := hcover
    _ = ∑ v : S, μ.real (shiftedCell S v R ε) := by
      exact Finset.sum_congr rfl (fun v _ => (shiftedCell_measure μ S v R ε).symm)
    _ = μ.real (⋃ v : S, shiftedCell S v R ε) := hmass.symm
    _ ≤ _ := measureReal_mono (shifted_cells_good S hR hε.le hnorm hsep) hgoodfinite

theorem radius_power_bound (d : ℕ) {ε : ℝ} (hε : 0 ≤ ε)
    (hsmall : (d : ℝ) * ε ≤ 1 / 4) : (3 / 4 : ℝ) * (1 + ε) ^ d ≤ 1 := by
  let u := ε / (1 + ε)
  have hden : 0 < 1 + ε := by linarith
  have hu : 0 ≤ u := div_nonneg hε hden.le
  have hu1 : u ≤ 1 := (div_le_one₀ hden).mpr (by linarith)
  have hue : u ≤ ε := div_le_self hε (by linarith)
  have hn : (0 : ℝ) ≤ d := Nat.cast_nonneg d
  have hdu := mul_le_mul_of_nonneg_left hue hn
  have hb := one_add_mul_le_pow (show (-2 : ℝ) ≤ -u by linarith) d
  have hi : 1 + -u = 1 / (1 + ε) := by dsimp [u]; field_simp; ring
  rw [hi, one_div_pow] at hb
  have hp : 0 < (1 + ε) ^ d := pow_pos hden d
  apply (le_div_iff₀ hp).mp
  linarith

theorem good_volume_fraction (S : Finset E) (hS : S.Nonempty) {R ε b : ℝ}
    (hR : 0 < R) (hε : 0 < ε) (hb : 0 < b)
    (hnorm : ∀ v ∈ S, ‖v‖ = R)
    (hsep : ∀ v ∈ S, ∀ w ∈ S, v ≠ w → b ≤ ‖v - w‖ ^ 2)
    (hsmall : (Module.finrank ℝ E : ℝ) * ε ≤ 1 / 4) :
    (3 / 4 : ℝ) * μ.real (closedBall (0 : E) (1 + ε)) ≤
      μ.real (goodSet S (ε * b / (2 * R)) ∩ closedBall 0 (1 + ε)) := by
  have hpow := radius_power_bound (Module.finrank ℝ E) hε.le hsmall
  have hnonneg : 0 ≤ μ.real (closedBall (0 : E) 1) := measureReal_nonneg
  have hmul := mul_le_mul_of_nonneg_right hpow hnonneg
  have hvolume := μ.addHaar_real_closedBall' (0 : E) (show 0 ≤ 1 + ε by linarith)
  calc
    _ = ((3 / 4 : ℝ) * (1 + ε) ^ Module.finrank ℝ E) *
        μ.real (closedBall (0 : E) 1) := by rw [hvolume]; ring
    _ ≤ μ.real (closedBall (0 : E) 1) := by simpa using hmul
    _ ≤ _ := good_volume_lower μ S hS hR hε hb hnorm hsep

end Measure

end Rumor.BallIsolation

#print axioms Rumor.BallIsolation.cell_isClosed
#print axioms Rumor.BallIsolation.shiftedCell_isClosed
#print axioms Rumor.BallIsolation.goodSet_isClosed
#print axioms Rumor.BallIsolation.cells_cover
#print axioms Rumor.BallIsolation.sphere_inner_difference
#print axioms Rumor.BallIsolation.shifted_margin
#print axioms Rumor.BallIsolation.shiftedCell_subset_ball
#print axioms Rumor.BallIsolation.shifted_cells_disjoint
#print axioms Rumor.BallIsolation.shifted_cells_good
#print axioms Rumor.BallIsolation.shiftedCell_measure
#print axioms Rumor.BallIsolation.good_volume_lower
#print axioms Rumor.BallIsolation.radius_power_bound
#print axioms Rumor.BallIsolation.good_volume_fraction
