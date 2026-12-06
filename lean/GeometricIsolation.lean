import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Deterministic algebra for GEOMETRIC_ISOLATION.md. The Gaussian measure
estimate, infinite packing/tail argument and number-field decoder
instantiation remain mathematical prose. No moment oracle is assumed
implemented by these statements.
-/

namespace Rumor.GeometricIsolation

variable {F : Type*} [Field F]
variable {d : ℕ}

def dot (v w : Fin d → F) : F := ∑ i, v i * w i
def normSq (v : Fin d → F) : F := ∑ i, v i ^ 2

theorem dot_add_left (u v w : Fin d → F) : dot (u + v) w = dot u w + dot v w := by
  simp [dot, add_mul, Finset.sum_add_distrib]

theorem dot_scale_left (a : F) (v w : Fin d → F) :
    dot (fun i => a * v i) w = a * dot v w := by
  simp [dot, mul_assoc, Finset.mul_sum]

theorem dot_sub_right (v w u : Fin d → F) : dot v (w - u) = dot v w - dot v u := by
  simp [dot, mul_sub, Finset.sum_sub_distrib]

theorem dot_self (v : Fin d → F) : dot v v = normSq v := by
  simp [dot, normSq, pow_two]

theorem normSq_sub (v w : Fin d → F) :
    normSq (v - w) = normSq v + normSq w - 2 * dot v w := by
  unfold normSq dot
  rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl (fun _ _ => by simp only [Pi.sub_apply]; ring)

theorem normSq_sub_comm (v w : Fin d → F) : normSq (v - w) = normSq (w - v) := by
  unfold normSq
  exact Finset.sum_congr rfl (fun _ _ => by simp only [Pi.sub_apply]; ring)

theorem normSq_add_scale (g v : Fin d → F) (c : F) :
    normSq (g + (fun i => c * v i)) =
      normSq g + 2 * c * dot g v + c ^ 2 * normSq v := by
  unfold normSq dot
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib,
    ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl (fun _ _ => by simp only [Pi.add_apply]; ring)

theorem gaussian_translation_exponent [CharZero F] (g v : Fin d → F) (ε R : F)
    (hR : R ≠ 0) (hv : normSq v = R ^ 2) :
    -normSq (g + (fun i => (ε / R) * v i)) / 2 + normSq g / 2 =
      -(ε / R) * dot g v - ε ^ 2 / 2 := by
  rw [normSq_add_scale, hv]
  field_simp [hR]
  ring

variable [LinearOrder F] [IsStrictOrderedRing F]

/-- Equal-radius points turn translation toward the winner into a distance margin. -/
theorem equal_radius_inner (v w : Fin d → F) (heq : normSq v = normSq w) :
    dot v (v - w) = normSq (v - w) / 2 := by
  rw [dot_sub_right, dot_self]
  have h := normSq_sub v w
  linarith

theorem translated_winner_margin (g v w : Fin d → F) (R ε B : F)
    (hR : 0 < R) (hε : 0 ≤ ε) (heq : normSq v = normSq w)
    (hwinner : 0 ≤ dot g (v - w)) (hsep : B ≤ normSq (v - w)) :
    ε * B / (2 * R) ≤ dot (g + (fun i => (ε / R) * v i)) (v - w) := by
  rw [dot_add_left, dot_scale_left, equal_radius_inner v w heq]
  have hcoef : 0 ≤ ε / (2 * R) := div_nonneg hε (by positivity)
  have hmul := mul_le_mul_of_nonneg_left hsep hcoef
  have hid : (ε / R) * (normSq (v - w) / 2) =
      (ε / (2 * R)) * normSq (v - w) := by ring
  rw [hid]
  have hid' : ε * B / (2 * R) = (ε / (2 * R)) * B := by ring
  rw [hid']
  linarith

/-- Distinct separated winning cells have disjoint images under their translations. -/
theorem translated_cells_disjoint (g h v w : Fin d → F) (R ε B : F)
    (hR : 0 < R) (hε : 0 < ε) (hB : 0 < B)
    (heq : normSq v = normSq w) (hsep : B ≤ normSq (v - w))
    (hgv : 0 ≤ dot g (v - w)) (hhw : 0 ≤ dot h (w - v))
    (himage : g + (fun i => (ε / R) * v i) =
      h + (fun i => (ε / R) * w i)) : False := by
  have hsep' : B ≤ normSq (w - v) := by rw [← normSq_sub_comm]; exact hsep
  have h₁ := translated_winner_margin g v w R ε B hR (le_of_lt hε) heq hgv hsep
  have h₂ := translated_winner_margin h w v R ε B hR (le_of_lt hε) heq.symm hhw hsep'
  rw [← himage] at h₂
  rw [dot_sub_right] at h₁ h₂
  have hp : 0 < ε * B / (2 * R) :=
    div_pos (mul_pos hε hB) (mul_pos (by norm_num) hR)
  linarith

/-- A displacement much smaller than 1/sqrt(B) preserves an integral gap two. -/
theorem radial_gap_stable (u v s h : F) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hs : 1 ≤ s) (hvs : v ≤ s) (hh : 0 ≤ h)
    (hsmall : 16 * s * h ≤ 1) (hgap : v ^ 2 + 2 ≤ u ^ 2) :
    (u ^ 2 - v ^ 2) / 2 ≤ u ^ 2 - v ^ 2 - 2 * h * (u + v) := by
  have hh16 : h ≤ 1 / 16 := by
    have hn := mul_nonneg (sub_nonneg.mpr hs) hh
    nlinarith
  have huv : 4 * h ≤ u - v := by
    by_contra! hn
    have hub : u + v ≤ 2 * s + 1 / 4 := by linarith
    have hp := mul_nonneg (show 0 ≤ 4 * h - (u - v) by linarith) (add_nonneg hu hv)
    have hq := mul_nonneg (sub_nonneg.mpr hub) hh
    nlinarith
  have hp := mul_nonneg (sub_nonneg.mpr huv) (add_nonneg hu hv)
  nlinarith

theorem no_promotion (u v s h cross : F) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hs : 1 ≤ s) (hvs : v ≤ s) (hh : 0 ≤ h)
    (hsmall : 16 * s * h ≤ 1) (hgap : v ^ 2 + 2 ≤ u ^ 2)
    (hcross : cross ≤ h * (u + v)) : 1 ≤ u ^ 2 - v ^ 2 - 2 * cross := by
  have hstable := radial_gap_stable u v s h hu hv hs hvs hh hsmall hgap
  linarith

/-- The two moment-error contributions fit strictly within the proposed decoder radius. -/
theorem recovery_error_window (a b e R : F) (hR : 0 < R)
    (ha : a ≤ R / 256) (hb : b ≤ R / 256) (he : e ≤ a + b) :
    e ≤ R / 128 ∧ e < R / 64 := by
  constructor <;> linarith

end Rumor.GeometricIsolation
