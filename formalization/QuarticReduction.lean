import ScalarTransport
import Mathlib.Tactic.NormNum

/-!
An explicit exact-SVP algorithm for every positive integral form
G(c,a)=c I+a(T+T^t), T^4=-I, in the coefficient basis of Z[zeta_8].
The reduction multiplies by 1+sqrt(2) or its inverse and terminates at a
diagonally dominant form. These are exact coordinate identities, not an
algorithm for arbitrary degree, nonfree ideals, or higher module rank.
-/

namespace Rumor.QuarticReduction

@[ext] structure Vec where
  x0 : ℤ
  x1 : ℤ
  x2 : ℤ
  x3 : ℤ
  deriving DecidableEq

def zero : Vec := ⟨0, 0, 0, 0⟩
def one : Vec := ⟨1, 0, 0, 0⟩
def norm (v : Vec) : ℤ := v.x0 ^ 2 + v.x1 ^ 2 + v.x2 ^ 2 + v.x3 ^ 2
def correlation (v : Vec) : ℤ :=
  v.x0 * v.x1 + v.x1 * v.x2 + v.x2 * v.x3 - v.x3 * v.x0
def energy (c a : ℤ) (v : Vec) : ℤ := c * norm v + 2 * a * correlation v
def Valid (c a : ℤ) : Prop := 0 < c ∧ 2 * a ^ 2 < c ^ 2
def Reduced (c a : ℤ) : Prop := 2 * |a| ≤ c
instance (c a : ℤ) : Decidable (Reduced c a) :=
  inferInstanceAs (Decidable (2 * |a| ≤ c))
def IsShortest (c a : ℤ) (v : Vec) : Prop :=
  Rumor.ScalarTransport.IsShortest zero (energy c a) v

def budget (c a : ℤ) : ℕ := if Reduced c a then 1 else c.toNat.log2 + 2

def plusShift (v : Vec) : Vec :=
  ⟨v.x0 - v.x3, v.x1 + v.x0, v.x2 + v.x1, v.x3 + v.x2⟩
def minusShift (v : Vec) : Vec :=
  ⟨v.x0 + v.x3, v.x1 - v.x0, v.x2 - v.x1, v.x3 - v.x2⟩

theorem norm_nonneg (v : Vec) : 0 ≤ norm v := by
  unfold norm
  nlinarith [sq_nonneg v.x0, sq_nonneg v.x1, sq_nonneg v.x2, sq_nonneg v.x3]

theorem norm_ge_one {v : Vec} (hv : v ≠ zero) : 1 ≤ norm v := by
  have hpos : 0 < norm v := by
    by_contra! h
    have h0 : v.x0 = 0 := by
      unfold norm at h
      nlinarith [sq_nonneg v.x1, sq_nonneg v.x2, sq_nonneg v.x3]
    have h1 : v.x1 = 0 := by
      unfold norm at h
      nlinarith [sq_nonneg v.x0, sq_nonneg v.x2, sq_nonneg v.x3]
    have h2 : v.x2 = 0 := by
      unfold norm at h
      nlinarith [sq_nonneg v.x0, sq_nonneg v.x1, sq_nonneg v.x3]
    have h3 : v.x3 = 0 := by
      unfold norm at h
      nlinarith [sq_nonneg v.x0, sq_nonneg v.x1, sq_nonneg v.x2]
    exact hv (Vec.ext h0 h1 h2 h3)
  omega

theorem plusShift_nonzero {v : Vec} (hv : v ≠ zero) : plusShift v ≠ zero := by
  intro h
  have h0 := congrArg Vec.x0 h
  have h1 := congrArg Vec.x1 h
  have h2 := congrArg Vec.x2 h
  have h3 := congrArg Vec.x3 h
  simp only [plusShift, zero] at h0 h1 h2 h3
  apply hv
  ext <;> dsimp [zero] <;> omega

theorem minusShift_nonzero {v : Vec} (hv : v ≠ zero) : minusShift v ≠ zero := by
  intro h
  have h0 := congrArg Vec.x0 h
  have h1 := congrArg Vec.x1 h
  have h2 := congrArg Vec.x2 h
  have h3 := congrArg Vec.x3 h
  simp only [minusShift, zero] at h0 h1 h2 h3
  apply hv
  ext <;> dsimp [zero] <;> omega

theorem norm_plusShift (v : Vec) :
    norm (plusShift v) = 2 * (norm v + correlation v) := by
  dsimp [norm, plusShift, correlation]
  ring

theorem norm_minusShift (v : Vec) :
    norm (minusShift v) = 2 * (norm v - correlation v) := by
  dsimp [norm, minusShift, correlation]
  ring

theorem correlation_bounds {v : Vec} (hv : v ≠ zero) :
    1 ≤ norm v + correlation v ∧ 1 ≤ norm v - correlation v := by
  have hp := norm_ge_one (plusShift_nonzero hv)
  have hm := norm_ge_one (minusShift_nonzero hv)
  rw [norm_plusShift] at hp
  rw [norm_minusShift] at hm
  omega

theorem reduced_lower_bound (c a : ℤ) (hr : Reduced c a) {v : Vec} (hv : v ≠ zero) :
    c ≤ energy c a v := by
  have hn := norm_ge_one hv
  obtain ⟨hp, hm⟩ := correlation_bounds hv
  unfold Reduced at hr
  unfold energy
  by_cases ha : 0 ≤ a
  · rw [abs_of_nonneg ha] at hr
    have h1 := mul_le_mul_of_nonneg_left hn (show 0 ≤ c - 2 * a by omega)
    have h2 := mul_le_mul_of_nonneg_left hp (show 0 ≤ 2 * a by omega)
    nlinarith
  · rw [abs_of_neg (by omega : a < 0)] at hr
    have h1 := mul_le_mul_of_nonneg_left hn (show 0 ≤ c + 2 * a by omega)
    have h2 := mul_le_mul_of_nonneg_left hm (show 0 ≤ -2 * a by omega)
    nlinarith

theorem reduced_shortest (c a : ℤ) (hr : Reduced c a) : IsShortest c a one := by
  refine ⟨by decide, ?_⟩
  intro v hv
  have h := reduced_lower_bound c a hr hv
  simpa [energy, one, norm, correlation] using h

/-- Multiplication by 1+sqrt(2), with sqrt(2)=X-X^3. -/
def unitPlus (v : Vec) : Vec :=
  ⟨v.x0 + v.x1 - v.x3, v.x0 + v.x1 + v.x2,
   v.x1 + v.x2 + v.x3, -v.x0 + v.x2 + v.x3⟩

/-- Multiplication by sqrt(2)-1, the inverse of 1+sqrt(2). -/
def unitMinus (v : Vec) : Vec :=
  ⟨-v.x0 + v.x1 - v.x3, v.x0 - v.x1 + v.x2,
   v.x1 - v.x2 + v.x3, -v.x0 + v.x2 - v.x3⟩

theorem unitPlus_minus (v : Vec) : unitPlus (unitMinus v) = v := by
  ext <;> dsimp [unitPlus, unitMinus] <;> ring

theorem unitMinus_plus (v : Vec) : unitMinus (unitPlus v) = v := by
  ext <;> dsimp [unitPlus, unitMinus] <;> ring

def plusEquiv : Vec ≃ Vec where
  toFun := unitPlus
  invFun := unitMinus
  left_inv := unitMinus_plus
  right_inv := unitPlus_minus

def minusEquiv : Vec ≃ Vec := plusEquiv.symm

theorem unitPlus_energy (c a : ℤ) (v : Vec) :
    energy c a (unitPlus v) = energy (3 * c + 4 * a) (2 * c + 3 * a) v := by
  dsimp [energy, norm, correlation, unitPlus]
  ring

theorem unitMinus_energy (c a : ℤ) (v : Vec) :
    energy c a (unitMinus v) = energy (3 * c - 4 * a) (-2 * c + 3 * a) v := by
  dsimp [energy, norm, correlation, unitMinus]
  ring

theorem minus_transport (c a : ℤ) (v : Vec) :
    IsShortest (3 * c - 4 * a) (-2 * c + 3 * a) v ↔
      IsShortest c a (unitMinus v) :=
  Rumor.ScalarTransport.shortest_transport minusEquiv zero zero rfl
    (energy (3 * c - 4 * a) (-2 * c + 3 * a)) (energy c a)
    (unitMinus_energy c a) v

theorem plus_transport (c a : ℤ) (v : Vec) :
    IsShortest (3 * c + 4 * a) (2 * c + 3 * a) v ↔
      IsShortest c a (unitPlus v) :=
  Rumor.ScalarTransport.shortest_transport plusEquiv zero zero rfl
    (energy (3 * c + 4 * a) (2 * c + 3 * a)) (energy c a)
    (unitPlus_energy c a) v

theorem positive_step (c a : ℤ) (hv : Valid c a) (ha : 0 ≤ a) (hn : ¬ Reduced c a) :
    Valid (3 * c - 4 * a) (-2 * c + 3 * a) ∧ 3 * c - 4 * a < c := by
  obtain ⟨hc, hd⟩ := hv
  have hn' : c < 2 * a := by simpa [Reduced, abs_of_nonneg ha] using hn
  have hc' : 0 < 3 * c - 4 * a := by
    by_contra! h
    have hmul := mul_nonneg (show 0 ≤ 4 * a - 3 * c by omega)
      (show 0 ≤ 4 * a + 3 * c by omega)
    nlinarith
  refine ⟨⟨hc', ?_⟩, by omega⟩
  nlinarith

theorem negative_step (c a : ℤ) (hv : Valid c a) (ha : a < 0) (hn : ¬ Reduced c a) :
    Valid (3 * c + 4 * a) (2 * c + 3 * a) ∧ 3 * c + 4 * a < c := by
  have hv' : Valid c (-a) := by simpa only [Valid, neg_sq] using hv
  have hn' : ¬ Reduced c (-a) := by simpa only [Reduced, abs_neg] using hn
  obtain ⟨⟨hc, hd⟩, hlt⟩ := positive_step c (-a) hv' (by omega) hn'
  refine ⟨⟨by linarith, ?_⟩, by linarith⟩
  nlinarith

/-- The fuel bound is a termination certificate. Actual nonterminal reductions
contract geometrically, as recorded separately below. -/
def solve : ℕ → ℤ → ℤ → Vec
  | 0, _, _ => one
  | fuel + 1, c, a =>
      if Reduced c a then one
      else if 0 ≤ a then unitMinus (solve fuel (3 * c - 4 * a) (-2 * c + 3 * a))
      else unitPlus (solve fuel (3 * c + 4 * a) (2 * c + 3 * a))

theorem solve_correct (fuel : ℕ) : ∀ c a, Valid c a → c.toNat ≤ fuel →
    IsShortest c a (solve fuel c a) := by
  induction fuel with
  | zero =>
    intro c a hv hf
    have hc := hv.1
    omega
  | succ fuel ih =>
    intro c a hv hf
    by_cases hr : Reduced c a
    · simpa only [solve, ite_eq_left hr] using reduced_shortest c a hr
    · by_cases ha : 0 ≤ a
      · obtain ⟨hv', hlt⟩ := positive_step c a hv ha hr
        have hf' : (3 * c - 4 * a).toNat ≤ fuel := by have := hv'.1; have := hv.1; omega
        have hs := (minus_transport c a _).mp (ih _ _ hv' hf')
        simpa only [solve, ite_eq_right hr, ite_eq_left ha] using hs
      · obtain ⟨hv', hlt⟩ := negative_step c a hv (by omega) hr
        have hf' : (3 * c + 4 * a).toNat ≤ fuel := by have := hv'.1; have := hv.1; omega
        have hs := (plus_transport c a _).mp (ih _ _ hv' hf')
        simpa only [solve, ite_eq_right hr, ite_eq_right ha] using hs

/-- If a positive-sign reduction does not finish, c contracts by a factor >5. -/
theorem positive_step_contracts (c a : ℤ) (ha : 0 ≤ a) (hn : ¬ Reduced c a)
    (hnext : ¬ Reduced (3 * c - 4 * a) (-2 * c + 3 * a)) :
    5 * (3 * c - 4 * a) < c := by
  have hn' : c < 2 * a := by simpa [Reduced, abs_of_nonneg ha] using hn
  unfold Reduced at hnext
  by_cases hb : 0 ≤ -2 * c + 3 * a
  · rw [abs_of_nonneg hb] at hnext
    omega
  · rw [abs_of_neg (by omega : -2 * c + 3 * a < 0)] at hnext
    omega

theorem negative_step_contracts (c a : ℤ) (ha : a < 0) (hn : ¬ Reduced c a)
    (hnext : ¬ Reduced (3 * c + 4 * a) (2 * c + 3 * a)) :
    5 * (3 * c + 4 * a) < c := by
  have hn' : ¬ Reduced c (-a) := by simpa only [Reduced, abs_neg] using hn
  have hnxt : ¬ Reduced (3 * c - 4 * (-a)) (-2 * c + 3 * (-a)) := by
    have he : -2 * c + 3 * (-a) = -(2 * c + 3 * a) := by ring
    have hc : 3 * c - 4 * (-a) = 3 * c + 4 * a := by ring
    unfold Reduced
    rw [he, hc, abs_neg]
    exact hnext
  have h := positive_step_contracts c (-a) (by omega) hn' hnxt
  linarith

theorem half_log_drop (c d : ℤ) (hc : 0 < c) (hd : 0 < d) (h : 2 * d ≤ c) :
    d.toNat.log2 + 1 ≤ c.toNat.log2 := by
  have hd0 : d.toNat ≠ 0 := by omega
  have hc0 : c.toNat ≠ 0 := by omega
  have hmul0 : 2 * d.toNat ≠ 0 := by omega
  have hle : 2 * d.toNat ≤ c.toNat := by omega
  have hlog := (Nat.le_log2 hc0).mpr ((Nat.log2_self_le hmul0).trans hle)
  rwa [Nat.log2_two_mul hd0] at hlog

theorem budget_decreases (c a d b : ℤ) (hc : 0 < c) (hd : 0 < d)
    (hn : ¬ Reduced c a) (hcontract : ¬ Reduced d b → 5 * d < c) :
    budget d b < budget c a := by
  by_cases hr : Reduced d b
  · simp only [budget, ite_eq_left hr, ite_eq_right hn]
    omega
  · have h := hcontract hr
    have hlog := half_log_drop c d hc hd (by omega)
    simp only [budget, ite_eq_right hr, ite_eq_right hn]
    omega

theorem solve_correct_binary (fuel : ℕ) : ∀ c a, Valid c a → budget c a ≤ fuel →
    IsShortest c a (solve fuel c a) := by
  induction fuel with
  | zero =>
    intro c a _ hf
    unfold budget at hf
    split_ifs at hf <;> omega
  | succ fuel ih =>
    intro c a hv hf
    by_cases hr : Reduced c a
    · simpa only [solve, ite_eq_left hr] using reduced_shortest c a hr
    · by_cases ha : 0 ≤ a
      · obtain ⟨hv', _⟩ := positive_step c a hv ha hr
        have hb := budget_decreases c a (3 * c - 4 * a) (-2 * c + 3 * a)
          hv.1 hv'.1 hr (positive_step_contracts c a ha hr)
        have hs := (minus_transport c a _).mp (ih _ _ hv' (by omega))
        simpa only [solve, ite_eq_right hr, ite_eq_left ha] using hs
      · obtain ⟨hv', _⟩ := negative_step c a hv (by omega) hr
        have hb := budget_decreases c a (3 * c + 4 * a) (2 * c + 3 * a)
          hv.1 hv'.1 hr (negative_step_contracts c a (by omega) hr)
        have hs := (plus_transport c a _).mp (ih _ _ hv' (by omega))
        simpa only [solve, ite_eq_right hr, ite_eq_right ha] using hs

def exactSVP (c a : ℤ) : Vec := solve (budget c a) c a

theorem exactSVP_correct (c a : ℤ) (hv : Valid c a) : IsShortest c a (exactSVP c a) :=
  solve_correct_binary (budget c a) c a hv (by rfl)

theorem iteration_budget (c a : ℤ) : budget c a ≤ c.toNat.log2 + 2 := by
  unfold budget
  split_ifs <;> omega

end Rumor.QuarticReduction
