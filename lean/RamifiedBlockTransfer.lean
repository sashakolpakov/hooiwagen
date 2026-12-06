import Mathlib.Algebra.Polynomial.Inductions
import Mathlib.Algebra.CharP.Two
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fin.Tuple.Basic
import Mathlib.Algebra.Order.Archimedean.Real.Basic

/-!
Exact binary Plotkin transfer for repeated-root polynomial codes.

At block length `m = 2^s`, characteristic two gives
`(X + 1)^m = X^m + 1`. The lower half of the divisibility hierarchy
therefore transfers to `a + b`. Above the midpoint, the actual block
degree bounds force `a = b`, and the residual divisibility condition
is on `b` at the smaller exponent. These are polynomial statements,
not an assumed dynamic-programming recurrence.

The final coefficient and Hamming-weight lemmas record the exact
cross-block transfer. A separate finite-block energy theorem proves
scalar collapse from a singleton lower bound and `c ≤ 2p`, and lifts
an actual attaining witness to a global minimizer. The number-field
ideal inclusion and quarter-turn constructor are not asserted here.
No complete decoding algorithm or runtime is asserted in this file.
-/

namespace Rumor.RamifiedBlockTransfer

open Polynomial

section CharacteristicTwo

variable {A : Type*} [CommRing A] [CharP A 2]

/-- The ramified power identity at every dyadic block size. -/
theorem dyadic_ramified_power (s : ℕ) :
    (X + 1 : A[X]) ^ (2 ^ s) = X ^ (2 ^ s) + 1 := by
  induction s with
  | zero => simp
  | succ s ih =>
      calc
        (X + 1 : A[X]) ^ (2 ^ (s + 1)) = ((X + 1) ^ (2 ^ s)) ^ 2 := by
          rw [pow_succ, pow_mul]
        _ = (X ^ (2 ^ s) + 1) ^ 2 := by rw [ih]
        _ = (X ^ (2 ^ s)) ^ 2 + 1 := by rw [CharTwo.add_sq, one_pow]
        _ = X ^ (2 ^ (s + 1)) + 1 := by rw [← pow_mul, Nat.pow_succ]

/-- The exact Plotkin change of block variables. -/
theorem split_identity (a b : A[X]) (s : ℕ) :
    a + X ^ (2 ^ s) * b =
      (a + b) + (X + 1) ^ (2 ^ s) * b := by
  rw [dyadic_ramified_power, add_mul, one_mul]
  calc
    a + X ^ (2 ^ s) * b = (a + X ^ (2 ^ s) * b) + (b + b) := by
      rw [CharTwo.add_self_eq_zero, add_zero]
    _ = (a + b) + (X ^ (2 ^ s) * b + b) := by ac_rfl

/-- Below the midpoint, divisibility depends exactly on the sum of
the two blocks; the second block remains free. -/
theorem lower_divisibility_iff (a b : A[X]) (s k : ℕ) (hk : k ≤ 2 ^ s) :
    (X + 1) ^ k ∣ a + X ^ (2 ^ s) * b ↔ (X + 1) ^ k ∣ a + b := by
  have htail : (X + 1 : A[X]) ^ k ∣ (X + 1) ^ (2 ^ s) * b :=
    dvd_mul_of_dvd_left (pow_dvd_pow (X + 1) hk) b
  constructor
  · intro h
    have hsum := dvd_add h htail
    rw [split_identity, add_assoc, CharTwo.add_self_eq_zero, add_zero] at hsum
    exact hsum
  · intro h
    rw [split_identity]
    exact dvd_add h htail

end CharacteristicTwo

section UpperTransfer

variable {A : Type*} [CommRing A] [IsDomain A] [CharP A 2]

/-- Above the midpoint the two length-m blocks must agree. The
remaining repeated-root condition has exponent `j` in that block.
The theorem also permits `j > m`; no unnecessary range restriction
is needed for the algebraic identity. -/
theorem upper_divisibility_iff (a b : A[X]) (s j : ℕ)
    (ha : a.natDegree < 2 ^ s) (hb : b.natDegree < 2 ^ s) :
    (X + 1) ^ (2 ^ s + j) ∣ a + X ^ (2 ^ s) * b ↔
      a = b ∧ (X + 1) ^ j ∣ b := by
  have hpdegree : (X + 1 : A[X]).natDegree = 1 := by
    simp
  have hpne : (X + 1 : A[X]) ≠ 0 := by
    simpa using X_add_C_ne_zero (1 : A)
  have hpdegreepow : ((X + 1 : A[X]) ^ (2 ^ s)).natDegree = 2 ^ s := by
    rw [natDegree_pow, hpdegree, mul_one]
  constructor
  · intro h
    have hmid : (X + 1 : A[X]) ^ (2 ^ s) ∣ a + X ^ (2 ^ s) * b :=
      (pow_dvd_pow (X + 1) (Nat.le_add_right (2 ^ s) j)).trans h
    have habdiv : (X + 1 : A[X]) ^ (2 ^ s) ∣ a + b :=
      (lower_divisibility_iff a b s (2 ^ s) le_rfl).mp hmid
    have habdegree : (a + b).natDegree < 2 ^ s :=
      (natDegree_add_le a b).trans_lt (max_lt ha hb)
    have habzero : a + b = 0 :=
      eq_zero_of_dvd_of_natDegree_lt habdiv (by rw [hpdegreepow]; exact habdegree)
    have hab : a = b := CharTwo.add_eq_zero.mp habzero
    refine ⟨hab, ?_⟩
    rw [split_identity, habzero, zero_add, pow_add] at h
    exact (mul_dvd_mul_iff_left (pow_ne_zero (2 ^ s) hpne)).mp h
  · rintro ⟨hab, hdiv⟩
    rw [split_identity, hab, CharTwo.add_self_eq_zero, zero_add, pow_add]
    rcases hdiv with ⟨c, hc⟩
    exact ⟨c, by rw [hc, mul_assoc]⟩

end UpperTransfer

section CoefficientTransfer

variable {A : Type*} [CommRing A]

/-- The first block contains exactly the coefficients of `a`. -/
theorem lower_block_coefficient (a b : A[X]) (m i : ℕ) (hi : i < m) :
    (a + X ^ m * b).coeff i = a.coeff i := by
  rw [coeff_add, coeff_X_pow_mul']
  simp [not_le.mpr hi]

/-- Under the actual block-degree bound, the second block contains
exactly the coefficients of `b`. -/
theorem upper_block_coefficient (a b : A[X]) (m i : ℕ)
    (ha : a.natDegree < m) :
    (a + X ^ m * b).coeff (i + m) = b.coeff i := by
  rw [coeff_add, coeff_X_pow_mul]
  have hazero : a.coeff (i + m) = 0 :=
    coeff_eq_zero_of_natDegree_lt (ha.trans_le (Nat.le_add_left m i))
  rw [hazero, zero_add]

end CoefficientTransfer

section Hamming

variable {A : Type*} [Zero A] [DecidableEq A]

def hammingWeight {n : ℕ} (w : Fin n → A) : ℕ :=
  ∑ i, if w i = 0 then 0 else 1

theorem hammingWeight_append {m n : ℕ} (a : Fin m → A) (b : Fin n → A) :
    hammingWeight (Fin.append a b) = hammingWeight a + hammingWeight b := by
  unfold hammingWeight
  rw [Fin.sum_univ_add]
  simp only [Fin.append_left, Fin.append_right]

/-- The upper Plotkin case duplicates support exactly, doubling weight. -/
theorem hammingWeight_repeated {m : ℕ} (b : Fin m → A) :
    hammingWeight (Fin.append b b) = 2 * hammingWeight b := by
  rw [hammingWeight_append, two_mul]

end Hamming

section ScalarCollapse

variable {ι A : Type*} [Fintype ι] [DecidableEq ι] [Zero A]

/-- A finite-block scalar-collapse criterion. Every nonzero block costs
at least `p`; singleton-supported feasible points cost at least `c`.
If `c ≤ 2p`, a feasible nonzero point with several blocks cannot do
better. The hypotheses describe local energies and singleton points,
rather than assuming the desired global lower bound. -/
theorem scalar_collapse_energy_lower_bound
    (energy : A → ℝ) (feasible : (ι → A) → Prop) (p c : ℝ)
    (hzero : energy 0 = 0) (hnonneg : ∀ a, 0 ≤ energy a)
    (hblock : ∀ a, a ≠ 0 → p ≤ energy a)
    (hsingle : ∀ x, feasible x → ∀ i, x i ≠ 0 →
      (∀ j, j ≠ i → x j = 0) → c ≤ energy (x i))
    (hthreshold : c ≤ 2 * p) (x : ι → A)
    (hx : feasible x) (hxne : x ≠ 0) :
    c ≤ ∑ i, energy (x i) := by
  classical
  have hsome : ∃ i, x i ≠ 0 := by
    by_contra h
    have hz : ∀ i, x i = 0 := by
      intro i
      by_contra hi
      exact h ⟨i, hi⟩
    exact hxne (funext hz)
  obtain ⟨i, hi⟩ := hsome
  by_cases htwo : ∃ j, j ≠ i ∧ x j ≠ 0
  · obtain ⟨j, hji, hj⟩ := htwo
    have hij : i ≠ j := Ne.symm hji
    have hpair : energy (x i) + energy (x j) ≤ ∑ k, energy (x k) := by
      calc
        energy (x i) + energy (x j) = ∑ k ∈ ({i, j} : Finset ι), energy (x k) := by
          simp [hij]
        _ ≤ ∑ k, energy (x k) :=
          Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
            (fun k _ _ => hnonneg (x k))
    calc
      c ≤ 2 * p := hthreshold
      _ = p + p := two_mul p
      _ ≤ energy (x i) + energy (x j) := add_le_add (hblock _ hi) (hblock _ hj)
      _ ≤ ∑ k, energy (x k) := hpair
  · have hs : ∀ j, j ≠ i → x j = 0 := by
      intro j hji
      by_contra hj
      exact htwo ⟨j, hji, hj⟩
    have hsum : (∑ j, energy (x j)) = energy (x i) := by
      apply Finset.sum_eq_single i
      · intro j _ hji
        rw [hs j hji, hzero]
      · intro hnot
        exact False.elim (hnot (Finset.mem_univ i))
    rw [hsum]
    exact hsingle x hx i hi hs

/-- An actual feasible witness attaining the singleton threshold is
therefore a global minimizer. Constructing that embedded witness is
kept separate from the preceding lower-bound theorem. -/
theorem scalar_collapse_attaining_witness
    (energy : A → ℝ) (feasible : (ι → A) → Prop) (p c : ℝ)
    (hzero : energy 0 = 0) (hnonneg : ∀ a, 0 ≤ energy a)
    (hblock : ∀ a, a ≠ 0 → p ≤ energy a)
    (hsingle : ∀ x, feasible x → ∀ i, x i ≠ 0 →
      (∀ j, j ≠ i → x j = 0) → c ≤ energy (x i))
    (hthreshold : c ≤ 2 * p)
    (w : ι → A) (hw : feasible w) (hwne : w ≠ 0)
    (hwenergy : (∑ i, energy (w i)) = c) :
    feasible w ∧ w ≠ 0 ∧
      ∀ x, feasible x → x ≠ 0 → (∑ i, energy (w i)) ≤ ∑ i, energy (x i) := by
  refine ⟨hw, hwne, ?_⟩
  intro x hx hxne
  rw [hwenergy]
  exact scalar_collapse_energy_lower_bound energy feasible p c
    hzero hnonneg hblock hsingle hthreshold x hx hxne

end ScalarCollapse

section PrimeElimination

variable {ι : Type*} [Fintype ι]

/-- A set of at least `k` distinct blocks, each costing at least `g`,
gives the total lower bound `k*g`. The arithmetic construction of the
set of nonzero blocks is a separate input to this finite-sum lemma. -/
theorem energy_lower_bound_of_many_blocks
    (energy : ι → ℝ) (g : ℝ) (k : ℕ) (s : Finset ι)
    (hg : 0 ≤ g) (hcard : k ≤ s.card)
    (hblock : ∀ i ∈ s, g ≤ energy i)
    (hnonneg : ∀ i, 0 ≤ energy i) :
    (k : ℝ) * g ≤ ∑ i, energy i := by
  calc
    (k : ℝ) * g ≤ (s.card : ℝ) * g :=
      mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hcard) hg
    _ = ∑ i ∈ s, g := by simp
    _ ≤ ∑ i ∈ s, energy i := Finset.sum_le_sum hblock
    _ ≤ ∑ i, energy i :=
      Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
        (fun i _ _ => hnonneg i)

variable {A B : Type*} [Zero A] [Zero B]

/-- Exact minimum transfer to a scaled integral image, such as `pJ`.
The smaller problem has an actual minimizer of energy `mu`. Its
embedding preserves membership and nonzeroness and scales energy by
`p²`. An independently established bound on every point outside that
image then makes the embedded minimizer globally shortest.

No number-field norm estimate, Fourier support count, or Vandermonde
claim is hidden in these hypotheses. -/
theorem minimum_attained_in_scaled_image
    (qA : A → ℝ) (qB : B → ℝ)
    (L : A → Prop) (J : B → Prop) (lift : B → A) (p mu : ℝ)
    (hmember : ∀ z, J z → L (lift z))
    (hnonzero : ∀ z, J z → z ≠ 0 → lift z ≠ 0)
    (hscale : ∀ z, J z → qA (lift z) = p ^ 2 * qB z)
    (hJlower : ∀ z, J z → z ≠ 0 → mu ≤ qB z)
    (houtside : ∀ x, L x → x ≠ 0 →
      (¬ ∃ z, J z ∧ z ≠ 0 ∧ lift z = x) → p ^ 2 * mu ≤ qA x)
    (w : B) (hw : J w) (hwne : w ≠ 0) (hwenergy : qB w = mu) :
    L (lift w) ∧ lift w ≠ 0 ∧ qA (lift w) = p ^ 2 * mu ∧
      ∀ x, L x → x ≠ 0 → qA (lift w) ≤ qA x := by
  classical
  have henergy : qA (lift w) = p ^ 2 * mu := by
    rw [hscale w hw, hwenergy]
  refine ⟨hmember w hw, hnonzero w hw hwne, henergy, ?_⟩
  intro x hx hxne
  rw [henergy]
  by_cases hin : ∃ z, J z ∧ z ≠ 0 ∧ lift z = x
  · obtain ⟨z, hz, hzne, hzx⟩ := hin
    rw [← hzx, hscale z hz]
    exact mul_le_mul_of_nonneg_left (hJlower z hz hzne) (sq_nonneg p)
  · exact houtside x hx hxne hin

end PrimeElimination

#print axioms dyadic_ramified_power
#print axioms lower_divisibility_iff
#print axioms upper_divisibility_iff
#print axioms lower_block_coefficient
#print axioms upper_block_coefficient
#print axioms hammingWeight_repeated
#print axioms scalar_collapse_energy_lower_bound
#print axioms scalar_collapse_attaining_witness
#print axioms energy_lower_bound_of_many_blocks
#print axioms minimum_attained_in_scaled_image

end Rumor.RamifiedBlockTransfer
