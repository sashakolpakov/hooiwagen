import ScalarTransport
import Mathlib.Algebra.Module.Basic
import Mathlib.Algebra.Group.Hom.End

/-!
An exact scalar-divisor descent certificate, valid in any positive integral
Hermitian module containing a zeta_16 scalar. Module rank is unrestricted.
This proves an arithmetic preprocessing rule, not a full SVP algorithm.
-/

namespace Rumor.Prime17

variable {R : Type*} [CommRing R]

def divisor (z : R) : R := 1 + z + z ^ 3
def divisorInverseNumerator (z : R) : R :=
  7 - 4 * z - 5 * z ^ 2 - 2 * z ^ 3 + 6 * z ^ 4 - z ^ 5 + 3 * z ^ 6 - 9 * z ^ 7
def first (z : R) : R := 1 + z ^ 2 - z ^ 6
def second (z : R) : R := 1 - z ^ 4 - z ^ 5 - z ^ 6 - z ^ 7
def third (z : R) : R := -z - z ^ 4
def firstInverse (z : R) : R := -1 + z ^ 2 - z ^ 6
def secondInverse (z : R) : R := z ^ 2 - z ^ 5 + z ^ 7
def thirdInverseNumerator (z : R) : R :=
  -1 - z + z ^ 2 + z ^ 3 + z ^ 4 - z ^ 5 - z ^ 6 + z ^ 7

theorem divisor_inverse (z : R) (hz : z ^ 8 = -1) :
    divisorInverseNumerator z * divisor z = 17 := by
  have h : divisorInverseNumerator z * divisor z =
      17 + (z ^ 8 + 1) * (-10 + 3 * z - 9 * z ^ 2) := by
    dsimp [divisorInverseNumerator, divisor]
    ring
  simpa only [hz, neg_add_cancel, zero_mul, add_zero] using h

theorem first_inverse (z : R) (hz : z ^ 8 = -1) : firstInverse z * first z = 1 := by
  have h : firstInverse z * first z = 1 + (z ^ 8 + 1) * (-2 + z ^ 4) := by
    dsimp [firstInverse, first]
    ring
  simpa only [hz, neg_add_cancel, zero_mul, add_zero] using h

theorem second_inverse (z : R) (hz : z ^ 8 = -1) : secondInverse z * second z = 1 := by
  have h : secondInverse z * second z =
      1 + (z ^ 8 + 1) * (-1 + z ^ 2 - z ^ 5 - z ^ 6) := by
    dsimp [secondInverse, second]
    ring
  simpa only [hz, neg_add_cancel, zero_mul, add_zero] using h

theorem third_inverse (z : R) (hz : z ^ 8 = -1) :
    thirdInverseNumerator z * third z = 2 := by
  have h : thirdInverseNumerator z * third z =
      2 + (z ^ 8 + 1) * (-2 + z + z ^ 2 - z ^ 3) := by
    dsimp [thirdInverseNumerator, third]
    ring
  simpa only [hz, neg_add_cancel, zero_mul, add_zero] using h

theorem inverse_power (z : R) (hz : z ^ 8 = -1) (j : ℕ) (hj : j ≤ 8) :
    (-z ^ 7) ^ j = -z ^ (8 - j) := by
  have hi : (-z ^ 7) * z = 1 := by rw [neg_mul, ← pow_succ, hz, neg_neg]
  have hp : (-z ^ 7) ^ j * z ^ j = 1 := by rw [← mul_pow, hi, one_pow]
  have hc : z ^ j * z ^ (8 - j) = -1 := by rw [← pow_add, Nat.add_sub_of_le hj, hz]
  calc
    _ = (-z ^ 7) ^ j * (-(z ^ j * z ^ (8 - j))) := by rw [hc, neg_neg, mul_one]
    _ = -((-z ^ 7) ^ j * z ^ j) * z ^ (8 - j) := by ring
    _ = _ := by rw [hp, neg_one_mul]

theorem norm_identity (bar : R →+* R) (z : R) (hz : z ^ 8 = -1)
    (hbar : bar z = -z ^ 7) :
    8 * (bar (divisor z) * divisor z) =
      bar (first z) * first z + 2 * (bar (second z) * second z) +
        4 * (bar (third z) * third z) + 3 := by
  have hb (j : ℕ) (hj : j ≤ 8) : (bar z) ^ j = -z ^ (8 - j) := by
    rw [hbar]
    exact inverse_power z hz j hj
  have ha : bar (divisor z) = 1 - z ^ 7 - z ^ 5 := by
    simp only [divisor, map_add, map_one, map_pow]
    rw [hb 3 (by decide), hbar]
    ring
  have h1 : bar (first z) = first z := by
    simp only [first, map_sub, map_add, map_one, map_pow,
      hb 2 (by decide), hb 6 (by decide)]
    ring
  have h2 : bar (second z) = 1 + z ^ 4 + z ^ 3 + z ^ 2 + z := by
    simp only [second, map_sub, map_one, map_pow,
      hb 4 (by decide), hb 5 (by decide), hb 6 (by decide), hb 7 (by decide)]
    ring
  have h3 : bar (third z) = z ^ 7 + z ^ 4 := by
    simp only [third, map_sub, map_neg, map_pow]
    rw [hb 4 (by decide), hbar]
    ring
  rw [ha, h1, h2, h3]
  have h : 8 * ((1 - z ^ 7 - z ^ 5) * divisor z) -
      (first z * first z + 2 * ((1 + z ^ 4 + z ^ 3 + z ^ 2 + z) * second z) +
        4 * ((z ^ 7 + z ^ 4) * third z) + 3) =
      (z ^ 8 + 1) * (2 + 6 * z - 4 * z ^ 2 + 6 * z ^ 3 - z ^ 4) := by
    dsimp [divisor, first, second, third]
    ring
  rw [hz, neg_add_cancel, zero_mul] at h
  exact sub_eq_zero.mp h

variable {M : Type*} [AddCommGroup M] [Module R M]

def scalarPair (B : M → M →+ ℤ) (y : M) : R →+ ℤ where
  toFun r := B y (r • y)
  map_zero' := by simp
  map_add' r s := by rw [add_smul, map_add]

def energy (B : M → M →+ ℤ) (y : M) : ℤ := B y y

theorem energy_identity (B : M → M →+ ℤ) (bar : R →+* R)
    (hbalance : ∀ r x y, B (r • x) y = B x (bar r • y))
    (z : R) (hz : z ^ 8 = -1) (hbar : bar z = -z ^ 7) (y : M) :
    8 * energy B (divisor z • y) =
      energy B (first z • y) + 2 * energy B (second z • y) +
        4 * energy B (third z • y) + 3 * energy B y := by
  have hn : (8 : ℕ) • (bar (divisor z) * divisor z) =
      bar (first z) * first z + (2 : ℕ) • (bar (second z) * second z) +
        (4 : ℕ) • (bar (third z) * third z) + (3 : ℕ) • (1 : R) := by
    simpa only [nsmul_eq_mul, Nat.cast_ofNat, mul_one] using norm_identity bar z hz hbar
  have he := congrArg (scalarPair B y) hn
  have hnorm (r : R) : scalarPair B y (bar r * r) = energy B (r • y) := by
    change B y ((bar r * r) • y) = B (r • y) (r • y)
    rw [hbalance, mul_smul]
  have hunit : scalarPair B y (1 : R) = energy B y := by simp [scalarPair, energy]
  simp only [map_add, map_nsmul] at he
  simp only [hnorm, hunit] at he
  simpa only [nsmul_eq_mul, Nat.cast_ofNat] using he

theorem smul_nonzero {p t : R} (h : t * p = 1) {y : M} (hy : y ≠ 0) : p • y ≠ 0 := by
  intro hz
  have he := congrArg (fun x => t • x) hz
  exact hy (by simpa only [← mul_smul, h, one_smul, smul_zero] using he)

theorem third_smul_nonzero (z : R) (hz : z ^ 8 = -1)
    (htwo : ∀ x : M, x + x = 0 → x = 0) {y : M} (hy : y ≠ 0) : third z • y ≠ 0 := by
  intro h
  have he := congrArg (fun x => thirdInverseNumerator z • x) h
  have hd : y + y = 0 := by
    simpa only [← mul_smul, third_inverse z hz, two_smul, smul_zero] using he
  exact hy (htwo y hd)

/-- In an integral basis, the right side is checked by coordinatewise exact
division by 17. This is a membership test, not an optimization oracle. -/
theorem divisor_membership_iff (z : R) (hz : z ^ 8 = -1)
    (h17 : Function.Injective (fun x : M => (17 : R) • x)) (x : M) :
    (∃ y : M, x = divisor z • y) ↔
      ∃ y : M, (17 : R) • y = divisorInverseNumerator z • x := by
  constructor
  · rintro ⟨y, rfl⟩
    exact ⟨y, by rw [← mul_smul, divisor_inverse z hz]⟩
  · rintro ⟨y, hy⟩
    refine ⟨y, h17 ?_⟩
    calc
      (17 : R) • x = divisor z • (divisorInverseNumerator z • x) := by
        rw [← mul_smul, mul_comm, divisor_inverse z hz]
      _ = divisor z • ((17 : R) • y) := by rw [hy]
      _ = (17 : R) • (divisor z • y) := smul_comm _ _ _

theorem strict_descent (B : M → M →+ ℤ) (bar : R →+* R)
    (hbalance : ∀ r x y, B (r • x) y = B x (bar r • y))
    (hpositive : ∀ x : M, x ≠ 0 → 0 < energy B x)
    (htwo : ∀ x : M, x + x = 0 → x = 0)
    (z : R) (hz : z ^ 8 = -1) (hbar : bar z = -z ^ 7) {y : M} (hy : y ≠ 0) :
    ∃ w : M, (w = first z • y ∨ w = second z • y ∨ w = third z • y ∨ w = y) ∧
      w ≠ 0 ∧ 5 * energy B w ≤ 4 * energy B (divisor z • y) ∧
        energy B w < energy B (divisor z • y) := by
  have h1 := smul_nonzero (first_inverse z hz) hy
  have h2 := smul_nonzero (second_inverse z hz) hy
  have h3 := third_smul_nonzero z hz htwo hy
  have he := energy_identity B bar hbalance z hz hbar y
  have hmin : 5 * energy B (first z • y) ≤ 4 * energy B (divisor z • y) ∨
      5 * energy B (second z • y) ≤ 4 * energy B (divisor z • y) ∨
      5 * energy B (third z • y) ≤ 4 * energy B (divisor z • y) ∨
      5 * energy B y ≤ 4 * energy B (divisor z • y) := by omega
  rcases hmin with h | h | h | h
  · exact ⟨_, Or.inl rfl, h1, h, by have := hpositive _ h1; omega⟩
  · exact ⟨_, Or.inr (Or.inl rfl), h2, h, by have := hpositive _ h2; omega⟩
  · exact ⟨_, Or.inr (Or.inr (Or.inl rfl)), h3, h, by have := hpositive _ h3; omega⟩
  · exact ⟨_, Or.inr (Or.inr (Or.inr rfl)), hy, h, by have := hpositive _ hy; omega⟩

theorem shortest_not_divisible (B : M → M →+ ℤ) (bar : R →+* R)
    (hbalance : ∀ r x y, B (r • x) y = B x (bar r • y))
    (hpositive : ∀ x : M, x ≠ 0 → 0 < energy B x)
    (htwo : ∀ x : M, x + x = 0 → x = 0)
    (z : R) (hz : z ^ 8 = -1) (hbar : bar z = -z ^ 7)
    {x : M} (hx : Rumor.ScalarTransport.IsShortest 0 (energy B) x) :
    ¬ ∃ y : M, x = divisor z • y := by
  rintro ⟨y, rfl⟩
  have hy : y ≠ 0 := by intro hy; exact hx.1 (by simp [hy])
  obtain ⟨w, _, hw, _, hlt⟩ := strict_descent B bar hbalance hpositive htwo z hz hbar hy
  exact (not_lt_of_ge (hx.2 w hw)) hlt

theorem odd_power_root (z : R) (hz : z ^ 8 = -1) (g : ℕ) (hg : Odd g) :
    (z ^ g) ^ 8 = -1 := by
  calc
    _ = (z ^ 8) ^ g := by rw [← pow_mul, ← pow_mul, Nat.mul_comm]
    _ = (-1 : R) ^ g := by rw [hz]
    _ = -1 := hg.neg_one_pow

theorem odd_power_conjugation (bar : R →+* R) (z : R) (hz : z ^ 8 = -1)
    (hbar : bar z = -z ^ 7) (g : ℕ) (hg : Odd g) :
    bar (z ^ g) = -(z ^ g) ^ 7 := by
  have hz' := odd_power_root z hz g hg
  have hi : bar (z ^ g) * z ^ g = 1 := by
    rw [map_pow, ← mul_pow, hbar, neg_mul, ← pow_succ, hz, neg_neg, one_pow]
  have hj : z ^ g * (-(z ^ g) ^ 7) = 1 := by
    rw [mul_neg, ← pow_succ', hz', neg_neg]
  calc
    _ = bar (z ^ g) * (z ^ g * (-(z ^ g) ^ 7)) := by rw [hj, mul_one]
    _ = _ := by rw [← mul_assoc, hi, one_mul]

theorem odd_power_shortest_not_divisible (B : M → M →+ ℤ) (bar : R →+* R)
    (hbalance : ∀ r x y, B (r • x) y = B x (bar r • y))
    (hpositive : ∀ x : M, x ≠ 0 → 0 < energy B x)
    (htwo : ∀ x : M, x + x = 0 → x = 0)
    (z : R) (hz : z ^ 8 = -1) (hbar : bar z = -z ^ 7) (g : ℕ) (hg : Odd g)
    {x : M} (hx : Rumor.ScalarTransport.IsShortest 0 (energy B) x) :
    ¬ ∃ y : M, x = divisor (z ^ g) • y :=
  shortest_not_divisible B bar hbalance hpositive htwo (z ^ g)
    (odd_power_root z hz g hg) (odd_power_conjugation bar z hz hbar g hg) hx

end Rumor.Prime17
