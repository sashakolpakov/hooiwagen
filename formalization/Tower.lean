import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Coefficient model of R_k = Z[X]/(X^(2^k)+1).

`Coeff (k+1) = Coeff k × Coeff k` interleaves even and odd powers.
Multiplication by X is `shift (u,v) = (shift v,u)`; at degree one X=-1.
Only this Z-linear operation is needed for the principal family (a+X)R_k.
This file does not claim an algorithm for arbitrary ideals or modules.
-/

namespace Rumor.Tower

@[reducible] def Coeff : ℕ → Type
  | 0 => ℤ
  | k + 1 => Coeff k × Coeff k

def zero : (k : ℕ) → Coeff k
  | 0 => 0
  | k + 1 => (zero k, zero k)

def neg : (k : ℕ) → Coeff k → Coeff k
  | 0, u => -u
  | k + 1, u => (neg k u.1, neg k u.2)

def add : (k : ℕ) → Coeff k → Coeff k → Coeff k
  | 0, u, v => u + v
  | k + 1, u, v => (add k u.1 v.1, add k u.2 v.2)

def scale : (k : ℕ) → ℤ → Coeff k → Coeff k
  | 0, a, u => a * u
  | k + 1, a, u => (scale k a u.1, scale k a u.2)

def energy : (k : ℕ) → Coeff k → ℤ
  | 0, u => u ^ 2
  | k + 1, u => energy k u.1 + energy k u.2

def dot : (k : ℕ) → Coeff k → Coeff k → ℤ
  | 0, u, v => u * v
  | k + 1, u, v => dot k u.1 v.1 + dot k u.2 v.2

def shift : (k : ℕ) → Coeff k → Coeff k
  | 0, u => -u
  | k + 1, u => (shift k u.2, u.1)

def one : (k : ℕ) → Coeff k
  | 0 => 1
  | k + 1 => (one k, zero k)

/-- Multiplication by a+X. -/
def multiply (k : ℕ) (a : ℤ) (u : Coeff k) : Coeff k :=
  add k (scale k a u) (shift k u)

@[simp] theorem neg_neg (k : ℕ) (u : Coeff k) : neg k (neg k u) = u := by
  induction k with
  | zero => simp [neg]
  | succ k ih => simp [neg, ih]

@[simp] theorem neg_zero (k : ℕ) : neg k (zero k) = zero k := by
  induction k with
  | zero => rfl
  | succ k ih => simp [neg, zero, ih]

@[simp] theorem energy_zero (k : ℕ) : energy k (zero k) = 0 := by
  induction k with
  | zero => rfl
  | succ k ih => simp [energy, zero, ih]

theorem energy_nonneg (k : ℕ) (u : Coeff k) : 0 ≤ energy k u := by
  induction k with
  | zero => exact sq_nonneg u
  | succ k ih => exact add_nonneg (ih u.1) (ih u.2)

theorem energy_eq_zero_iff (k : ℕ) (u : Coeff k) :
    energy k u = 0 ↔ u = zero k := by
  induction k with
  | zero => exact sq_eq_zero_iff
  | succ k ih =>
    have h1 := energy_nonneg k u.1
    have h2 := energy_nonneg k u.2
    constructor
    · intro h
      change energy k u.1 + energy k u.2 = 0 at h
      have hleft : energy k u.1 = 0 := by omega
      have hright : energy k u.2 = 0 := by omega
      exact Prod.ext ((ih u.1).mp hleft) ((ih u.2).mp hright)
    · intro h
      rw [h, energy_zero]

theorem energy_ge_one (k : ℕ) {u : Coeff k} (hu : u ≠ zero k) :
    1 ≤ energy k u := by
  have hn := energy_nonneg k u
  have he : energy k u ≠ 0 := fun h => hu ((energy_eq_zero_iff k u).mp h)
  omega

theorem add_eq_zero_iff (k : ℕ) (u v : Coeff k) :
    add k u v = zero k ↔ v = neg k u := by
  induction k with
  | zero => dsimp [Coeff] at u v; change u + v = 0 ↔ v = -u; omega
  | succ k ih =>
    rcases u with ⟨u1, u2⟩
    rcases v with ⟨v1, v2⟩
    simp [add, zero, neg, Prod.mk.injEq, ih]

@[simp] theorem shift_zero (k : ℕ) : shift k (zero k) = zero k := by
  induction k with
  | zero => rfl
  | succ k ih => simp [shift, zero, ih]

@[simp] theorem energy_shift (k : ℕ) (u : Coeff k) :
    energy k (shift k u) = energy k u := by
  induction k with
  | zero => simp [energy, shift]
  | succ k ih => dsimp [energy, shift]; rw [ih]; omega

/-- Multiplication by X has no fixed nonzero coefficient vector. -/
theorem shift_fixed (k : ℕ) (u : Coeff k) (h : shift k u = u) : u = zero k := by
  induction k with
  | zero => dsimp [Coeff] at u; change -u = u at h; change u = 0; omega
  | succ k ih =>
    rcases u with ⟨u, v⟩
    have h1 : shift k v = u := congrArg Prod.fst h
    have h2 : u = v := congrArg Prod.snd h
    have hv := ih v (h1.trans h2)
    simp [h2, hv, zero]

/-- At every even degree, X also has no eigenvector with eigenvalue -1. -/
theorem shift_neg_fixed (k : ℕ) (u : Coeff (k + 1))
    (h : shift (k + 1) u = neg (k + 1) u) : u = zero (k + 1) := by
  rcases u with ⟨u, v⟩
  have h1 : shift k v = neg k u := congrArg Prod.fst h
  have h2 : u = neg k v := congrArg Prod.snd h
  have hv : shift k v = v := by rw [h1, h2, neg_neg]
  have hz := shift_fixed k v hv
  simp [h2, hz, zero]

theorem energy_add (k : ℕ) (u v : Coeff k) :
    energy k (add k u v) = energy k u + 2 * dot k u v + energy k v := by
  induction k with
  | zero => dsimp [energy, add, dot]; ring
  | succ k ih => dsimp [energy, add, dot]; rw [ih, ih]; ring

theorem energy_scaled_add (k : ℕ) (a : ℤ) (u v : Coeff k) :
    energy k (add k (scale k a u) v) =
      a ^ 2 * energy k u + 2 * a * dot k u v + energy k v := by
  induction k with
  | zero => dsimp [energy, add, scale, dot]; ring
  | succ k ih => dsimp [energy, add, scale, dot]; rw [ih, ih]; ring

theorem energy_add_shift (k : ℕ) (u : Coeff k) :
    energy k (add k u (shift k u)) = 2 * (energy k u + dot k u (shift k u)) := by
  rw [energy_add, energy_shift]
  ring

/-- Integrality and the absence of a -1 eigenvector provide the crucial gap 2. -/
theorem energy_add_shift_ge_two (k : ℕ) {u : Coeff (k + 1)}
    (hu : u ≠ zero (k + 1)) :
    2 ≤ energy (k + 1) (add (k + 1) u (shift (k + 1) u)) := by
  have hne : add (k + 1) u (shift (k + 1) u) ≠ zero (k + 1) := by
    intro h
    exact hu (shift_neg_fixed k u ((add_eq_zero_iff _ _ _).mp h))
  have h := energy_ge_one (k + 1) hne
  rw [energy_add_shift] at h ⊢
  omega

theorem energy_multiply (k : ℕ) (a : ℤ) (u : Coeff k) :
    energy k (multiply k a u) = (a - 1) ^ 2 * energy k u +
      a * energy k (add k u (shift k u)) := by
  dsimp only [multiply]
  rw [energy_scaled_add, energy_shift, energy_add_shift]
  ring

theorem multiply_lower_bound (k : ℕ) (a : ℤ) (ha : 0 ≤ a)
    {u : Coeff (k + 1)} (hu : u ≠ zero (k + 1)) :
    a ^ 2 + 1 ≤ energy (k + 1) (multiply (k + 1) a u) := by
  have h1 := mul_le_mul_of_nonneg_left (energy_ge_one (k + 1) hu) (sq_nonneg (a - 1))
  have h2 := mul_le_mul_of_nonneg_left (energy_add_shift_ge_two k hu) ha
  rw [energy_multiply]
  nlinarith

@[simp] theorem energy_one (k : ℕ) : energy k (one k) = 1 := by
  induction k with
  | zero => rfl
  | succ k ih => simp [energy, one, ih]

@[simp] theorem dot_zero_right (k : ℕ) (u : Coeff k) : dot k u (zero k) = 0 := by
  induction k with
  | zero => simp [dot, zero]
  | succ k ih => simp [dot, zero, ih]

@[simp] theorem dot_zero_left (k : ℕ) (u : Coeff k) : dot k (zero k) u = 0 := by
  induction k with
  | zero => simp [dot, zero]
  | succ k ih => simp [dot, zero, ih]

theorem dot_one_shift (k : ℕ) :
    dot (k + 1) (one (k + 1)) (shift (k + 1) (one (k + 1))) = 0 := by
  simp [dot, one, shift]

theorem energy_generator (k : ℕ) (a : ℤ) :
    energy (k + 1) (multiply (k + 1) a (one (k + 1))) = a ^ 2 + 1 := by
  dsimp only [multiply]
  rw [energy_scaled_add, energy_shift, energy_one, dot_one_shift]
  ring

@[simp] theorem multiply_zero (k : ℕ) (a : ℤ) : multiply k a (zero k) = zero k := by
  have hs : scale k a (zero k) = zero k := by
    induction k with
    | zero => simp [scale, zero]
    | succ k ih => simp [scale, zero, ih]
  have hz : add k (zero k) (zero k) = zero k := by
    clear hs
    induction k with
    | zero => rfl
    | succ k ih => simp [add, zero, ih]
  simp [multiply, hs, hz]

/-- Exact SVP on (a+X)R at every even power-of-two degree, for a ≥ 0.
The returned vector is a+X. This is a test family, not the universal target. -/
theorem generator_is_shortest (k : ℕ) (a : ℤ) (ha : 0 ≤ a) :
    multiply (k + 1) a (one (k + 1)) ≠ zero (k + 1) ∧
      ∀ u, multiply (k + 1) a u ≠ zero (k + 1) →
        energy (k + 1) (multiply (k + 1) a (one (k + 1))) ≤
          energy (k + 1) (multiply (k + 1) a u) := by
  constructor
  · intro h
    have he := energy_generator k a
    rw [h, energy_zero] at he
    nlinarith [sq_nonneg a]
  · intro u hu
    have hne : u ≠ zero (k + 1) := by
      intro h
      exact hu (h ▸ multiply_zero (k + 1) a)
    rw [energy_generator]
    exact multiply_lower_bound k a ha hne

end Rumor.Tower
