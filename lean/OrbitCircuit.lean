import ScalarOrbit

/-!
A finite scalar circuit must not silently reduce the energy modulo a coefficient
modulus. Starting from a decidable set B, close B under a periodic action and
act as the identity outside that closure. This gives an explicit reversible
permutation preserving every invariant energy. For a bounded integer box B,
membership requires only m orbit tests; the support is finite and bounded.

This file proves the reversible permutation and energy identity, not circuit
synthesis costs, a shortest-vector state factory, or an SVP complexity bound.
-/

namespace Rumor.OrbitCircuit

variable {A : Type*} (f : A → A) (m : ℕ) (base : A → Prop)

def support (x : A) : Prop := ∃ j : Fin m, base ((f^[j.val]) x)

instance [DecidablePred base] : DecidablePred (support f m base) :=
  fun x => inferInstanceAs (Decidable (∃ j : Fin m, base ((f^[j.val]) x)))

theorem support_step (hm : 0 < m) (hperiod : ∀ x, (f^[m]) x = x) (x : A) :
    support f m base (f x) ↔ support f m base x := by
  constructor
  · rintro ⟨j, hj⟩
    by_cases hjm : j.val + 1 = m
    · refine ⟨⟨0, hm⟩, ?_⟩
      have he : (f^[j.val]) (f x) = x := by
        rw [← Function.iterate_succ_apply, show j.val.succ = m by omega, hperiod]
      simpa only [he, Function.iterate_zero_apply] using hj
    · refine ⟨⟨j.val + 1, by omega⟩, ?_⟩
      simpa only [Function.iterate_succ_apply] using hj
  · rintro ⟨j, hj⟩
    by_cases hjz : j.val = 0
    · refine ⟨⟨m - 1, by omega⟩, ?_⟩
      have he : (f^[m - 1]) (f x) = x := by
        rw [← Function.iterate_succ_apply, show (m - 1).succ = m by omega, hperiod]
      simpa only [he, hjz, Function.iterate_zero_apply] using hj
    · refine ⟨⟨j.val - 1, by omega⟩, ?_⟩
      change base ((f^[j.val - 1]) (f x))
      rw [← Function.iterate_succ_apply, show (j.val - 1).succ = j.val by omega]
      exact hj

theorem support_iterate (hm : 0 < m) (hperiod : ∀ x, (f^[m]) x = x)
    (j : ℕ) (x : A) :
    support f m base ((f^[j]) x) ↔ support f m base x := by
  induction j generalizing x with
  | zero => rfl
  | succ j ih =>
    rw [Function.iterate_succ_apply, ih, support_step f m base hm hperiod]

variable [DecidablePred base]

def forward (x : A) : A := if support f m base x then f x else x

def backward (x : A) : A := if support f m base x then (f^[m - 1]) x else x

theorem forward_iterate (hm : 0 < m) (hperiod : ∀ x, (f^[m]) x = x)
    (j : ℕ) (x : A) :
    ((forward f m base)^[j]) x =
      if support f m base x then (f^[j]) x else x := by
  induction j with
  | zero => simp
  | succ j ih =>
    rw [Function.iterate_succ_apply', ih]
    by_cases hx : support f m base x
    · have hix := (support_iterate f m base hm hperiod j x).mpr hx
      simp only [ite_eq_left hx, forward, ite_eq_left hix, Function.iterate_succ_apply']
    · simp only [ite_eq_right hx, forward]

theorem forward_periodic (hm : 0 < m) (hperiod : ∀ x, (f^[m]) x = x) (x : A) :
    ((forward f m base)^[m]) x = x := by
  rw [forward_iterate f m base hm hperiod]
  split_ifs
  · exact hperiod x
  · rfl

theorem backward_forward (hm : 0 < m) (hperiod : ∀ x, (f^[m]) x = x) (x : A) :
    backward f m base (forward f m base x) = x := by
  by_cases hx : support f m base x
  · have hfx := (support_step f m base hm hperiod x).mpr hx
    simp only [forward, backward, ite_eq_left hx, ite_eq_left hfx]
    rw [← Function.iterate_succ_apply, show (m - 1).succ = m by omega, hperiod]
  · simp only [forward, backward, ite_eq_right hx]

theorem forward_backward (hm : 0 < m) (hperiod : ∀ x, (f^[m]) x = x) (x : A) :
    forward f m base (backward f m base x) = x := by
  by_cases hx : support f m base x
  · have hix := (support_iterate f m base hm hperiod (m - 1) x).mpr hx
    simp only [forward, backward, ite_eq_left hx, ite_eq_left hix]
    rw [← Function.iterate_succ_apply' f (m - 1) x,
      show (m - 1).succ = m by omega, hperiod]
  · simp only [forward, backward, ite_eq_right hx]

def permutation (hm : 0 < m) (hperiod : ∀ x, (f^[m]) x = x) : A ≃ A where
  toFun := forward f m base
  invFun := backward f m base
  left_inv := backward_forward f m base hm hperiod
  right_inv := forward_backward f m base hm hperiod

theorem preserves_energy {E : Type*} (energy : A → E)
    (hinvariant : ∀ x, energy (f x) = energy x) (x : A) :
    energy (forward f m base x) = energy x := by
  unfold forward
  split_ifs
  · exact hinvariant x
  · rfl

end Rumor.OrbitCircuit

namespace Rumor.Problem

def coefficientBox {d : ℕ} (bound : ℕ) (v : Vector d) : Prop :=
  ∀ i, (v i).natAbs ≤ bound

instance {d : ℕ} (bound : ℕ) : DecidablePred (coefficientBox (d := d) bound) :=
  fun v => inferInstanceAs (Decidable (∀ i, (v i).natAbs ≤ bound))

namespace IntegralCyclotomicLattice

variable {k r : ℕ} (L : IntegralCyclotomicLattice k r)

/-- An explicit reversible scalar action, supported on the scalar closure of a
coefficient box. No reduction modulo a coefficient modulus is performed. -/
def scalarBoxPermutation (bound : ℕ) : Vector (r * 2 ^ k) ≃ Vector (r * 2 ^ k) :=
  Rumor.OrbitCircuit.permutation (applyMatrix L.action) (2 ^ (k + 1))
    (coefficientBox bound) (pow_pos (by decide) _) L.scalar_periodic

theorem scalarBoxPermutation_energy (bound : ℕ) (v : Vector (r * 2 ^ k)) :
    quadraticForm L.gram (L.scalarBoxPermutation bound v) = quadraticForm L.gram v :=
  Rumor.OrbitCircuit.preserves_energy (applyMatrix L.action) (2 ^ (k + 1))
    (coefficientBox bound) (quadraticForm L.gram) L.isometry v

end IntegralCyclotomicLattice
end Rumor.Problem
