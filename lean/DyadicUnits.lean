import DyadicCounterexample
import Mathlib.Data.ZMod.Basic

/-!
The concrete counterexample excludes all vectors pi^j*u, where pi=1+zeta_32
and u has an inverse in Z[zeta_32]. Multiplication is defined directly through
the standard negacyclic shift, so the assertion concerns actual coefficients.
-/

namespace Rumor.DyadicCounterexample

open scoped BigOperators

set_option maxRecDepth 100000
set_option maxHeartbeats 0

def character (a : ZMod 97) (v : Vec) : ZMod 97 :=
  ∑ i : Fin 16, (v i : ZMod 97) * a ^ i.val

def characterHom (a : ZMod 97) : Vec →+ ZMod 97 where
  toFun := character a
  map_zero' := by simp [character]
  map_add' := by
    intro v w
    simp [character, add_mul, Finset.sum_add_distrib]

theorem character_shift (a : ZMod 97) (ha : a ^ 16 = -1) (v : Vec) :
    character a (shift v) = a * character a v := by
  have h : character a (shift v) = a * character a v - (a ^ 16 + 1) * v 15 := by
    simp [character, shift, Fin.sum_univ_succ]
    ring
  simpa [ha] using h

theorem character_iterate (a : ZMod 97) (ha : a ^ 16 = -1) (v : Vec) (j : ℕ) :
    character a ((shift^[j]) v) = a ^ j * character a v := by
  induction j with
  | zero => simp
  | succ j ih =>
      rw [Function.iterate_succ_apply', character_shift a ha, ih, pow_succ]
      ring

def oneVector : Vec := fun i => if i.val = 0 then 1 else 0

def multiply (u v : Vec) : Vec := ∑ i : Fin 16, u i • ((shift^[i.val]) v)

theorem character_one (a : ZMod 97) : character a oneVector = 1 := by
  simp [character, oneVector]

theorem character_multiply (a : ZMod 97) (ha : a ^ 16 = -1) (u v : Vec) :
    character a (multiply u v) = character a u * character a v := by
  calc
    character a (multiply u v) =
        ∑ i : Fin 16, characterHom a (u i • ((shift^[i.val]) v)) := by
      exact map_sum (characterHom a) _ _
    _ = ∑ i : Fin 16, (u i : ZMod 97) * (a ^ i.val * character a v) := by
      apply Finset.sum_congr rfl
      intro i _
      rw [map_zsmul]
      change u i • character a ((shift^[i.val]) v) = _
      rw [character_iterate a ha, zsmul_eq_mul]
    _ = character a u * character a v := by
      simp only [← mul_assoc]
      exact (Finset.sum_mul ..).symm

def IsScalarUnit (u : Vec) : Prop := ∃ v, multiply u v = oneVector

def ramified (v : Vec) : Vec := v + shift v

def IsDyadicUnit (v : Vec) : Prop :=
  ∃ (j : ℕ) (u : Vec), IsScalarUnit u ∧ (ramified^[j]) u = v

theorem scalar_unit_character_nonzero (a : ZMod 97) (ha : a ^ 16 = -1)
    (u : Vec) (hu : IsScalarUnit u) : character a u ≠ 0 := by
  obtain ⟨v, hv⟩ := hu
  have h := congrArg (character a) hv
  rw [character_multiply a ha, character_one] at h
  intro hz
  rw [hz, zero_mul] at h
  exact (by decide +kernel : (0 : ZMod 97) ≠ 1) h

theorem character_ramified (a : ZMod 97) (ha : a ^ 16 = -1) (v : Vec) :
    character a (ramified v) = (1 + a) * character a v := by
  change characterHom a (v + shift v) = _
  rw [map_add]
  change character a v + character a (shift v) = _
  rw [character_shift a ha]
  ring

theorem ramified_character_nonzero (a : ZMod 97) (ha : a ^ 16 = -1)
    (ha' : ∃ b : ZMod 97, b * (1 + a) = 1) (u : Vec) (hu : IsScalarUnit u) (j : ℕ) :
    character a ((ramified^[j]) u) ≠ 0 := by
  induction j with
  | zero => exact scalar_unit_character_nonzero a ha u hu
  | succ j ih =>
      rw [Function.iterate_succ_apply', character_ramified a ha]
      obtain ⟨b, hb⟩ := ha'
      intro hz
      apply ih
      calc
        character a ((ramified^[j]) u) = (b * (1 + a)) * character a ((ramified^[j]) u) := by
          rw [hb, one_mul]
        _ = b * ((1 + a) * character a ((ramified^[j]) u)) := mul_assoc _ _ _
        _ = 0 := by rw [hz, mul_zero]

theorem character_evaluate (a : ℤ) (v : Vec) :
    (evaluate a (coordinates v) : ZMod 97) = character (a : ZMod 97) v := by
  simp [evaluate, coordinates, character, Fin.sum_univ_succ]
  ring

theorem dyadic_evaluation_nonzero (a : ℤ) (ha : (a : ZMod 97) ^ 16 = -1)
    (ha' : ∃ b : ZMod 97, b * (1 + (a : ZMod 97)) = 1) (v : Vec) (hv : IsDyadicUnit v) :
    evaluate a (coordinates v) % 97 ≠ 0 := by
  obtain ⟨j, u, hu, rfl⟩ := hv
  have hn := ramified_character_nonzero (a : ZMod 97) ha ha' u hu j
  intro hz
  have hd : (97 : ℤ) ∣ evaluate a (coordinates ((ramified^[j]) u)) :=
    Int.dvd_of_emod_eq_zero hz
  have hc : (evaluate a (coordinates ((ramified^[j]) u)) : ZMod 97) = 0 :=
    (ZMod.intCast_zmod_eq_zero_iff_dvd _ _).mpr hd
  rw [character_evaluate] at hc
  exact hn hc

theorem dyadic_unit_invertible (v : Vec) (hv : IsDyadicUnit v) : DyadicallyInvertible v := by
  constructor
  · exact dyadic_evaluation_nonzero 19 (by decide +kernel)
      ⟨34, by decide +kernel⟩ v hv
  · exact dyadic_evaluation_nonzero 46 (by decide +kernel)
      ⟨64, by decide +kernel⟩ v hv

theorem dyadic_unit_lower_bound (v : Vec) (hv : IsDyadicUnit v) : 11 ≤ q v :=
  dyadic_character_lower_bound v (dyadic_unit_invertible v hv)

theorem no_dyadic_shortest (v : Vec) (hv : Problem.IsShortest lattice v) :
    ¬ IsDyadicUnit v :=
  fun hd => shortest_not_dyadically_invertible v hv (dyadic_unit_invertible v hd)

def halfQuadratic (v : Vec) : ℤ :=
  ∑ i : Fin 16, (6 * v i ^ 2 +
    ∑ j : Fin 16, if i.val < j.val then gramMatrix i j * v i * v j else 0)

theorem energy_twice (v : Vec) : q v = 2 * halfQuadratic v := by
  simp [q, quadratic, ExactEnumeration.dot, coordinates, gram, halfQuadratic,
    Fin.sum_univ_succ, gramMatrix]
  ring

theorem energy_even (v : Vec) : q v % 2 = 0 := by
  rw [energy_twice]
  omega

theorem dyadic_unit_lower_bound_twelve (v : Vec) (hv : IsDyadicUnit v) : 12 ≤ q v := by
  have := dyadic_unit_lower_bound v hv
  have := energy_even v
  omega

theorem one_scalar_unit : IsScalarUnit oneVector := by
  refine ⟨oneVector, ?_⟩
  simp [multiply, oneVector]

theorem one_dyadic_unit : IsDyadicUnit oneVector :=
  ⟨0, oneVector, one_scalar_unit, rfl⟩

theorem one_energy : q oneVector = 12 := by decide +kernel

theorem dyadic_minimum : IsDyadicUnit oneVector ∧ q oneVector = 12 ∧
    ∀ v : Vec, IsDyadicUnit v → q oneVector ≤ q v := by
  refine ⟨one_dyadic_unit, one_energy, ?_⟩
  intro v hv
  rw [one_energy]
  exact dyadic_unit_lower_bound_twelve v hv

end Rumor.DyadicCounterexample
