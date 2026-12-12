import Mathlib.Data.Int.ModEq
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
The lattice counterpart of Butson trace-metric transport.
An exact equivalence of points together with its transported energy preserves SVP.
The H_2 example records the integral image, not just its norm identity.
-/

namespace Rumor.ScalarTransport

def IsShortest {A : Type*} (zero : A) (energy : A → ℤ) (x : A) : Prop :=
  x ≠ zero ∧ ∀ y, y ≠ zero → energy x ≤ energy y

theorem shortest_transport {A B : Type*} (f : A ≃ B) (za : A) (zb : B)
    (hzero : f za = zb) (ea : A → ℤ) (eb : B → ℤ)
    (henergy : ∀ x, eb (f x) = ea x) (x : A) :
    IsShortest za ea x ↔ IsShortest zb eb (f x) := by
  have hne : ∀ y, f y ≠ zb ↔ y ≠ za := by
    intro y
    rw [← hzero, f.injective.ne_iff]
  constructor
  · rintro ⟨hx, hmin⟩
    refine ⟨(hne x).mpr hx, ?_⟩
    intro y hy
    obtain ⟨z, rfl⟩ := f.surjective y
    rw [henergy, henergy]
    exact hmin z ((hne z).mp hy)
  · rintro ⟨hx, hmin⟩
    refine ⟨(hne x).mp hx, ?_⟩
    intro y hy
    have h := hmin (f y) ((hne y).mpr hy)
    simpa only [henergy] using h

def hadamard (v : ℤ × ℤ) : ℤ × ℤ := (v.1 + v.2, v.1 - v.2)
def normSq (v : ℤ × ℤ) : ℤ := v.1 ^ 2 + v.2 ^ 2

theorem hadamard_energy (v : ℤ × ℤ) : normSq (hadamard v) = 2 * normSq v := by
  dsimp [hadamard, normSq]
  ring

/-- The integral gluing condition surviving the H_2 basis transformation. -/
theorem hadamard_image (u v : ℤ) :
    (∃ w, hadamard w = (u, v)) ↔ 2 ∣ u - v := by
  constructor
  · rintro ⟨⟨a, b⟩, h⟩
    have h1 : a + b = u := congrArg Prod.fst h
    have h2 : a - b = v := congrArg Prod.snd h
    exact ⟨b, by omega⟩
  · rintro ⟨d, hd⟩
    refine ⟨(v + d, d), ?_⟩
    apply Prod.ext <;> dsimp [hadamard] <;> omega

theorem unit_not_in_hadamard_image : ¬ ∃ w, hadamard w = ((1 : ℤ), (0 : ℤ)) := by
  rw [hadamard_image]
  omega

/-- The two-sector Fourier/Butson block diagonalizes the scalar action.
The entries are over the larger field; this is not a split of integral lattices. -/
theorem quadratic_diagonalization {R : Type*} [CommRing R] (z a b : R) :
    (z ^ 2 * b + z * a, z ^ 2 * b - z * a) =
      (z * (a + z * b), -z * (a - z * b)) := by
  apply Prod.ext <;> ring

end Rumor.ScalarTransport
