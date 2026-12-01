import ScalarSectors
import Mathlib.Algebra.Group.Prod
import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Rat.Defs
import Mathlib.Logic.Function.Iterate

/-!
A kernel-checked finite model of the sector compression at Gaussian degree two.
A=(Z/3)^2, J(x,y)=(-y,x), and the scalar group has order four.
The three orbits are zero, the coordinate axes, and the nonzero diagonals.
The matrices below act on orbit-indicator functions, with the orbit-size metric.
-/

namespace Rumor.ScalarSectorExample

abbrev Point := ZMod 3 × ZMod 3
abbrev Kernel := Fin 3 → Fin 3 → ℚ

def rotate (v : Point) : Point := (-v.2, v.1)

def representative (i : Fin 3) : Point :=
  if i = 0 then (0, 0) else if i = 1 then (0, 1) else (1, 1)

def orbitClass (v : Point) : Fin 3 :=
  if v = (0, 0) then 0 else if v.1 = 0 ∨ v.2 = 0 then 1 else 2

def kernel (s : Point) : Kernel := fun i j =>
  ((Finset.univ.filter (fun h : Fin 4 =>
    orbitClass (representative i - (rotate^[h.val]) s) = j)).card : ℚ) / 4

def compose (a b : Kernel) : Kernel := fun i j => ∑ l, a i l * b l j

theorem kernel_neg : ∀ (s : Point) (i j : Fin 3), kernel (-s) i j = kernel s i j := by
  decide +kernel

theorem zero_translation_entry : kernel (0, 0) 0 0 = 1 := by
  decide +kernel

theorem compressed_inverse_entry :
    compose (kernel (0, 1)) (kernel (0, -1)) 0 0 = 1 / 4 := by
  decide +kernel

/-- In a translation group, V_s V_(-s)=V_0. The compressed operators violate it. -/
theorem compressed_not_translation_group :
    compose (kernel (0, 1)) (kernel (0, -1)) ≠ kernel (0, 0) := by
  intro h
  have he := congrFun (congrFun h 0) 0
  rw [compressed_inverse_entry, zero_translation_entry] at he
  exact (by decide +kernel : (1 / 4 : ℚ) ≠ 1) he

end Rumor.ScalarSectorExample
