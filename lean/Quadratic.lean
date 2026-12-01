import Mathlib.Algebra.Group.Subgroup.Basic

/-!
Algebra of a quadratic cyclotomic split, without enumerating its quotient.
For S = Z[zeta^2], take A = S^r and t = multiplication by zeta^2.
Multiplication by zeta sends (a,b) to (t b,a).
-/

namespace Rumor

structure QuadraticLattice (A : Type*) [AddCommGroup A] where
  t : A ≃+ A
  carrier : AddSubgroup (A × A)
  rotation_mem : ∀ a b, (t b, a) ∈ carrier ↔ (a, b) ∈ carrier

namespace QuadraticLattice

variable {A : Type*} [AddCommGroup A] (L : QuadraticLattice A)

def firstProjection (a : A) : Prop := ∃ b, (a, b) ∈ L.carrier
def secondProjection (a : A) : Prop := ∃ b, (b, a) ∈ L.carrier
def firstKernel (a : A) : Prop := (a, 0) ∈ L.carrier
def secondKernel (a : A) : Prop := (0, a) ∈ L.carrier

/-- Both projections are the same lower-ring module P. -/
theorem projections_equal (a : A) : L.firstProjection a ↔ L.secondProjection a := by
  constructor
  · rintro ⟨b, hab⟩
    exact ⟨L.t b, (L.rotation_mem a b).mpr hab⟩
  · rintro ⟨b, hba⟩
    refine ⟨L.t.symm b, (L.rotation_mem a (L.t.symm b)).mp ?_⟩
    simpa using hba

/-- Both coordinate kernels are the same lower-ring module K. -/
theorem kernels_equal (a : A) : L.firstKernel a ↔ L.secondKernel a := by
  simpa [firstKernel, secondKernel] using (L.rotation_mem a 0).symm

/-- Fibers over a fixed second coordinate are cosets of K. -/
theorem difference_in_kernel {a a' b : A}
    (h : (a, b) ∈ L.carrier) (h' : (a', b) ∈ L.carrier) :
    L.firstKernel (a - a') := by
  have hd := L.carrier.sub_mem h h'
  simpa [firstKernel] using hd

/-- In P/K the gluing map theta satisfies theta^2 = t. -/
theorem square_relation {a b c : A}
    (hab : (a, b) ∈ L.carrier) (hbc : (b, c) ∈ L.carrier) :
    L.firstKernel (a - L.t c) := by
  exact L.difference_in_kernel hab ((L.rotation_mem b c).mpr hbc)

end QuadraticLattice
end Rumor
