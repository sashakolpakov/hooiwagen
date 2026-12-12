import Ramified

/-!
The ramified scalar cannot be surjective on a nonzero group carrying a
positive integral quadratic energy. This is an existence proof, using
well-ordering of energies, and asserts no shortest-vector algorithm.
-/

namespace Rumor.Ramified

variable {A : Type*} [AddCommGroup A]

theorem power_surjective (pi : AddMonoid.End A) (hpi : Function.Surjective pi) (j : ℕ) :
    Function.Surjective (pi ^ j : AddMonoid.End A) := by
  induction j with
  | zero => exact fun x => ⟨x, rfl⟩
  | succ j ih =>
    rw [pow_succ]
    exact ih.comp hpi

theorem one_sub_not_surjective (E : IntegralEnergy A)
    (J : AddMonoid.End A) (k : ℕ) (hJ : J ^ (2 ^ k) = -1)
    (hne : ∃ x : A, x ≠ 0) :
    ¬Function.Surjective (1 - J : AddMonoid.End A) := by
  intro hs
  obtain ⟨v, hv⟩ := E.exists_shortest hne
  obtain ⟨x, hx⟩ := power_surjective (1 - J) hs (2 ^ k) v
  have hmem : v ∈ layer (1 - J) (2 ^ k) := ⟨x, hx⟩
  exact E.shortest_not_double hv (deep_layer_is_double J k hJ v hmem)

end Rumor.Ramified
