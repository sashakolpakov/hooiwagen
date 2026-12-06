import Problem
import Ramified

/-! Instantiation of ramified filtration for the full integral (G,J) input model.
No orthogonality assumption on G is introduced. -/

namespace Rumor.Problem

theorem applyMatrix_add {d : ℕ} (M : Matrix d) (v w : Vector d) :
    applyMatrix M (v + w) = applyMatrix M v + applyMatrix M w := by
  funext i
  simp [applyMatrix, mul_add, Finset.sum_add_distrib]

@[simp] theorem quadraticForm_zero {d : ℕ} (G : Matrix d) : quadraticForm G 0 = 0 := by
  simp [quadraticForm, applyMatrix]

theorem quadraticForm_double {d : ℕ} (G : Matrix d) (v : Vector d) :
    quadraticForm G (v + v) = 4 * quadraticForm G v := by
  simp only [quadraticForm, applyMatrix, Pi.add_apply, mul_add,
    Finset.sum_add_distrib, add_mul]
  ring

namespace IntegralCyclotomicLattice

variable {k r : ℕ} (L : IntegralCyclotomicLattice k r)

def actionEnd : AddMonoid.End (Vector (r * 2 ^ k)) where
  toFun := applyMatrix L.action
  map_zero' := by funext i; simp [applyMatrix]
  map_add' := applyMatrix_add L.action

theorem actionEnd_pow_apply (j : ℕ) (v : Vector (r * 2 ^ k)) :
    (L.actionEnd ^ j) v = ((applyMatrix L.action)^[j]) v := by
  induction j generalizing v with
  | zero => rfl
  | succ j ih =>
    rw [pow_succ, Function.iterate_succ_apply]
    exact ih (applyMatrix L.action v)

theorem actionEnd_cyclotomic : L.actionEnd ^ (2 ^ k) = -1 := by
  apply DFunLike.ext
  intro v
  change (L.actionEnd ^ (2 ^ k)) v = -v
  exact (L.actionEnd_pow_apply (2 ^ k) v).trans (L.cyclotomic v)

theorem quadratic_nonneg (v : Vector (r * 2 ^ k)) : 0 ≤ quadraticForm L.gram v := by
  by_cases hv : v = 0
  · simp [hv]
  · exact le_of_lt (L.positive v hv)

def integralEnergy : Rumor.Ramified.IntegralEnergy (Vector (r * 2 ^ k)) where
  value v := (quadraticForm L.gram v).toNat
  at_zero := by simp
  positive v hv := by
    have hp := L.positive v hv
    omega
  double v := by
    rw [quadraticForm_double, Int.toNat_mul (by decide) (L.quadratic_nonneg v)]
    rfl

theorem ramified_deep_layer :
    ∀ x ∈ Rumor.Ramified.layer (1 - L.actionEnd) (2 ^ k), ∃ y, x = y + y :=
  Rumor.Ramified.deep_layer_is_double L.actionEnd k L.actionEnd_cyclotomic

theorem ramified_injective : Function.Injective (1 - L.actionEnd : AddMonoid.End _) := by
  apply Rumor.Ramified.one_sub_injective L.actionEnd (2 ^ k) L.actionEnd_cyclotomic
  intro v hv
  funext i
  have hi := congrFun hv i
  change v i + v i = 0 at hi
  change v i = 0
  omega

theorem shortest_primitive {v : Vector (r * 2 ^ k)}
    (hv : L.integralEnergy.IsShortest v) : ¬ ∃ w, v = w + w :=
  L.integralEnergy.shortest_not_double hv

theorem integralEnergy_shortest_iff (v : Vector (r * 2 ^ k)) :
    L.integralEnergy.IsShortest v ↔ Rumor.Problem.IsShortest L v := by
  constructor
  · rintro ⟨hne, hmin⟩
    refine ⟨hne, ?_⟩
    intro w hw
    have hm := hmin w hw
    change (quadraticForm L.gram v).toNat ≤ (quadraticForm L.gram w).toNat at hm
    have hv := Int.toNat_of_nonneg (L.quadratic_nonneg v)
    have hw' := Int.toNat_of_nonneg (L.quadratic_nonneg w)
    omega
  · rintro ⟨hne, hmin⟩
    refine ⟨hne, ?_⟩
    intro w hw
    exact Int.toNat_le_toNat (hmin w hw)

/-- The ramified reduction instantiated for the original full (G,J) SVP target.
The exact coset solver is an explicit premise, with no efficiency assumption. -/
theorem svp_from_ramified_coset_minimizers (hr : 0 < r) (m : ℕ)
    (rep : Fin m → Vector (r * 2 ^ k))
    (hrepComplete : ∀ y : Vector (r * 2 ^ k),
      y ∉ Set.range (1 - L.actionEnd : AddMonoid.End _) →
      ∃ q z, y = rep q + (1 - L.actionEnd) z)
    (hrepNonzero : ∀ q, rep q ∉ Set.range (1 - L.actionEnd : AddMonoid.End _))
    (solve : Fin (2 ^ k) → Fin m → Vector (r * 2 ^ k))
    (hsolve : ∀ (j : Fin (2 ^ k)) (q : Fin m) (z : Vector (r * 2 ^ k)),
      quadraticForm L.gram (((1 - L.actionEnd) ^ j.val) (rep q + (1 - L.actionEnd) (solve j q))) ≤
      quadraticForm L.gram (((1 - L.actionEnd) ^ j.val) (rep q + (1 - L.actionEnd) z))) :
    ∃ (j : Fin (2 ^ k)) (q : Fin m), Rumor.Problem.IsShortest L
      (((1 - L.actionEnd) ^ j.val) (rep q + (1 - L.actionEnd) (solve j q))) := by
  have hdim : 0 < r * 2 ^ k := Nat.mul_pos hr (Nat.pow_pos (by decide))
  have hne : ∃ x : Vector (r * 2 ^ k), x ≠ 0 := by
    refine ⟨fun _ => 1, ?_⟩
    intro h
    have hi := congrFun h ⟨0, hdim⟩
    change (1 : ℤ) = 0 at hi
    omega
  obtain ⟨j, q, hj⟩ := Rumor.Ramified.exact_svp_from_affine_cosets
    L.integralEnergy (1 - L.actionEnd) L.ramified_injective (2 ^ k) m rep
    L.ramified_deep_layer hrepComplete hrepNonzero solve
    (fun j q z => Int.toNat_le_toNat (hsolve j q z)) hne
  exact ⟨j, q, (L.integralEnergy_shortest_iff _).mp hj⟩

end IntegralCyclotomicLattice
end Rumor.Problem
