import RamifiedProblem
import Mathlib.Dynamics.PeriodicPts.Lemmas

/-!
Every nonzero integral vector has a full scalar orbit of length 2^(k+1).
This uses the power-of-two cyclotomic relation and absence of integer 2-torsion;
it does not assume a free module basis or an orthogonal coefficient metric.

Consequently shortest vectors admit exact Fourier sectors along their scalar
orbits. The orbit facts below do not construct an efficient ground-state factory.
-/

namespace Rumor.Problem.IntegralCyclotomicLattice

variable {k r : ℕ} (L : IntegralCyclotomicLattice k r)

theorem scalar_periodic (v : Vector (r * 2 ^ k)) :
    ((applyMatrix L.action)^[2 ^ (k + 1)]) v = v := by
  rw [pow_succ, mul_two, Function.iterate_add_apply,
    L.cyclotomic, L.cyclotomic, neg_neg]

theorem scalar_full_period {v : Vector (r * 2 ^ k)} (hv : v ≠ 0) :
    Function.minimalPeriod (applyMatrix L.action) v = 2 ^ (k + 1) := by
  let : Fact (Nat.Prime 2) := ⟨by decide⟩
  apply Function.minimalPeriod_eq_prime_pow (p := 2)
  · change ¬ ((applyMatrix L.action)^[2 ^ k]) v = v
    rw [L.cyclotomic]
    intro h
    apply hv
    funext i
    have hi := congrFun h i
    change -v i = v i at hi
    change v i = 0
    omega
  · exact L.scalar_periodic v

theorem scalar_orbit_injective {v : Vector (r * 2 ^ k)} (hv : v ≠ 0) :
    Function.Injective (fun j : Fin (2 ^ (k + 1)) =>
      ((applyMatrix L.action)^[j.val]) v) := by
  intro i j hij
  apply Fin.ext
  apply (Function.iterate_eq_iterate_iff_of_lt_minimalPeriod
    (by rw [L.scalar_full_period hv]; exact i.isLt)
    (by rw [L.scalar_full_period hv]; exact j.isLt)).mp hij

theorem scalar_orbit_energy (j : ℕ) (v : Vector (r * 2 ^ k)) :
    quadraticForm L.gram (((applyMatrix L.action)^[j]) v) =
      quadraticForm L.gram v := by
  induction j generalizing v with
  | zero => rfl
  | succ j ih =>
    rw [Function.iterate_succ_apply, ih, L.isometry]

theorem scalar_orbit_nonzero (j : ℕ) {v : Vector (r * 2 ^ k)} (hv : v ≠ 0) :
    ((applyMatrix L.action)^[j]) v ≠ 0 := by
  intro h
  have he := L.scalar_orbit_energy j v
  rw [h, quadraticForm_zero] at he
  have hp := L.positive v hv
  omega

theorem scalar_orbit_shortest (j : ℕ) {v : Vector (r * 2 ^ k)}
    (hv : IsShortest L v) : IsShortest L (((applyMatrix L.action)^[j]) v) := by
  refine ⟨L.scalar_orbit_nonzero j hv.1, ?_⟩
  intro w hw
  rw [L.scalar_orbit_energy]
  exact hv.2 w hw

end Rumor.Problem.IntegralCyclotomicLattice
