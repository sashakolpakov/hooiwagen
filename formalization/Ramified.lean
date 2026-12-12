import Mathlib.Algebra.Group.Hom.End
import Mathlib.Data.Finset.Max
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Constructive route through the ramified prime pi = 1-zeta.
The reduction does not split the metric and therefore permits cross terms.
No efficient oracle for the resulting affine-coset problems is asserted.
-/

namespace Rumor.Ramified

/-- An explicit divisibility identity, valid even in noncommutative rings.
Applied to J^(2^k)=-1, it puts (1-J)^(2^k) in twice the endomorphism ring. -/
theorem dyadic_binomial {R : Type*} [Ring R] (x : R) (k : ℕ) :
    ∃ u : R, (1 - x) ^ (2 ^ k) = 1 + x ^ (2 ^ k) + 2 * u := by
  induction k with
  | zero =>
    refine ⟨-x, ?_⟩
    simp only [pow_zero, pow_one, two_mul, sub_eq_add_neg]
    abel
  | succ k ih =>
    obtain ⟨u, hu⟩ := ih
    refine ⟨x ^ (2 ^ k) + 2 * u + x ^ (2 ^ k) * u + u * x ^ (2 ^ k) + 2 * u ^ 2, ?_⟩
    rw [pow_succ, pow_mul, pow_mul, hu]
    simp only [pow_two, mul_add, add_mul, one_mul, mul_one, two_mul]
    abel

theorem ramified_power {R : Type*} [Ring R] (x : R) (k : ℕ)
    (hx : x ^ (2 ^ k) = -1) : ∃ u : R, (1 - x) ^ (2 ^ k) = 2 * u := by
  obtain ⟨u, hu⟩ := dyadic_binomial x k
  exact ⟨u, by simpa [hx] using hu⟩

variable {A : Type*} [AddCommGroup A]

def layer (pi : AddMonoid.End A) (j : ℕ) : Set A := Set.range (fun x => (pi ^ j) x)

theorem deep_layer_is_double (J : AddMonoid.End A) (k : ℕ)
    (hJ : J ^ (2 ^ k) = -1) :
    ∀ x ∈ layer (1 - J) (2 ^ k), ∃ y, x = y + y := by
  obtain ⟨u, hu⟩ := ramified_power J k hJ
  rintro x ⟨v, rfl⟩
  exact ⟨u v, by rw [hu, two_mul]; rfl⟩

omit [AddCommGroup A] in
/-- A vector outside the final layer exits some adjacent pair of layers. -/
theorem exists_layer_exit (S : ℕ → Set A) (n : ℕ) {x : A}
    (hstart : x ∈ S 0) (hstop : x ∉ S n) :
    ∃ j, j < n ∧ x ∈ S j ∧ x ∉ S (j + 1) := by
  induction n with
  | zero => exact False.elim (hstop hstart)
  | succ n ih =>
    by_cases hn : x ∈ S n
    · exact ⟨n, Nat.lt_succ_self n, hn, hstop⟩
    · obtain ⟨j, hj, hmem, hout⟩ := ih hn
      exact ⟨j, Nat.lt_succ_of_lt hj, hmem, hout⟩

/-- Injectivity of 1-J uses only the cyclotomic relation and absence of 2-torsion. -/
theorem one_sub_injective (J : AddMonoid.End A) (n : ℕ)
    (hJ : J ^ n = -1) (hTwo : ∀ x : A, x + x = 0 → x = 0) :
    Function.Injective (1 - J : AddMonoid.End A) := by
  have hker : ∀ x : A, (1 - J) x = 0 → x = 0 := by
    intro x hx
    have hfix : J x = x := by
      change x - J x = 0 at hx
      exact (sub_eq_zero.mp hx).symm
    have hp : ∀ j : ℕ, (J ^ j) x = x := by
      intro j
      induction j with
      | zero => rfl
      | succ j ih =>
        rw [pow_succ]
        change (J ^ j) (J x) = x
        rw [hfix, ih]
    have hneg : -x = x := by
      have hh := hp n
      rw [hJ] at hh
      exact hh
    apply hTwo x
    calc
      x + x = -x + x := congrArg (fun y => y + x) hneg.symm
      _ = 0 := neg_add_cancel x
  intro x y hxy
  apply sub_eq_zero.mp
  apply hker (x - y)
  rw [map_sub, hxy, sub_self]

theorem power_injective (pi : AddMonoid.End A) (hpi : Function.Injective pi) (j : ℕ) :
    Function.Injective (pi ^ j : AddMonoid.End A) := by
  induction j with
  | zero => exact fun _ _ h => h
  | succ j ih =>
    rw [pow_succ]
    exact ih.comp hpi

def affineShell (pi : AddMonoid.End A) {m : ℕ} (rep : Fin m → A)
    (j : ℕ) (q : Fin m) : Set A :=
  Set.range (fun z => (pi ^ j) (rep q + pi z))

/-- The pi-adic shells cover every vector that is not twice another vector.
This is a rank-preserving replacement for enumerating a large gluing quotient. -/
theorem ramified_shell_cover (pi : AddMonoid.End A) (n m : ℕ) (rep : Fin m → A)
    (hdeep : ∀ x ∈ layer pi n, ∃ y, x = y + y)
    (hrep : ∀ y : A, y ∉ Set.range pi → ∃ q z, y = rep q + pi z)
    {x : A} (hx : ¬ ∃ y, x = y + y) :
    ∃ j : Fin n, ∃ q : Fin m, x ∈ affineShell pi rep j.val q := by
  have hstart : x ∈ layer pi 0 := ⟨x, rfl⟩
  have hstop : x ∉ layer pi n := fun h => hx (hdeep x h)
  obtain ⟨j, hj, ⟨y, hy⟩, hout⟩ := exists_layer_exit (layer pi) n hstart hstop
  have hyout : y ∉ Set.range pi := by
    rintro ⟨z, hz⟩
    apply hout
    refine ⟨z, ?_⟩
    rw [pow_succ]
    change (pi ^ j) (pi z) = x
    rw [hz]
    exact hy
  obtain ⟨q, z, hz⟩ := hrep y hyout
  exact ⟨⟨j, hj⟩, q, z, by simpa [hz] using hy⟩

theorem affineShell_excludes_zero (pi : AddMonoid.End A) (hpi : Function.Injective pi)
    {m : ℕ} (rep : Fin m → A) (hrep : ∀ q, rep q ∉ Set.range pi)
    (j : ℕ) (q : Fin m) : (0 : A) ∉ affineShell pi rep j q := by
  rintro ⟨z, hz⟩
  have hzero : (pi ^ j) (rep q + pi z) = (pi ^ j) 0 := by simpa using hz
  have he := power_injective pi hpi j hzero
  apply hrep q
  refine ⟨-z, ?_⟩
  rw [map_neg]
  exact (eq_neg_of_add_eq_zero_left he).symm

structure IntegralEnergy (A : Type*) [AddCommGroup A] where
  value : A → ℕ
  at_zero : value 0 = 0
  positive : ∀ x, x ≠ 0 → 0 < value x
  double : ∀ x, value (x + x) = 4 * value x

namespace IntegralEnergy

variable (E : IntegralEnergy A)

def IsShortest (v : A) : Prop := v ≠ 0 ∧ ∀ w, w ≠ 0 → E.value v ≤ E.value w

/-- Well-ordering proves mathematical existence only; it is not an efficient algorithm. -/
theorem exists_shortest (hne : ∃ x : A, x ≠ 0) : ∃ v, E.IsShortest v := by
  classical
  let P : ℕ → Prop := fun m => ∃ x : A, x ≠ 0 ∧ E.value x = m
  have hp : ∃ m, P m := by
    obtain ⟨x, hx⟩ := hne
    exact ⟨E.value x, x, hx, rfl⟩
  obtain ⟨v, hv, hval⟩ := Nat.find_spec hp
  refine ⟨v, hv, ?_⟩
  intro w hw
  rw [hval]
  exact Nat.find_min' hp ⟨w, hw, rfl⟩

theorem shortest_not_double {v : A} (hv : E.IsShortest v) :
    ¬ ∃ w, v = w + w := by
  rintro ⟨w, rfl⟩
  have hw : w ≠ 0 := by
    intro h
    exact hv.1 (by simp [h])
  have hmin := hv.2 w hw
  rw [E.double] at hmin
  have hpos := E.positive w hw
  omega

end IntegralEnergy

/-- A finite family of affine shells, plus exact minimizers for those shells.
The `minimum` field specifies the unresolved oracle and claims no runtime. -/
structure ShellOracle (E : IntegralEnergy A) (n m : ℕ) where
  shell : Fin n → Fin m → Set A
  cover : ∀ x, x ≠ 0 → (¬ ∃ w, x = w + w) → ∃ j q, x ∈ shell j q
  excludes_zero : ∀ j q, (0 : A) ∉ shell j q
  solve : Fin n → Fin m → A
  sound : ∀ j q, solve j q ∈ shell j q
  minimum : ∀ j q x, x ∈ shell j q → E.value (solve j q) ≤ E.value x

/-- Correctness of the finite oracle reduction, for arbitrary integral metrics. -/
theorem shortest_from_shell_oracle (E : IntegralEnergy A) (n m : ℕ)
    (O : ShellOracle E n m) (hne : ∃ x : A, x ≠ 0) :
    ∃ j q, E.IsShortest (O.solve j q) := by
  obtain ⟨v, hv⟩ := E.exists_shortest hne
  obtain ⟨j, q, hmem⟩ := O.cover v hv.1 (E.shortest_not_double hv)
  refine ⟨j, q, ?_, ?_⟩
  · intro h
    have hs := O.sound j q
    rw [h] at hs
    exact O.excludes_zero j q hs
  · intro w hw
    exact (O.minimum j q v hmem).trans (hv.2 w hw)

/-- All remaining optimization is isolated in an exact affine-coset solver.
No metric orthogonality, principal-ideal promise, or ring-rank increase is used. -/
theorem exact_svp_from_affine_cosets (E : IntegralEnergy A)
    (pi : AddMonoid.End A) (hpi : Function.Injective pi)
    (n m : ℕ) (rep : Fin m → A)
    (hdeep : ∀ x ∈ layer pi n, ∃ y, x = y + y)
    (hrepComplete : ∀ y : A, y ∉ Set.range pi → ∃ q z, y = rep q + pi z)
    (hrepNonzero : ∀ q, rep q ∉ Set.range pi)
    (solve : Fin n → Fin m → A)
    (hsolve : ∀ j q z,
      E.value ((pi ^ j.val) (rep q + pi (solve j q))) ≤
      E.value ((pi ^ j.val) (rep q + pi z)))
    (hne : ∃ x : A, x ≠ 0) :
    ∃ j q, E.IsShortest ((pi ^ j.val) (rep q + pi (solve j q))) := by
  let O : ShellOracle E n m := {
    shell := fun j q => affineShell pi rep j.val q
    cover := fun x _ hx => ramified_shell_cover pi n m rep hdeep hrepComplete hx
    excludes_zero := fun j q => affineShell_excludes_zero pi hpi rep hrepNonzero j.val q
    solve := fun j q => (pi ^ j.val) (rep q + pi (solve j q))
    sound := fun j q => ⟨solve j q, rfl⟩
    minimum := by
      intro j q x hx
      obtain ⟨z, rfl⟩ := hx
      exact hsolve j q z
  }
  exact shortest_from_shell_oracle E n m O hne

/-- Quantum assembly needs only one optimal output, not simultaneous correctness
of every coset call. Every decoded affine output is a valid nonzero lattice vector. -/
theorem best_from_one_optimal (E : IntegralEnergy A) {I : Type*} (candidate : I → A)
    (hsafe : ∀ i, candidate i ≠ 0) {good best : I}
    (hgood : E.IsShortest (candidate good))
    (hbest : ∀ i, E.value (candidate best) ≤ E.value (candidate i)) :
    E.IsShortest (candidate best) := by
  refine ⟨hsafe best, ?_⟩
  intro w hw
  exact (hbest good).trans (hgood.2 w hw)

end Rumor.Ramified
