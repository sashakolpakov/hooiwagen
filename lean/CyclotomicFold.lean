import Mathlib.Tactic.Ring

/-! Integral scalar folds. Explicit conjugate variables make the algebra
applicable to any commutative ring carrying the indicated norm identities. -/

namespace Rumor.CyclotomicFold

variable {R : Type*} [CommRing R]

def fold (gamma gammaBar : R) (p : R × R) : R × R :=
  (p.1 - gammaBar * p.2, gamma * p.1 + p.2)

/-- The enlarged Hadamard identity before taking an embedding trace. -/
theorem fold_norm_identity (gamma gammaBar M w wBar z zBar : R)
    (hnorm : gamma * gammaBar = M - 1) :
    (w - gammaBar * z) * (wBar - gamma * zBar) +
      (gamma * w + z) * (gammaBar * wBar + zBar) = M * (w * wBar + z * zBar) := by
  calc
    _ = (gamma * gammaBar + 1) * (w * wBar + z * zBar) := by ring
    _ = _ := by rw [hnorm]; ring

theorem inverse_first_numerator (gamma gammaBar M : R)
    (hnorm : gamma * gammaBar = M - 1) (p : R × R) :
    (fold gamma gammaBar p).1 + gammaBar * (fold gamma gammaBar p).2 = M * p.1 := by
  simp only [fold]
  calc
    _ = (gamma * gammaBar + 1) * p.1 := by ring
    _ = _ := by rw [hnorm]; ring

theorem inverse_second_numerator (gamma gammaBar M : R)
    (hnorm : gamma * gammaBar = M - 1) (p : R × R) :
    (fold gamma gammaBar p).2 - gamma * (fold gamma gammaBar p).1 = M * p.2 := by
  simp only [fold]
  calc
    _ = (gamma * gammaBar + 1) * p.2 := by ring
    _ = _ := by rw [hnorm]; ring

/-- If `H = gamma + M * P`, every folded point satisfies the graph congruence. -/
theorem fold_graph_remainder (gamma gammaBar M H P : R)
    (hnorm : gamma * gammaBar = M - 1) (hH : H = gamma + M * P) (p : R × R) :
    (fold gamma gammaBar p).2 - H * (fold gamma gammaBar p).1 =
      M * (p.2 - P * (fold gamma gammaBar p).1) := by
  calc
    _ = ((fold gamma gammaBar p).2 - gamma * (fold gamma gammaBar p).1) -
        M * P * (fold gamma gammaBar p).1 := by rw [hH]; ring
    _ = _ := by rw [inverse_second_numerator gamma gammaBar M hnorm p]; ring

/-- Exact image, with an integral inverse constructed from a divisibility witness.
No division by `M` in the coefficient ring is assumed. -/
theorem fold_image_iff_graph (gamma gammaBar M H P x e : R)
    (hnorm : gamma * gammaBar = M - 1) (hH : H = gamma + M * P) :
    (∃ p : R × R, fold gamma gammaBar p = (x, e)) ↔ M ∣ e - H * x := by
  constructor
  · rintro ⟨p, hp⟩
    have hr := fold_graph_remainder gamma gammaBar M H P hnorm hH p
    rw [hp] at hr
    exact ⟨p.2 - P * x, hr⟩
  · rintro ⟨y, hy⟩
    let z := y + P * x
    let w := x + gammaBar * z
    have he : e = gamma * x + M * z := by
      calc
        e = (e - H * x) + H * x := by ring
        _ = M * y + H * x := by rw [hy]
        _ = _ := by rw [hH]; dsimp [z]; ring
    refine ⟨(w, z), ?_⟩
    apply Prod.ext
    · simp only [fold, w]
      ring
    · change gamma * w + z = e
      rw [he]
      calc
        _ = gamma * x + (gamma * gammaBar + 1) * z := by dsimp [w]; ring
        _ = _ := by rw [hnorm]; ring

/-- The inverse numerators give injectivity over a domain. -/
theorem fold_injective [IsDomain R] (gamma gammaBar M : R)
    (hnorm : gamma * gammaBar = M - 1) (hM : M ≠ 0) :
    Function.Injective (fold gamma gammaBar) := by
  intro p q hpq
  apply Prod.ext
  · apply mul_left_cancel₀ hM
    rw [← inverse_first_numerator gamma gammaBar M hnorm p,
      ← inverse_first_numerator gamma gammaBar M hnorm q, hpq]
  · apply mul_left_cancel₀ hM
    rw [← inverse_second_numerator gamma gammaBar M hnorm p,
      ← inverse_second_numerator gamma gammaBar M hnorm q, hpq]

/-- Thus the integral graph is actually a free two-generator image. -/
noncomputable def foldEquivGraph [IsDomain R] (gamma gammaBar M H P : R)
    (hnorm : gamma * gammaBar = M - 1) (hM : M ≠ 0) (hH : H = gamma + M * P) :
    (R × R) ≃ {p : R × R // M ∣ p.2 - H * p.1} :=
  Equiv.ofBijective
    (fun p => ⟨fold gamma gammaBar p,
      ⟨p.2 - P * (fold gamma gammaBar p).1,
        fold_graph_remainder gamma gammaBar M H P hnorm hH p⟩⟩)
    ⟨fun _ _ h => fold_injective gamma gammaBar M hnorm hM (congrArg Subtype.val h), by
      intro y
      obtain ⟨p, hp⟩ := (fold_image_iff_graph gamma gammaBar M H P y.val.1 y.val.2 hnorm hH).2 y.property
      exact ⟨p, Subtype.ext hp⟩⟩

/-- The same fold on arbitrary ring-coordinate vectors. -/
def foldCoordinates {ι : Type*} (gamma gammaBar : R)
    (p : (ι → R) × (ι → R)) : (ι → R) × (ι → R) :=
  (fun i => p.1 i - gammaBar * p.2 i, fun i => gamma * p.1 i + p.2 i)

/-- The graph-image equivalence also holds for dense operators `H,P`.
They need only satisfy the actual pointwise identity `H = gamma I + M P`. -/
theorem fold_coordinates_image_iff_graph {ι : Type*}
    (gamma gammaBar M : R) (H P : (ι → R) → ι → R) (x e : ι → R)
    (hnorm : gamma * gammaBar = M - 1)
    (hH : ∀ v i, H v i = gamma * v i + M * P v i) :
    (∃ p, foldCoordinates gamma gammaBar p = (x, e)) ↔
      ∃ y : ι → R, ∀ i, e i - H x i = M * y i := by
  constructor
  · rintro ⟨p, hp⟩
    have hfirst (i : ι) : p.1 i - gammaBar * p.2 i = x i :=
      congrFun (congrArg Prod.fst hp) i
    have hsecond (i : ι) : gamma * p.1 i + p.2 i = e i :=
      congrFun (congrArg Prod.snd hp) i
    refine ⟨fun i => p.2 i - P x i, ?_⟩
    intro i
    have hn := inverse_second_numerator gamma gammaBar M hnorm (p.1 i, p.2 i)
    change gamma * p.1 i + p.2 i - gamma * (p.1 i - gammaBar * p.2 i) = M * p.2 i at hn
    rw [hfirst i, hsecond i] at hn
    calc
      _ = (e i - gamma * x i) - M * P x i := by rw [hH]; ring
      _ = _ := by rw [hn]; ring
  · rintro ⟨y, hy⟩
    let z : ι → R := fun i => y i + P x i
    let w : ι → R := fun i => x i + gammaBar * z i
    have he (i : ι) : e i = gamma * x i + M * z i := by
      calc
        _ = (e i - H x i) + H x i := by ring
        _ = M * y i + H x i := by rw [hy i]
        _ = _ := by rw [hH]; dsimp [z]; ring
    refine ⟨(w, z), ?_⟩
    apply Prod.ext
    · funext i
      change w i - gammaBar * z i = x i
      dsimp [w]
      ring
    · funext i
      change gamma * w i + z i = e i
      rw [he i]
      calc
        _ = gamma * x i + (gamma * gammaBar + 1) * z i := by dsimp [w]; ring
        _ = _ := by rw [hnorm]; ring

theorem doubled_norm_factor (M : R) : (M - 1) * (M + 1) = M ^ 2 - 1 := by ring

/-- A norm `M-1` multiplied by a norm `M+1` gives the next `M^2-1` stage. -/
theorem norm_recursion (h hBar a aBar M : R)
    (hh : h * hBar = M - 1) (ha : a * aBar = M + 1) :
    (h * a) * (hBar * aBar) = M ^ 2 - 1 := by
  calc
    _ = (h * hBar) * (a * aBar) := by ring
    _ = (M - 1) * (M + 1) := by rw [hh, ha]
    _ = _ := doubled_norm_factor M

/-- The actual conjugate pair `a+i,a-i` supplies the `M+1` factor. -/
theorem norm_recursion_with_i (h hBar a i M : R)
    (hh : h * hBar = M - 1) (ha : a ^ 2 = M) (hi : i ^ 2 = -1) :
    (h * (a + i)) * (hBar * (a - i)) = M ^ 2 - 1 := by
  apply norm_recursion h hBar (a + i) (a - i) M hh
  calc
    _ = a ^ 2 - i ^ 2 := by ring
    _ = _ := by rw [ha, hi]; ring

#print axioms fold_norm_identity
#print axioms inverse_first_numerator
#print axioms fold_image_iff_graph
#print axioms fold_injective
#print axioms foldEquivGraph
#print axioms fold_coordinates_image_iff_graph
#print axioms norm_recursion_with_i

end Rumor.CyclotomicFold
