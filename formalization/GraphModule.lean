import Mathlib.LinearAlgebra.Prod
import Mathlib.LinearAlgebra.Span.Basic

/-!
Algebraic graph part of TRACE_NORM_LIFT.md. This works for an arbitrary
module, including a nonfree module over a cyclotomic ring. No metric,
determinant optimizer, or quantum running-time theorem is assumed here.
-/

namespace Rumor.GraphModule

variable {R L : Type*} [CommRing R] [AddCommGroup L] [Module R L]

def graphMap (v : L) : R →ₗ[R] L × R where
  toFun t := (t • v, t)
  map_add' a b := by ext <;> simp [add_smul]
  map_smul' a b := by ext <;> simp [mul_smul]

def graph (v : L) : Submodule R (L × R) := (graphMap v).range

theorem mem_graph (v : L) (p : L × R) :
    p ∈ graph v ↔ p.1 = p.2 • v := by
  change (∃ t, (t • v, t) = p) ↔ _
  constructor
  · rintro ⟨t, ht⟩
    have hlast : t = p.2 := congrArg Prod.snd ht
    simpa [hlast] using (congrArg Prod.fst ht).symm
  · intro hp
    exact ⟨p.2, Prod.ext hp.symm rfl⟩

def affineModule (M : Submodule R L) (δ : L) : Submodule R (L × R) where
  carrier := {p | p.1 - p.2 • δ ∈ M}
  zero_mem' := by simp
  add_mem' := by
    intro p q hp hq
    change p.1 + q.1 - (p.2 + q.2) • δ ∈ M
    simpa only [add_smul, add_sub_add_comm] using M.add_mem hp hq
  smul_mem' := by
    intro a p hp
    change a • p.1 - (a * p.2) • δ ∈ M
    rw [mul_smul, ← smul_sub]
    exact M.smul_mem a hp

theorem graph_le_affine_iff (M : Submodule R L) (δ v : L) :
    graph v ≤ affineModule M δ ↔ v - δ ∈ M := by
  constructor
  · intro h
    have hv : (v, (1 : R)) ∈ graph v := (mem_graph v _).mpr (by simp)
    have hm := h hv
    change v - (1 : R) • δ ∈ M at hm
    simpa using hm
  · intro h p hp
    change p.1 - p.2 • δ ∈ M
    rw [(mem_graph v p).mp hp, ← smul_sub]
    exact M.smul_mem _ h

theorem graph_injective : Function.Injective (graph (R := R) (L := L)) := by
  intro v w h
  have hv : (v, (1 : R)) ∈ graph w := by
    rw [← h]
    exact (mem_graph v _).mpr (by simp)
  simpa using (mem_graph w _).mp hv

theorem graph_projection_bijective (v : L) :
    Function.Bijective (fun w : graph (R := R) v => w.1.2) := by
  constructor
  · intro p q h
    apply Subtype.ext
    apply Prod.ext
    · have hp := (mem_graph v p.1).mp p.2
      have hq := (mem_graph v q.1).mp q.2
      exact hp.trans ((congrArg (fun t : R => t • v) h).trans hq.symm)
    · exact h
  · intro t
    exact ⟨⟨(t • v, t), (mem_graph v _).mpr rfl⟩, rfl⟩

/-- The preimage of one under a bijective last projection supplies the
unique generator `(v, 1)`. No shortest-generator oracle is involved. -/
theorem graph_of_projection (W : Submodule R (L × R))
    (h : Function.Bijective (fun w : W => w.1.2)) :
    ∃! v : L, W = graph v := by
  obtain ⟨w, hw⟩ := h.2 1
  change w.1.2 = 1 at hw
  let v : L := w.1.1
  have hW : W = graph v := by
    ext p
    constructor
    · intro hp
      have heq : (⟨p, hp⟩ : W) = p.2 • w := by
        apply h.1
        change p.2 = p.2 * w.1.2
        rw [hw, mul_one]
      apply (mem_graph v p).mpr
      exact congrArg (fun u : W => u.1.1) heq
    · intro hp
      have hfirst := (mem_graph v p).mp hp
      have heq : p = p.2 • w.1 := by
        apply Prod.ext
        · exact hfirst
        · change p.2 = p.2 * w.1.2
          rw [hw, mul_one]
      rw [heq]
      exact W.smul_mem _ w.2
  refine ⟨v, hW, ?_⟩
  intro v' hv'
  exact graph_injective (hv'.symm.trans hW)

end Rumor.GraphModule
