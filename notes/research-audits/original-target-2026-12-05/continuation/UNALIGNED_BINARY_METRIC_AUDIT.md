# The bounded-condition theorem does not need planted mark compatibility

The final corollary of [the matrix graph theorem](../../../SCALAR_GRAPH_CODE_SVP.md) passes an ordinary-lattice check. Suppose an unknown real coordinate identification gives `p Z^N ⊂ I ⊂ Z^N`, with positive metric operator `H`. The supplied integral isometry `J` preserves the physical metric and satisfies `J^n=-1`, `N=rn`. Initially neither the coordinate cube nor `H` need commute with `J` in this planted description.

Assume the fixed-slack condition
\[
 p(\sqrt\kappa-1/\sqrt\kappa)<1,
 \qquad\kappa=\lambda_{\max}(H)/\lambda_{\min}(H).
\]
The same finite scale grid and coupled Gram recover the native coefficient metric as a canonical graph term. Consequently that recovered metric is itself invariant under `J`. For binary `p=2`, the existing root algorithm and verified coefficient-ball enumeration give the whole shortest shell and all successive-minimum witnesses. The complexity is expected zero-error quantum quasipolynomial for fixed or polylogarithmic ring rank, with the rank dependence in [the source audit](BINARY_METRIC_RANK_COMPLEXITY.md). The code, hull, rate and axes are not supplied.

The point requiring a check is the graph separation before a compatible native scalar structure has been established. Set
\[
 A_s=H/s+sH^{-1}-2\rho I,\qquad m=\lambda_{\max}(A_s).
\]
Choose the parameters with `pm<sqrt(1-rho^2)`. The graph contains every pair from `p Z^N` and has induced metric `A_s/p`. Its quotient maps to the integral difference lattice `I+pI* ⊂ Z^N`, with metric `(1-rho^2) A_s^{-1}/p`.

After any proper canonical term contained in the graph has been removed, one of the independent doubled axes projects to a nonzero ordinary line. Its squared normalized covolume is at most `pm`; taking its saturation only decreases this bound. Thus the next canonical term has squared slope at most `pm`. If that term mapped nontrivially into the difference quotient, its image of rank `q` would project injectively onto some `q` integer coordinates. The image's squared normalized covolume is at least `(1-rho^2)/(pm)`. Semistability says that a quotient of the next canonical term has normalized covolume at most its slope, and orthogonal contraction cannot increase covolume. This contradicts the strict gap. Induction therefore acquires the entire graph, of ordinary rank `N`.

These statements use ordinary integer coordinates, not native field lanes. The coupled isometry in written primal/dual coordinates is `diag(J,J^{-t})`. Canonicity makes the graph invariant under it. If its written slope is `z=T u`, the recovered coefficient Gram is `G0=pT`; graph invariance gives `J^t G0 J=G0`. This is the missing compatibility, now a consequence rather than an extra hypothesis.

At `p=2`, an orthogonal hull-root frame supplies `2A ⊂ I ⊂ A`. The physical operator in that frame has the same spectral condition number. Every doubled frame axis has energy at most `4 lambda_max`, so all words through that cap have integral coefficient squared norm at most `4 kappa`. Exact enumeration and membership filtering are polynomial after the quantum acquisitions. Alternatively the verified primal/dual spans suffice. Earlier frame extraction was already priced; it is not a gap repaired here. [Existing frame construction](../../../BINARY_HULL_FRAME_RECOVERY.md) · [Two-span certificate](BINARY_GRAPH_ROOT_SPANS.md)

The mean/geometric-embedding and exceptional-spectrum refinements still use compatible native field structure. This ordinary argument alone does not remove that requirement from those stronger, nonuniform spectral promises. It also does not cover arbitrary deformations of every binary code lattice.
