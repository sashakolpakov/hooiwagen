# What the nonrational shift adds, and what it does not

The [nonrational-shift proof](../../../NONRATIONAL_SHIFTED_TRACE.md) passes two independent reads and a separate higher-precision numerical replay. It extends the trace certificate by acquiring an algebraic shift in the Hermitian-value ideal. It does not presently extend the critical-band range by that shift.

For `ν=αN_(K/K+)(I)` and squared determinant scale `g=N(ν)^(2/n)`, give a rational cap `T` with `T/g≤1.7342`. A sufficient, exactly checkable certificate is a real-field element `w∈ν` with
\[
 \left(\operatorname{av}_{\sigma}(\sigma(w)/T-1)^2\right)^{1/2}
                  \le1/30000.
\]
The shift need not be supplied. In the canonical coefficient metric on `νO_K`, its distance from the rational target `T` is at most `T/30000<0.49g`. The existing B(c) algorithm therefore recovers the unique nearby ideal element. Realness, ideal membership and the rational squared-trace test can all be checked exactly. The finite cap grid in the primary note removes the supplied cap under its stronger `10^(-5)` promise. At its top endpoint the final rounded cap remains above the integer minimum; no endpoint is lost.

For every eligible value `b≠w`, the ideal `(b−w)/ν` is integral and nonzero. This supplies the geometric-mean lower bound in the evaluation estimate. Multiplication by the shifted polynomial at each embedding gives a rational global Gram after field trace; algebraic conjugates are not rounded in the algorithm. The exceptional value `b=w` is tested separately. The resulting negative determinant bound justifies all-ball completeness, subject to the same bounded-error quantum subroutine as the prior trace proof.

The [independent 256-bit computation](nonrational-laguerre-audit/README.md) checked all 403,202 tridiagonal pivots, with a second computation of the factorial term. The recorded shift-one bound at `c=1.7342` is negative, while the shift-two bound is positive. All asserted intervals passed, with no timeout. These are classical numerical certificates for the proof, not quantum executions. [Full interval output](../../../../code/research-audits/original-target-2026-12-05/continuation/nonrational-laguerre-audit/results.json)

For the four-block child, the physically available shift `w=W` has normalized conjugates near two. The exact mean deviation is at most `2π²/n`. The certified Lipschitz bound and positive determinant value at two prove that this particular finite-parameter sufficient certificate fails at every dyadic parent degree `n≥4096` once the cutoff ratio is at least the original unshifted threshold. This does not rule out another shift, a smaller volume estimate, or other polynomial spaces. The [slightly better critical-band exponent](TRACE_CONSTANT_PARAMETER_AUDIT.md) instead comes from optimizing the already established *unshifted* parameter.

The degree-64 example strictly enlarges the two previous determinant-ratio tests: its ratio exceeds even the optimized unshifted threshold, and the rational intersection of its value ideal excludes every cap allowed by the old rational-shift theorem. Its dyadic tower extensions, however, are orthogonal sums of a fixed-degree lattice. Existing hidden decomposition already gives a quasipolynomial algorithm for those examples. In the larger power basis the inherited lag is `n/64`; bandwidth one describes the base-degree profile. The example establishes separation of certificates, not the first fast algorithm for that family. [Existing decomposition route](../../../COMMENSURABLE_ORTHOGONAL_SVP.md)
