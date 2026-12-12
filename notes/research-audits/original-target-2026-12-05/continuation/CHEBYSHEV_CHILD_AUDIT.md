# The Chebyshev child at squared determinant ratio two

Let \(n=md\) be dyadic, \(a=A/B\in(2\cos(\pi/n),2)\), \(Z=X^m\), \(D=1-Z\), and \(a_m=2T_m(a/2)\). In the lower field \(E=\mathbb Q(Z)\) the relative norm metric is
\[
 W=\frac{a_m-Z-Z^{-1}}{2-Z-Z^{-1}}.
\]
Indeed the polynomial identity obtained by multiplying \(a-X-X^{-1}\) over the \(m\) lifts gives \(a_m-Z-Z^{-1}\); its specialization at \(a=2\) gives the denominator. Both sides are positive at the relevant embeddings and \(W\le1\). Every parent through normalized squared cap 2 has some interleaved **integral** difference block \(y\in R_d\) through \(q_W(y)\le2/m\). The child list in the folding theorem includes higher shells. [Norm-fold algorithm](../../../CRITICAL_BAND_NORM_FOLDING.md)

The inverse difference \(x=y/(1-Z)\) lies in \(D^{-1}R_d\), a union of two cosets of \(R_d\). Since \(1/D=(1+Z+\cdots+Z^{d-1})/2\), its nonintegral coset has all coefficients in \(\mathbb Z+1/2\). The child cost is
\[
 q_W(y)=q_0(y)-(2-a_m)q_0(x).
\]
The sharp denominator bound gives \(q_0(x)\ge d/4\) on the fractional coset, sharp there. This lower bound on a term with **negative** coefficient in the displayed energy cannot discard that coset. The child's width-one Gram on \(x\) has exponentially small relative spectral floor in the critical regime. A root-shell formula in coefficient norm therefore does not price this child. Only the *sum* of the coefficient sums of all parent difference blocks is even. That one congruence allows odd individual blocks. [Denominator theorem](../../../SHARP_DENOMINATOR_ENERGY_GAP.md)

## Finite witnesses above the trace radius

Here \(m=4\). Put \(s_d=2T_{d/2}(a_m/2)\). Directly multiplying over all \(Z^d=-1\) gives \(g_W=(s_d^2/4)^{1/d}\) in squared units. The results below can thus be checked by rational arithmetic and integer powers. Decimal entries are rounded and use \(B\) only through \(a=A/B\).

| Parent \(n\), ratio \(a\) | Child coefficients \(y\) | parity | \(q_0(x)\) | \(q_W(y)\) | \(q_W(y)/g_W\) | \((1/2)/g_W\) |
|---|---|---|---:|---:|---:|---:|
| 16, 503/256 | (1,0,0,0) | odd | 1 | .461873 | 1.76426 | 1.90989 |
| 32, 1662/835 | (1,1,1,1,0,0,0,−1) | odd | 30 | .456062 | 1.80647 | 1.98051 |
| 32, 1662/835 | (2,2,2,2,1,0,−1,−2) | even | 142 | .492028 | 1.94893 | 1.98051 |

For a direct certificate, set \(b=a^4-4a^2+2\). Compute \(q=\sum_i y_i^2-(2-b)q_0(x)\) using the table's \(q_0(x)\), obtained by half-integral antiperiodic prefix sums. Start the recurrence at \(s=b\) and apply \(s\leftarrow s^2-2\) exactly \(\log_2(d/2)\) times. In all three rows,
\[
 0<q<1/2,\qquad q^d>(7/4)^d s^2/4,\qquad
 (1/2)^d<2^d s^2/4.
\]
Thus both parity classes can contain affordable child words outside even a \(1.75g_W\) list. A complete \(c_0g_W\) list need not contain the \(2/m\) ball. These finite input ratios were selected to exhibit the issue; they are not a proof that a particular asymptotic parent minimum requires one of these individual words. The independent parent reconstruction check directly tests the latter type of failure for the child integrality restriction.

## Why shell-count and small-coordinate arguments stop

For any growing \(d\), a nonzero \(y\) in a four-block child through cap \(1/2\) must in fact have exponentially large coefficient energy. For the first-harmonic plane \(U\) put \(e=\|(I-P_U)y\|^2\). The spectral gap gives \(e\le (1/2)/(1-\lambda_1/\lambda_3)=9/16+O(d^{-2})\), where \(\lambda_j=2-2\cos(j\pi/d)\). The unnormalized Fourier evaluations of \(y\) have squared sum \(d q_0(y)\). Their product has absolute value at least one by integrality and irreducibility. The first pair contributes at most \(d q_0(y)/2\) to this absolute product. The geometric mean estimate on the other \(d-2\) embeddings gives
\[
 q_0(y)\ge \frac2d\left(\frac{d-2}{de}\right)^{(d-2)/2}
          \ge \frac{(4/3)^{d-O(1)}}{d}.
\]
This rules out obtaining a nonzero child by enumerating an integral coefficient ball of polylogarithmic energy. It does not establish existence of such a child in a particular asymptotic family. The same Fourier norm obstruction underlies the earlier interval criterion. [First-harmonic argument](../../../ACOUSTIC_FIRST_SHELL.md)

For \(m=4\), \(K=B/(A-2B\cos(\pi/n))=2^{n/4+O(1)}\) gives a folded cap ratio tending to two. The rank-one trace algorithm applies to a fixed ratio below \(1.73345845\). Its shifted version requires a rational cap in the Hermitian-value ideal and reaches 1.7342. Rank-one semistability and reverse Minkowski give a quasipolynomial **cardinality** bound through this constant-ratio radius. The known general list construction at that larger radius still calls ordinary Voronoi preprocessing, exponential in the block degree. The fixed-ratio rule proves the earlier \(\alpha<0.22420665\ldots\) quantum range. The reviewed results furnish no quasipolynomial pricing of the child through ratio two. This leaves the four-block proposal at \(\alpha=1/4\) open. [Trace theorem](../../../TRACE_BOUND_EXACT_SVP.md) · [Shifted theorem](../../../SHIFTED_TRACE_BOUND_EXACT_SVP.md) · [Existing quantum and classical ranges](CRITICAL_BAND_QUANTUM_RANGE.md)

## Why the slightly stronger shifted theorem does not apply on the binary rail

Let `B` and `m` be powers of two, `A` odd, and `C=B^(n/2) Ψ_n(A/B)`. The integer recurrence `C_j=A C_(j−1)−B²C_(j−2)`, starting at `2,A`, shows that `C` is odd when `B` is even. Since `N_E(W)=C²/(4B^n)`, the rational child cap `T=2/m` satisfies
\[
                 N_E(T/W)=\frac{(2/m)^d\,4B^n}{C^2}.
\]
If `C>1`, this is not an integer: its numerator has no odd prime factor. Thus `T/W` is not an algebraic integer, and `T` is not in the Hermitian-value ideal `W O_(E+)`. Scaling both the metric and cutoff does not repair the failed membership. The shifted theorem's `1.7342` threshold therefore cannot replace `c₀` here without a new argument.

On the protected rail `B=2^n`, `1≤A−Bβ₁<3`, and `n≥4`, the derivative bound `Ψ_n(a)≥Ψ_n'(β₁)(a−β₁)` gives `C≥B^(n/2−1)n/(2sin(π/n))>1`. These hypotheses include the large binary benchmark. This obstruction concerns the *specified* cap in the shifted theorem; it does not preclude another cap or a new nonrational-shift method.

