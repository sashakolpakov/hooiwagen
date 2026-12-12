# Stack the discrepancy marks before choosing a guard

Fix a paid physical chart, its integer mismatch \(t\), and a fitted vector \(v(f,t)\) satisfying \(v(f,0)=f\). The affine version uses \(v(f,0)=(f,1)\). For degree \(d\), form
\[
 Z_d(f,t)=\bigl(v(f,t),t v(f,t),\ldots,t^d v(f,t)\bigr).
\]
Use the same marked mismatch tape to price the two rational matrices
\[
 C_d=\sum_f(1-t^2)Z_d Z_d^{\mathsf T},
 \qquad
 F_d=\sum_f t^2(t^2-1)Z_d Z_d^{\mathsf T}.
\]
The sums range over actual chart paths, including paths whose mismatch is nonzero. If the fitted vector uses raw degree \(b\), the largest raw orders are \(2b+2d+2\) and \(2b+2d+4\), respectively. The physical order is unchanged. For an \(r\)-component fitted vector each respective matrix has size \((d+1)r\). Repeated shifted features can be combined.

## One test covers every scalar guard of degree \(d\)

If \(C_d\) has a positive direction, collapse that direction to a scalar polynomial mark on the original chart. The signed leaf weight is \((1-t^2)\) times the square of this mark. Every genuinely positive scalar leaf has \(t=0\), so exact signed prefix descent returns its original integral word.

This test includes every guard
\[
 g_q(t)=(1-t^2)q(t)^2,\qquad \deg q\le d,\quad q(0)=1.
\]
For a fixed angular row \(a\), the corresponding direction of \(C_d\) has blocks \(q_j a\) for the coefficients \(q_j\) of \(q\). In particular the test includes every choice of \(d\) or fewer foreign mismatch values at which to make the penalty zero, using \(q(t)=\prod_{\alpha}(1-t/\alpha)\). It requires neither a scan through raw mismatch values nor a search for the roots. A general positive direction allows independent angular rows at different raw powers.

## One failed test gives simultaneous exact constraints

If \(C_d\preceq0\), the [penalized support argument](GUARDED_FOREIGN_SUPPORT_CUTS.md) applies to \(Z_d\). Every genuine path satisfies \(Z_d(f,0)=(f,0,\ldots,0)\in\operatorname{ran}F_d\). Restrict the rational kernel of \(F_d\) to its first \(r\) coordinates. These restricted rows give all linear equations for
\[
 S_d=\{u:(u,0,\ldots,0)\in\operatorname{ran}F_d\}.
\]
Saturate their physical solution space in the original lattice. With the constant included, intersect with last coordinate one to get actual affine equations.

The constraints incorporate every individual guard's support cut. Map the stacked space to its \(q\)-weighted block sum. This map sends \((u,0,\ldots,0)\) to \(u\); it sends each penalized foreign generator to \(q(t)v(f,t)\). Its image on \(\operatorname{ran}F_d\) is exactly the penalized span for \(g_q\). Hence \(S_d\) is contained in every such span. Projection onto earlier blocks also gives \(S_{d+1}\subseteq S_d\) when the chart and base fit are held fixed. A strict dimension loss can be charged to that chart. The dimension comparison can fail, and the argument supplies no bound on rebuilding unrelated charts.

The full operation is polynomial in the written graph size, the expanded marked dictionary and its bit lengths. If the number of distinct penalized mismatch values is at most \(d\), their annihilating product is included and every chart with a nonzero native mark gives a positive direction. The proof makes no assumption of an explicit or short list of those values.

## Exact native replay

The [replay](../code/experiments/stacked_guard_readout.py) acquires the full input chart bank at \(n=8,p=353,\omega=36,e=6\), cap 45. Thirty unstacked signed fits fail. With \(d=1\) and the same base fits, two stacked matrices give positive directions and return opposite genuine energy-six words. The computation pays 469 initial marked arc updates, 84 suffix arc updates and 24 prefix prices. An independent exact half join verifies the words against the full 16-word first shell. The replay uses only the stated input and chart rules before this audit.

At \(p=337,\omega=191,e=6\), the same declared cap and \(d=2\) leave all twelve failed charts without a positive stacked direction or a further support loss relative to their base penalized spans. This control distinguishes an acquired speedup on a real chart from a universal progress argument.
