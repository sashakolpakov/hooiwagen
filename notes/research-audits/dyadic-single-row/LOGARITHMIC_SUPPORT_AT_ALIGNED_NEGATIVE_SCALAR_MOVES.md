# A logarithmic support lower bound for the critical multiplier of a scalar tower

Fix bottom degree \(b=8\) and take the actual module \(R=\mathbb Z[\xi]\), where \(\xi=e^{\pi i/n}\), \(n=b2^h\). The bottom lattice is \(O_{\mathbb Q(\xi^{n/b})}\) in coefficient norm, of squared minimum one. Put \(m_i=n/2^i\), \(X_i=\xi^{2^i}\) and
\[
 p_i=m_i(\log_2 m_i)^2,\qquad A_i=2p_i+1,\qquad 0\le i<h.
\]
These are primitive, polynomial-height scalar moves of strictly positive weight \(A_i-p_i(X_i+X_i^{-1})\). After harmless common scaling the physical metric is the normalized trace with weight
\[
       W=\prod_i (a_i+|1-X_i|^2),\qquad a_i=1/p_i.
\]
At \(a_i=0\) the multiplier that gives the ordinary coefficient norm is \(F=\prod_i(1-X_i)\). In this example every actual physical shortest vector \(x\) has at least \(c\log n\) nonzero ordinary coefficients in \(Fx\), for an absolute \(c>0\) and sufficiently large \(n\). This also forces logarithmically many occupied bottom packets since \(b\) is fixed. Meanwhile the sum \(\sum_i(m_i/b)a_i\) stays bounded by the convergent series \(\sum_{j\ge1}j^{-2}/b\). Thus a degree-linear error budget alone does not yield a fixed-radius or fixed-support search using this multiplier for arbitrary signs. A different choice of unit or a different optimizer can change the conclusion. [Hidden scalar towers and their physical metric](HIDDEN_SCALAR_MOVES_AND_MIXED_SHORTEST_WORDS_IN_TENSOR_SECTIONS.md) · [A positive aligned family with an all-scale solver](MATCHED_CHEBYSHEV_MOVES_AND_TWO_SPARSE_TENSOR_SECTIONS.md)

## Several embeddings at once

Set \(M=\log_2 n\). At the embedding \(\xi\mapsto\xi^k\), \(k\) odd and positive, the change of variables \(y=Fx\) gives the exact multiplier
\[
 R_k=\prod_i\left(1+\frac{1}{p_i|1-X_i^k|^2}\right)
\]
on \(|y(\xi^k)|^2\). For \(k\le M\) and \(0\le i<\lfloor M/2\rfloor\), use \(|1-X_i^k|\le\pi k/m_i\) to lower bound the fraction by \(2^{M/2}/(\pi^2 M^4)\). For sufficiently large \(M\) this exceeds \(2^{M/3}\). These indices occur among the \(h=M-3\) levels. The remaining factors exceed one, so \(R_k\ge2^{M^2/7}\) at every such odd \(k\).

Write \(y=\sum_{a\in S}c_a\xi^a\) in the original power basis, with nonzero integers \(c_a\), \(S\subseteq[0,n-1]\), \(s=|S|\). At odd sites \(k=1,3,\ldots,2s-1\), the evaluations are the \(s\) Vandermonde moments of \(c_a\xi^a\) at the distinct nodes \(\omega_a=\xi^{2a}\). For any \(a_0\in S\), the coefficients of
\[
       \prod_{a\ne a_0}\frac{Z-\omega_a}{\omega_{a_0}-\omega_a}
\]
give a linear combination of these moments equal to \(c_{a_0}\xi^{a_0}\). Node separation is at least \(2\sin(\pi/n)\ge4/n\). The sum of the absolute coefficients of the displayed polynomial is at most \((n/2)^{s-1}\). Thus at one of these sites \(|y(\xi^k)|\ge(2/n)^{s-1}\), independently of the numerical sizes of its integer coefficients.

If \(0<s\le M/256\), all those sites have \(k\le M\) and are actual embeddings. Keeping the single term at the obtained site in the physical trace gives
\[
       q_W(x)\ \ge\ n^{-1}\,2^{M^2/7}(2/n)^{2(s-1)}.
\]
This grows faster than \(Cn\) for every constant \(C\).

## An upper bound for a physical first

At level \(i\) put \(u_i=\exp(\operatorname{arcosh}(1+a_i/2))\). It satisfies \(a_i+|1-X_i|^2=u_i|1-u_i^{-1}X_i|^2\) and \(\log u_i\le\sqrt{a_i}\). The squared determinant scale on \(R\) for the product of the weights is
\[
     \operatorname{GM}(W)=\prod_i u_i(1+u_i^{-m_i})^{2/m_i}.
\]
The sums \(\sum_i\sqrt{a_i}\) and \(\sum_i1/m_i\) are bounded independently of \(n\), since the \(m_i\) run through successive doublings above \(b\). The determinant scale is therefore at most an absolute constant. Minkowski's cube bound in the physical Euclidean lattice gives \(\mu(W)\le n\operatorname{GM}(W)\). Comparing with the preceding lower bound proves the support claim for **every** physical first. Multiplying the original form by \(\prod_i p_i\) preserves the set of minimizers.

The same conclusion holds for coordinates \(\widetilde y=vFx\) with any integral unit \(v\) satisfying \(\log\max_\sigma|\sigma v|=o((\log n)^2)\). The sparse Vandermonde estimate applies to \(\widetilde y\), while the physical multiplier at \(k\) is \(R_k/|\sigma_k v|^2\). The extra loss does not consume the quadratic logarithmic exponent. This calculation detects failure of constant support for the indicated actual image search; it leaves open algorithms that price logarithmic supports, units with larger values at the affected sites, and representations using other integral scalar multipliers.
