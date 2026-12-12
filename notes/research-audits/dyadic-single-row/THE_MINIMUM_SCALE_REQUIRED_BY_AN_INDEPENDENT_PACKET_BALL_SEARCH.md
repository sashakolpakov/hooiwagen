# The minimum scale required by a search in independent projected packets

The complete-ball search with small Fourier weights can use the full marked Gram to choose its scalar chart. There is a constraint on **every** such choice. Let \(I\) be any unary dyadic ideal lattice with its original positive invariant metric, \(g(I)\) its squared determinant scale, and \(T\) a physical origin cap. In the notation of the [complete-ball search](FINDING_HIDDEN_PACKETS_AND_SEARCHING_THROUGH_SMALL_FOURIER_WEIGHTS.md), choose any chart \(u\), lower field of degree \(b\), and let \(P\) be the actual coefficient projection of \(I/u\), \(h=\operatorname{Tr}_{K/E}(\alpha u\bar u)/[K:E]\), \(\gamma=T/\mu(P,q_h)\). Write \(B\) for its lower-tail loss at threshold \(1/2\), and \(J=[uPR:I]\) for the index in the module with independently chosen packet coordinates. Then
\[
              \frac{T}{g(I)} J^{2/n}
                     \ \le\ \gamma\,\gamma_b\,2^{1+B/n},
\]
where \(\gamma_b\le b\) is the ordinary Hermite constant in squared-length normalization. The bound uses the exact index and holds for arbitrary fractional ideals, real-weight distortions allowed by the source metric, and input-dependent gauges. The support and list theorems use this same physical \(T\) and packet minimum.

Indeed all packet projections coincide, so \(I\subseteq uPR\). The relative power basis identifies \(PR\) with the direct sum of the \(m=n/b\) copies of \(P\). In the coefficient metric its squared determinant scale is therefore the coefficient scale of \(P\). Weighting in the upper field by \(H=\alpha u\bar u\) multiplies it by \(\operatorname{GM}_K H\); weighting downstairs by \(h\) multiplies it by \(\operatorname{GM}_E h\). Since taking the sublattice \(I\) contributes \(J^{2/n}\), one obtains
\[
      g(I)=J^{2/n}\,g(P,q_h)\,\operatorname{GM}_K(H/h).
\]
At each embedding the ratio \(\lambda_v=H_v/h_{v|E}\) is at least \(2^{-1-s_v}\), where \(s_v=\max(0,\lceil\log_2(1/(2\lambda_v))\rceil)\). Their sum is \(B\). Multiply the bounds and apply \(\mu(P,q_h)\le\gamma_b g(P,q_h)\) to obtain the assertion.

For a cap containing a first, the sufficient exponent \(B+(1+\gamma)(b+\log(2n))\) of that search is at least \(\mu(I)/(4g(I))\). For \(B\le n\) this follows from the displayed inequality and \(J\ge1\). For \(B>n\) use \(\mu(I)\le n g(I)\). In particular on canonical unary examples with \(\mu(I)/g(I)=\Omega(n)\), no choice of chart or degree can make these sufficient parameters quasipolynomial. This concerns the parameter certificate and its use of the projected packet minimum. Stronger original lower bounds for the possible *joint* packet tuples could change the search cost. [Canonical examples of linear normalized minimum](../../IDEAL_CLASS_MINIMUM.md) · [Related limitations of separate lower-field measurements](SEPARATE_SUBFIELD_IMAGE_MINIMA_ON_CANONICAL_UNITARY_IDEALS.md)
