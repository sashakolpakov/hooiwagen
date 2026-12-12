# Quadratic weights from separate child moments

Let two guarded physical path sets meet exactly when their keys agree. Write \(l_r,h_r\) for the multiplicities at key \(r\) and \(N_0=\sum_r l_rh_r\) for the number of genuine pairs. Choose a common rational feature column \(\phi(r)\in\mathbb Q^d\) with \(\|\phi(r)\|_2\ge1\) on genuine keys. Require evaluation on a named key and separate degree-two moments on each child, also after physical digit pins. This includes the cost of the original guards. Define the two positive semidefinite matrices

\[
      G_L=\sum_r l_r\phi(r)\phi(r)^{\mathsf T},\qquad
      G_R=\sum_r h_r\phi(r)\phi(r)^{\mathsf T}.
\]

Each entry uses just two written features. For example with small-modulus features on a fixed raw carry arm it suffices to price the product of two modulus counters. Different entries and children may use different transfers. No bound on the joint alphabet of the features is needed. On a native root split, equality of the two keys still includes the specified physical energy split and the original prime check. Charge all raw carry arms if the evaluation uses an integer lift.

## Learning the weights

Choose rational symmetric matrices \(M,N\) satisfying
\[
              \begin{pmatrix}M&I\\I&N\end{pmatrix}\succeq0 .
\]
Give left words weight \(w_L(r)=\phi(r)^{\mathsf T}M\phi(r)\) and right words weight \(w_R(r)=\phi(r)^{\mathsf T}N\phi(r)\). Both weights are nonnegative. On a genuine key the two-dimensional compression of the displayed matrix gives
\[
                w_L(r)w_R(r)\ \ge\ \|\phi(r)\|_2^4\ \ge\ 1 .
\]
The normalizers \(Z_L=\operatorname{Tr}(M G_L)\) and \(Z_R=\operatorname{Tr}(N G_R)\) and their pinned versions are therefore exact rational linear combinations of input moments. The logarithms of the weights are generally nonlinear functions of the full keys. Their partition sums require no expansion of an exponential of the features.

Let \(T=Z_LZ_R\). Minimize the certified upper bound \((Z_L+Z_R)/2\) by rational weak semidefinite optimization. Rescaling \(M\) by a positive scalar and \(N\) by its inverse preserves feasibility. Hence the infimum of this objective equals the infimum of \(\sqrt T\). Its value is
\[
                  F=\|G_L^{1/2}G_R^{1/2}\|_*
                   =\operatorname{Tr}\sqrt{G_L^{1/2}G_R G_L^{1/2}} .
\]
For positive definite \(G_L,G_R\), the block implies \(N\succeq M^{-1}\). After conjugating \(M\) by \(G_L^{1/2}\), use \(\operatorname{Tr}X+\operatorname{Tr}(X^{-1}B)\ge 2\operatorname{Tr}\sqrt B\) for \(B=G_L^{1/2}G_R G_L^{1/2}\). This inequality is the squared Frobenius norm of \(X^{1/2}-X^{-1/2}B^{1/2}\) after expansion, and equality is attained at \(X=B^{1/2}\). The formula extends to singular inputs by adding \(\delta I\) to each moment matrix and passing to the limit. For the lower bound, take any fixed feasible \(M,N\) and pass to the limit at that pair. This is the semidefinite fidelity variational formula applied to unnormalized moment matrices. [Watrous, Theorem 3.19](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=156)

There is a bit bound for producing **certified feasible** rational weights to within \(\epsilon\) of this infimum. The ridge changes \(F\) by at most
\[
 \sqrt{d\delta}\left(\sqrt{\operatorname{Tr}(G_R)+d\delta}
                           +\sqrt{\operatorname{Tr}(G_L)}\right).
\]
This follows by expanding the difference of the products of square roots and using \(\|AB\|_*\le\|A\|_F\|B\|_F\). For \(H\ge1+d+\operatorname{Tr}G_L+\operatorname{Tr}G_R\) take a positive rational \(\delta\le \min(1,\epsilon^2/(64dH))\). For the ridged objective without the factor \(1/2\), the feasible choice \(M=N=2I\) has value \(U-1\) for \(U=1+2\operatorname{Tr}(G_L+G_R+2\delta I)\). Restrict the objective to at most \(U\). Positivity and the ridge give an enclosing radius polynomial in \(d,U/\delta\), with a known interior ball of radius at least \(1/(8(1+U))\) at that strict feasible choice. Exact rational symmetric elimination gives a rational separator whenever the block is indefinite. Weak optimization with these radii takes polynomial bit time in the written matrices, \(d\), and \(\log(1/\epsilon)\). An approximate boundary point can be mixed with the strict feasible center using the separation tolerance and the radius bound to get exact feasibility with the same objective accuracy. Check its rational PSD block and both actual normalizers directly. An empty child is handled by its zero word count.

For comparison let \(S=\sum_r\sqrt{l_rh_r}\). Every admissible weight pair has \(\sqrt T\ge S\) by Cauchy–Schwarz and the genuine-key product bound, so \(F\ge S\). A sparse cross-feature matrix implies the complementary bound
\[
                  F^2\le d\,\operatorname{Tr}(G_LG_R)
                   =d\sum_{u,v}|\langle \phi(a(u)),\phi(c(v))\rangle|^2 .
\]
The middle expression is computed from the separate moments. It is a sufficient cost criterion when most exclusive features from the two sides have small inner products. The sharper objective \(F\) accounts for the singular-value distribution.

## Exact pruning and one-sided preparation

With fixed learned weights, the product \(T_\pi\) of the two restricted normalizers is additive over the children of any physical prefix \(\pi\). A genuine pair contributes at least one. Prune every prefix with \(T_\pi<1\) and verify the original conditions at leaves. At most \(T_\varnothing\) prefixes survive per depth. If \(T_\varnothing\) is quasipolynomial this gives exact enumeration and certified empty results, including when no individual named-key decoder is available. A fresh optimized upper bound on a prefix can also be used. The infimum under reoptimization is subadditive over the next digit because every child can use the parent weights.

For large true populations suppose a keyed decoder can uniformly unrank a named opposite fiber. Choose either direction fairly, draw a physical child word with the learned normalized weight, compute its key and call the opposite decoder. On a genuine pair with key \(r\) the proposal probability is
\[
           Q_r=\frac12\left(\frac{w_L(r)}{Z_Lh_r}
                       +\frac{w_R(r)}{Z_Rl_r}\right)
                \ \ge\ \frac{1}{\sqrt{T l_rh_r}} .
\]
For a known \(H_0\ge\max_{r:l_rh_r>0}\sqrt{l_rh_r}\), choose a rational \(\kappa\) between \(H_0\sqrt T\) and twice that quantity. Acceptance probability \(1/(\kappa Q_r)\) makes all accepted pairs uniform, with success probability \(N_0/\kappa\). Here \(H_0\) may use the first-shell light-fiber bound. The proposal and postselection probabilities are rational, derived from exact moments, exact local features and the named decoder. For coherent access to those counts, use conditional rotations and erase the direction by its computable two-component amplitude on every accepted pair. Precision and amplification are charged at the resulting success probability.

For a recursive implementation that only samples the sampled half and descends on the opposite target, the fair mean of the two negative log reveal probabilities is
\[
                   \frac12\log T-\frac12\log\big(w_L(r)w_R(r)\big)
                          \le \frac12\log T .
\]
Thus the sum of half log normalizers along a fair orientation chain bounds the mean negative log probability of any true word, plus the last conditional lift cost. Jensen's inequality lower bounds the true word's proposal probability by the exponential of the negative of that bound. Useful mass still requires small excess on a set of minimizing words.

The moment matrices also compute the two feature spans. Every genuine feature lies in their exact intersection. For a sign-vector feature map, independent coordinates on a \(k\)-dimensional intersection determine every feature in it, giving at most \(2^k\) candidate feature vectors. When the feature map is injective on the relevant keys with an affordable inverse, this is a direct key list. Otherwise the corresponding fibers must be separately priced.

## Independent Fourier coordinates on diffuse marginals

For a modular key let \(\phi_j(r)=e^{2\pi i t_j r/p}/\sqrt d\) with independent uniform frequencies \(t_j\). Use Hermitian moments to apply the same objective. On a child with \(N\) words and at most \(b\) words per label, let \(q_r\) be its normalized key probabilities. The matrix \(dG/N\) has unit diagonal. Every off-diagonal entry has expected squared magnitude \(\sum_r q_r^2\le b/N\), by finite character orthogonality. Hence
\[
       \mathbb E\|dG/N-I\|_F^2\le d(d-1)b/N .
\]
If both children have exponentially many words and polynomially bounded fibers, a quasipolynomial frequency bank gives \(dG_L/N_L\) and \(dG_R/N_R\) within \(o(1)\) of identity in operator norm with exponentially high probability. All subsets of the same bank inherit this bound after normalizing by their own dimension. For any such subset, \(F\ge(1-o(1))\sqrt{N_LN_R}\) by the minimum singular values of the two square roots. Independent Fourier coordinates on fixed diffuse marginals therefore give almost the original product normalizer even after optimizing the quadratic weights. Input-selected arithmetic features can have different moments.

## Exponential feature alphabet with two matches

Use \(m=s^2\) blocks, each with four sign bits. An integer key encodes all \(4m\) sign bits. Its rational unit feature vector is those signs divided by \(2s\). On the left use all \(2^m\) choices of an independent sign times \((1,1,1,1)\) in each block. On the right use independent signs times \((1,-1,1,-1)\). Give each side two further keys with every block equal to \((1,1,-1,-1)\) and its negative. There are two genuine pairs. Every individual sign marginal is uniform on both sides. The joint empirical feature alphabet is exponential, but moments are products of moments of at most two independent signs in the specified local paths.

The regular left and right feature spans are orthogonal, and the special feature line is orthogonal to both. Exact elimination of the moment matrices finds that line as their common span. If \(P_L,P_R\) project onto the remaining respective spans, then \(P_LP_R=0\). Set \(M=2^{-m}P_L+2^mP_R+(I-P_L-P_R)\) and \(N=M^{-1}\). Both normalizers equal three, so \(T=9\). The replay computes the moment matrices from the sign blocks, acquires the three subspaces by rational elimination and verifies both common keys by pruning physical prefixes. The example is a constructed additive join. It tests the mechanism on diffuse marginals and makes no assertion that an unrestricted native first shell has the needed feature separation. [Exact replay](../code/experiments/quadratic_key_tilt.py)
