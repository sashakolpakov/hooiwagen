# Regular residue supports after padding or a polynomial embedding

The regular-support shortest-word algorithm has an intrinsic restriction even when the original lattice occupies a proper subspace of a much larger coefficient chart. It also applies to full quadratic Veronese embeddings with metrics agreeing on pure squares. The restriction concerns that algorithm's sufficient parameters. [Exact shortest-word algorithm and parameters](EXACT_SHORTEST_WORDS_FROM_REGULAR_RESIDUE_SUPPORTS.md)

Let \(\Lambda\subseteq\mathbb Z^D\) have a regular residue check at a prime \(p\), weighted girth \(\delta\), and positive diagonal metric \(W=\operatorname{diag}(w_i)\). Let \(U\in\mathbb Z^{D\times N}\) have independent columns belonging to \(\Lambda\), \(d=\operatorname{rank}_{\mathbb F_p}(U)\), and \(g_U=\det(U^t W U)^{1/N}\). For any grade bound \(T>0\), put \(A_T=\max(1,T/\delta)\), \(K_T=T/(p^2\min_i w_i)\). Then
\[
                  T/g_U\le 2\max\{K_T,\,C A_T\log(2+d)\}.
                  \tag{1}
\]
Neither the dimension overhead nor the index of the embedding enters this inequality.

To see it, select \(k<d\) independent rows of \(U\bmod p\). The subcode of its column image vanishing on these rows has dimension \(d-k\) and is supported on the positions whose rows could extend the selection. The restriction of the ambient check to the eligible positions has nullity \(t\ge d-k\). Its circuit basis has congestion at most \(C\log(2+t)\). Thus the total eligible weight is at least
\[
 \delta t/(C\log(2+t))\ \ge\ \delta(d-k)/(C\log(2+d-k)).
\]
Count ordered successive row choices with product weights and divide by \(d!\). The total product weight of mod-\(p\) row bases is at least \((\delta/(C\log(2+d)))^d\). Every such basis extends to \(N\) rationally independent rows. Their determinant is divisible by \(p^{N-d}\) by Smith form. A full minor can extend at most \(\binom Nd\) different row bases, and every completion contributes another factor at least \((\min w_i)^{N-d}\) in weight. Cauchy–Binet gives
\[
 g_U^N\ge \binom Nd^{-1}
     (p^2\min w_i)^{N-d}(\delta/(C\log(2+d)))^d.
\]
This proves (1), including \(d=0\) by just the nonzero minor. When the code is zero only this last case occurs. The circuit bound is Knauer's theorem, applied to restrictions. [Knauer, Theorem 1.5](https://arxiv.org/html/2609.02080v2)

If \(U\) embodies a linear copy of an original lattice \(L\) with \(c_1q_L\le q_U\le c_2q_L\), retaining even one original first in the physical cap requires \(T\ge c_1\mu(L)\). Since \(g_U\le c_2g(L)\), (1) applies directly to \((c_1/c_2)\mu(L)/g(L)\), including for isometric sublattices with arbitrarily large padding determinant.

## Quadratic maps with a nonzero differential in every direction

Let \(\Phi\) be homogeneous quadratic on the real span of a rank-\(N\) lattice \(L\), with \(\Phi(L)\subseteq\Lambda\) and
\[
                          \|\Phi(y)\|_W^2\le a q_L(y)^2
                   \qquad\text{for all real }y.
\]
Fix a shortest \(x\) and suppose \(y\mapsto B_x y=\Phi(x+y)-\Phi(x)-\Phi(y)\) is injective. Full quadratic Veronese coordinates and their injective linear images satisfy this condition. The columns \(B_x e_i\) on an original basis are integral members of \(\Lambda\). For real \(t>0\) the quadratic identity and the triangle inequality give
\[
 \|B_xy\|_W\le \frac{\sqrt a}{2t}\big(q_L(x+ty)+q_L(x-ty)\big)
   =\sqrt a\big(\mu(L)/t+tq_L(y)\big).
\]
Optimizing \(t\) gives \(g_{B_x}\le4a\mu(L)g(L)\). Consequently
\[
 \frac{T}{a\mu(L)^2}\frac{\mu(L)}{g(L)}
       \le 8\max\{K_T,C A_T\log(2+N)\}.                    \tag{2}
\]
The proof can use the unknown \(x\) because it bounds the performance of a test; the algorithm is never given this point.

In particular, if the target metric is a positive definite integral completion on the full Veronese space and its value on *every* pure tensor is exactly \(a q_L(y)^2\), any cap containing a shortest tag has \(T\ge a\mu(L)^2\). Formula (2) is insensitive to changes of the Gram form which vanish on the diagonal pure-value polynomial, including changes which act nontrivially on pure tensors as linear operators. This statement needs an actual weighted integer coefficient presentation with regular residue check for the search. It allows other integral metrics to be useful for different decoders. For a genuinely anisotropic pure-value polynomial the explicit ratio \(T/(a\mu^2)\) shows exactly where the estimate can weaken.

More generally suppose \(\Phi\) is homogeneous of degree \(h\ge1\), integral on \(L\) with values in \(\Lambda\), \(\|\Phi(y)\|_W^2\le a q_L(y)^h\) globally, and its differential at a shortest \(x\) has rank \(N\). Put \(b_h=\operatorname{lcm}(1,\ldots,h)\). The map \(b_h\,D\Phi(x)\) takes \(L\) into \(\Lambda\): the Newton expansion of \(t\mapsto\Phi(x+ty)\) has lattice-valued differences and \(\binom{t}{j}'|_{t=0}=(-1)^{j-1}/j\) for \(j\ge1\). For an orthonormal pair \(u,v\) in the original metric, the trigonometric polynomial \(\Phi(u\cos\theta+v\sin\theta)\) has degree at most \(h\). Each complex Fourier coefficient has norm at most \(\sqrt a\), so its derivative at zero has norm at most \(h(h+1)\sqrt a\). The radial derivative is \(h\Phi(u)\). Splitting into a radial and an orthogonal direction and rescaling gives
\[
 g_{b_hD\Phi(x)}
       \le 2 b_h^2 h^2(h+1)^2 a\mu(L)^{h-1}g(L).
\]
Equation (1) again bounds \(\mu(L)/g(L)\) when \(T\) is comparable to \(a\mu(L)^h\), with the corresponding explicit degree loss. For coordinate polynomials having lattice-valued monomial coefficients in an original basis one may omit \(b_h\). This argument uses whole-source integrality, a global real bound and full differential rank. A lower-dimensional map with a separate inverse on selected words, or an arithmetic value lattice formed only on a finite cap, requires its own analysis.

There is a consequence for a different decoder. If the value lattice itself has any positive **integral** Gram \(H\), then \(B_x\) of full rank has a positive integral Gram determinant. Therefore \(1\le g_{B_x}\le 4a\mu(L)g(L)\), regardless of any residue representation, and
\[
                    a\mu(L)^2\ge \mu(L)/(4g(L)).
\]
At a tag of squared norm one this is a lower bound on the worst global pure-value majorant relative to that tag. The same determinant argument applies to the higher-degree differential with its displayed degree loss. A radial filter can change the arithmetic lattice and fail the global growth premise, as addressed separately for degree-two raw tags. [Filtered quadratic value lattices](FILTERED_SQUARE_TENSORS_AND_INTEGRAL_COMPLETIONS.md)
