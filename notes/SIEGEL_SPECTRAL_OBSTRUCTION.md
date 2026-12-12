# Symplectic changes of variables at the norm-six decision temperature

Let \(G\) be the integral unimodular Gram of a lattice \(L\) of ordinary dimension \(d\), and let \(N\subset L^\#\) satisfy
\[
 L^\#/N\simeq\mathbf F_p^h,\qquad q(v)\ge\tau\quad(v\in L^\#\setminus N).
\]
The high-distance norm-six and norm-22 dyadic graph lattices have \(d=2n\), \(p=3\) or \(11\), \(h=d/2\), \(N=pA\) and \(\tau=d_p/(2p)=\Omega(d)\). Unimodularity identifies their primal and dual lattices. The distance condition holds outside an exponentially small fraction of the literal slopes. The two families give opposite answers to the norm-six decision. [Graph quotient and distance proof](ODD_GRAPH_WEAK_WORD.md#every-integral-basis-has-long-vectors)

At imaginary height \(y=\Theta(\log d)\), **every integral symplectic change of the full \(d\)-dimensional period matrix fails the necessary lower spectral bound for direct Barvinok evaluation**. This holds for any initial real symmetric quadratic phase. Even a rational symplectic change reaching this spectral range has commensurability index at least
\[
 \exp\!\left(\Omega\!\left(\frac{d\log\log d}{\log d}\right)\right).
\]
The lower bound holds uniformly over the real quadratic phase. The reciprocal test for an actual real positive exponent is included. The index bounds concern the size of the finite quotient. A compact computation on a large quotient could use fewer operations than its cardinality. [Earlier integral-basis test and theta application](research-audits/sparse-prime-charts/THETA_DECISION_EVALUATION_AUDIT.md#fixed-cutoff-a-basis-independent-obstruction-on-the-six22-family)

## The integral transformation

Use the Riemann theta convention \(\sum_{v\in\mathbf Z^d}\exp(\pi i v^{\mathsf T}Z v)\) with \(Z=X+iyG\), \(X=X^{\mathsf T}\) real and \(y>0\). Write the symplectic change as \(\gamma=\left(\begin{smallmatrix}A&B\\ C&E\end{smallmatrix}\right)\) and \(Z'=(AZ+B)(CZ+E)^{-1}\). The imaginary part transforms by \(\operatorname{Im}Z'=(C\bar Z+E)^{-\mathsf T}(yG)(CZ+E)^{-1}\). Inverting and expanding gives the real identity
\[
 (\operatorname{Im}Z')^{-1}
  = yCGC^{\mathsf T}
   +y^{-1}(CX+E)G^{-1}(CX+E)^{\mathsf T}.                         \tag{1}
\]
The imaginary cross terms cancel by \(CE^{\mathsf T}=EC^{\mathsf T}\). Integral basis changes, integral quadratic chirps, full Fourier inversion and partial Fourier inversions are all contained in this action. Changes of theta characteristic and scalar automorphy factors leave (1) in force. [Siegel, *Symplectic Geometry*](https://doi.org/10.2307/2371774) · [Klingen, transformation law for the imaginary part, Chapter 1](https://assets.cambridge.org/97805213/50525/excerpt/9780521350525_excerpt.pdf#page=8)

Barvinok uses the real exponent \(\exp(-v^{\mathsf T}B_0v)\). For a real positive exponent obtained at \(Z'\), \(B_0=\pi\operatorname{Im}Z'\). His condition (2.1) requires \(B_0\succeq I_d\). Condition (2.3) requires \(\pi^2B_0^{-1}\succeq I_d\), the same lower test after full inversion of a purely imaginary period matrix. The published theorem also imposes an upper spectral bound and allows specified linear phases. We test only the necessary lower bound and even allow quadratic real phases before testing it. At a nonzero quadratic chirp the attenuation after actual Fourier inversion is \(\pi\operatorname{Im}(-{Z'}^{-1})\), which generally differs from \(\pi(\operatorname{Im}Z')^{-1}\). Our claim about reciprocity uses the transformed period itself. [Barvinok, *Computing the Theta Series*, equations (2.1), (2.3)](https://www.theoryofcomputing.org/articles/v022a009/v022a009.pdf#page=4)

If \(\pi\operatorname{Im}Z'\succeq I_d\), (1) is at most \(\pi I_d\). For integral \(\gamma\), each nonzero row of \(C\) contributes at least \(y\mu(L)\) to its diagonal. Thus \(y\mu(L)>\pi\) forces \(C=0\). In that event \(A^{\mathsf T}E=I_d\), so \(E\) is unimodular. If \(h>0\), some row of \(E\) represents a dual vector outside \(N\); its diagonal in (1) is at least \(\tau/y\). This proves failure throughout \(\pi/\mu(L)<y<\tau/\pi\). Composing \(\gamma\) on the left with full inversion proves failure after reciprocity as well.

## A lower bound for rational transformations

Now take \(\gamma\in\operatorname{Sp}(2d,\mathbf Q)\). In row coordinates put \(\Gamma=\mathbf Z^{2d}\), \(\Gamma'=\mathbf Z^{2d}\gamma\), and
\[
 I=[\Gamma+\Gamma':\Gamma]=[\Gamma+\Gamma':\Gamma'].
\]
The two indices agree because \(\det\gamma=1\). Both \([\Gamma:\Gamma\cap\Gamma']\) and \([\Gamma':\Gamma\cap\Gamma']\) also equal \(I\). Suppose \(\pi\operatorname{Im}Z'\succeq I_d\). With \(k=\operatorname{rank} C\), for \(y>\pi\) one has
\[
 k\le\frac{2\log I}{\log(y/\pi)}.                                  \tag{2}
\]
Indeed \(k\) independent rows of \(C\) have \(G\)-length at most \(\sqrt{\pi/y}\) each. Their integer span meets \(L\) in index at most \(I\), by projecting \(\Gamma+\Gamma'\) onto the primal coordinates. Every integral sublattice of \(L\) has covolume at least one in its span, by its positive integral Gram determinant. Hadamard's bound gives \(1\le I(\pi/y)^{k/2}\).

For \(z\in\mathbf Z^d\) write \(P(z)=(C^{\mathsf T}z,E^{\mathsf T}z)\), viewing coordinate tuples as columns here. Let \(K=\{z:P(z)\in\Gamma\}\) and \(K_0=\{z\in K:E^{\mathsf T}z\in N\}\). Then \([\mathbf Z^d:K]\le I\). The image of \(K\) under the dual projection to \(L^\#/N\) has dimension at least
\[
 r_0=h-k-\log_p I.                                                  \tag{3}
\]
To see this, the last \(d\) rows form a primitive subgroup of \(\Gamma'\). Their rational span intersects the pure dual subspace in dimension \(d-k\). Intersection of this subspace with \(\Gamma\) gives a primitive rank \(d-k\) subgroup of the full integral dual, whose reduction modulo \(p\) has dimension \(d-k\). Its projection to \(L^\#/N\) has dimension at least \(h-k\). Requiring these integral pairs also to lie in \(\Gamma'\) costs index at most \(I\), so can lose at most \(\log_p I\) dimensions. The surviving pairs lie in \(P(K)\) by the stated primitivity.

Put \(r=\max(0,\lceil r_0\rceil)\). The finite abelian group \(\mathbf Z^d/K_0\) contains \(K/K_0\), an elementary \(p\)-group of rank at least \(r\). Its quotient modulo \(p\) therefore has dimension at least \(r\), by the finite abelian group structure theorem. Select \(r\) standard coordinate generators with independent images modulo \(p\). Their \(\binom rt\) distinct \(t\)-subset sums all differ modulo \(K_0\).

For arbitrary \(X\), group these sums by their coset modulo \(K\) and their exact primal projection \(C^{\mathsf T}z\). Within one coset, distinct projections are separated by at least one in \(G\)-length, by integrality of \(L\). They lie in a \(k\)-dimensional ball of radius \(\sqrt{\pi t/y}\) by (1). Packing radius-\(1/2\) balls bounds the number of projections per coset by \((1+2\sqrt{\pi t/y})^k\). Two sums in the same group would have difference \(w\in K\setminus K_0\), \(\|w\|_2^2\le2t\) and \(C^{\mathsf T}w=0\). Equation (1) would give \(q(E^{\mathsf T}w)\le2\pi yt\), whereas \(E^{\mathsf T}w\) is integral and outside \(N\). Hence
\[
 \binom rt\le I(1+2\sqrt{\pi t/y})^k\qquad
 (1\le t\le r,\quad 2\pi yt<\tau).                                 \tag{4}
\]

Integrality gives an alternative count which is sharper at the shell-sensitive height. In each occupied coset modulo \(K\), fix any one primal projection \(c_*\). Subtracting it from the other projections gives **integral primal vectors** of squared length at most \(a=4\pi t/y\). The integral ball contains at most \((d+1)^{2\lfloor a\rfloor+1}\) such vectors. Indeed on every integral shell of squared length \(j\ge1\), the polynomials \(\prod_{\ell=-j}^{j-1}(\langle v,x\rangle-\ell)\), indexed by the shell vectors \(v\), are linearly independent by evaluation, and their common ambient polynomial space has dimension at most \((d+1)^{2j}\). Sum over the integer grades. We therefore have the additional bound
\[
 \binom rt\le I(d+1)^{2\lfloor 4\pi t/y\rfloor+1}\qquad
 (1\le t\le r,\quad 2\pi yt<\tau) .                                \tag{4a}
\]
[Integral shell count](CENTERED_DUAL_SHELL_RECOVERY.md#integer-probes-from-the-same-sampler)

For \(X=xG\), \(|x|\le1\), \(y\ge1\), the triangle inequality in (1) gives
\(\|E^{\mathsf T}z\|_{G^{-1}}\le\sqrt\pi(\sqrt y+|x|/\sqrt y)\|z\|_2\le2\sqrt{\pi y}\|z\|_2\).
We may group by the coset modulo \(K\) alone. Consequently
\[
                 \binom rt\le I\qquad(1\le t\le r,\quad 8\pi yt<\tau).       \tag{5}
\]
Every scalar real phase is reducible to \(|x|\le1\) by an integral translation of the period matrix by an even multiple of \(G\). Composition on the right with that translation preserves \(I\).

Apply (2)–(5) with \(h=d/2,\ \tau=\Omega(d),\ y=\Theta(\log d)\) and \(p=3\) or \(11\). If \(\log I\) already exceeds a sufficiently small fixed multiple of \(d\), both stated bounds follow. Otherwise (2)–(3) give \(r\ge d/4\) for all sufficiently large \(d\). Take \(t=\lfloor\min(\tau,d)/(16\pi y)\rfloor\), so \(t=\Theta(d/\log d)\). Then \(\log\binom rt\ge t\log(r/t)=\Omega(d\log\log d/\log d)\). In (4a) the logarithm of the additional factor on the right is \(O((1+t/y)\log d)=O(t)\). Subtracting proves the stated index lower bound for every initial chirp. Equation (5) omits that loss in the scalar case. Full Fourier inversion on the left simply changes the basis of \(\Gamma'\), so it preserves \(I\).

These bounds exclude the specified spectral evaluation strategy at the narrow shell-sensitive height. A theta evaluation or a shortest-vector algorithm using other global information from \(G\) remains possible. [Centered scalar energy and its required accuracy](CENTERED_DUAL_SHELL_RECOVERY.md#access-required-for-the-original-problem)

## Finite check

For \(D_{32}^+=D_{32}\cup(\tfrac12{\bf1}+D_{32})\), the integral-coordinate part is \(D_{32}\), the minimum is \(2\), and the second coset has minimum \(32/4=8\). At \(y=2\), both \(y\mu\) and \(\tau/y\) are \(4>\pi\), proving integral failure. Here \(h=1\). A rational symplectic map of index four takes the purely imaginary matrix to \(2iI_{32}\), which satisfies the full direct spectral requirement. Thus a single long quotient direction can already exclude all integral changes while permitting a low-index rational one. The rational lower bound on the graph families uses their linearly growing \(h\). The exact SymPy replay checks the Gram, rational index and transformed matrix, and verifies (1) by direct complex rational inversion for ten mixed integral and rational genus-two transforms. [Run the finite check](../code/experiments/siegel_spectral_obstruction.py)
