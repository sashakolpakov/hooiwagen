# Balanced-cut rank of the packed unary score

Alexander Kolpakov

Starting with **any unary marked lattice**, a randomized polynomial-bit perturbation of its Gram preserves recovery of an original shortest word and its grade. With probability at least \(1-\rho\), every eligible four-lane frame of the perturbed input and every balanced cut of the packed sites have interaction rank \(\Omega(n)\). This holds simultaneously for every real scalar residual penalty. [Packed score and frame acquisition](ALL_RIGHT_HAND_SIDES_PAIRWISE_POLYNOMIAL.md)

Let \(n\) be dyadic, \(m=n/2\), \(K=\mathbb Q(X)\), \(X^n=-1\), \(E=\mathbb Q(Y)\), \(Y=X^2\), \(O=\mathbb Z[Y]\). Use the written integral basis of \(P\), with invariant Gram \(G\) and mark \(J\). An eligible frame is an injective integral \(O\)-linear reading \(V:P\to O^4\) whose four lanes on every rotated shortest word have coefficient magnitudes at most a prescribed \(H\ge1\). The paired frames have \(H=n^{O(1)}\) through their paid incumbent. A nonzero saturated native filtration prefix is all of \(P\) in unary rank. Write \(L=(V^{\mathsf T}V)^{-1}V^{\mathsf T}\), \(\Pi=VL\). The digit matrix for a perturbed Gram \(G'\) is
\[
                   M_\lambda=L^{\mathsf T}G'L+\lambda(I-\Pi).
\]
At each of the \(m\) sites one residue symbol encodes four signed digits bijectively. A balanced site cut \(S,\bar S\) has \(m/3\le|S|\le2m/3\). The bounds concern sufficiently large \(m\).

## Sampling and counting all frames

Scale \(G\) to integral grades and choose a written basis grade \(A_0\ge\mu(G)\). A basis over \(\mathbb Q\) of the invariant symmetric forms consists of the integral matrices
\[
 B_l=G_c(J^l+J^{-l}),\qquad 0\le l<m,\qquad
 G_c=\sum_{j=0}^{n-1}(J^j)^{\mathsf T}J^j.
\]
Indeed the commutant of the irreducible unary mark is \(K\), its self-adjoint elements relative to \(G_c\) are \(K^+\), and the \(m\) displayed multipliers are independent. Their entries have polynomial bit length. Compute a rational \(0<\ell\le\lambda_{\min}(G)\) from the determinant and an upper norm bound. Choose rational \(\delta>0\) with \(\delta\sum_l\|B_l\|_{\rm op}\le\ell/(32A_0)\) using rational norm upper bounds. Draw \(y\) uniformly in \(\{0,\ldots,R-1\}^m\) and set
\[
                      G'=G+(\delta/R)\sum_l y_l B_l .
\]
The relative distortion is at most \(1/(32A_0)\). An old shortest word has new grade at most \(\mu(G)+1/32\); every old grade at least \(\mu(G)+1\) stays above \(\mu(G)+1/2\). Every new shortest word solves the old input, and rounding its new grade recovers the old minimum. One can buffer an old integral decision cutoff by half a grade.

A new shortest word and its \(n\) rotations have old grade at most \(2A_0\); their written coordinates have magnitude at most \(R_x=\lceil\sqrt{2A_0/\ell}\rceil\). Their column matrix \(W\) is integral, nonsingular by irreducibility, and \(|\det W|\ge1\). Since \(VW\) has entries bounded by \(H\), the cofactor formula gives
\[
 \|V\|_{\max}\le K_V=nH(n\max(1,R_x))^n,\qquad
 {\cal N}=2^m(2K_V+1)^{4mn}.
\]
Here \({\cal N}\) bounds the number of frame and cut pairs, including any frames acquired after inspecting \(G'\).

## Independent lag perturbations

For each frame fix a lane \(\alpha\) with \(a=L e_{0,\alpha}\ne0\). Such a lane exists: \(\Pi\) commutes with the rotation of the coefficient cube and \(L\) intertwines the half-field actions. The rotated lane columns therefore have images \(Y^j a\). As the native invariant form varies, its restrictions to these columns range over **all** scalar invariant symmetric forms of degree \(m\). In a rational unary \(K\)-chart their weights are proportional to \(\operatorname{Tr}_{K^+/E^+}(\alpha_0 a\bar a)\), where \(\alpha_0\) ranges over \(K^+\). Multiplication by \(a\bar a\ne0\) is invertible and the trace is surjective.

Thus each pure lag \(Y^l+Y^{-l}\), \(1\le l<m/2\), has an integral direction \(g_l\in\mathbb Z^m\) in the native basis of forms inducing a nonzero integer multiple of that lag. Here is a height bound computable without the frame. Put
\[
 D_*=(4mnK_V^2)^n,\quad
 K_*=\max\{2D_*^2,\ n^2(nD_*K_V)^2\max_l(1,\|B_l\|_{\max})\},\qquad
 D_g=(2mK_*)^m .
\]
The determinant and cofactors of \(V^{\mathsf T}V\) are bounded by \(D_*\). With denominator \(\det(V^{\mathsf T}V)\), all numerators of \(L\) are bounded by \(nD_*K_V\). Clearing its squared denominator in the linear system for a pure lag bounds every entry and right-hand side by \(K_*\). A maximal nonsingular minor and Cramer's rule give \(\|g_l\|_\infty\le D_g\), allowing a common nonzero scaling of the desired lag.

A balanced cut has at least \(2m^2/9\) crossing site pairs. Drop the self-opposite lag \(m/2\), which has at most \(m/2\) crossings. Each remaining unordered lag pair \(\{\pm l\}\) contributes at most \(m\) crossings, so at least \(m/10\) lag pairs have at least \(m/8\) crossings for sufficiently large \(m\). Choose two. In the bipartite crossing graph of their union, every vertex has degree at most four. For each chosen lag separately extract an induced matching of \(h=\lfloor m/256\rfloor\) edges of that lag. A greedy selection deletes all edges of the chosen color incident to any neighbor of either selected endpoint, at most 16 per selection. This makes each matching induced in the **union**. On its rows and columns in lane \(\alpha\) its own lag gives a nonsingular signed diagonal after reordering and the other lag vanishes.

Fix a base point \(y\) and add \(i g_{l_1}+j g_{l_2}\), with \(i,j\) independent uniform integers in \([0,S_0)\). On the first matching the determinant is \(\det(A+iD+\lambda U)\), with \(D\) diagonal and invertible, independently of \(j\). At \(\lambda=0\) this has degree \(h\) in \(i\) with nonzero leading coefficient. Outside at most \(h\) exceptional \(i\), the determinant as a polynomial in \(\lambda\) has at most \(h\) complex roots. For each such root the second matching gives \(\det(A'+jD'+\lambda U')\), of degree \(h\) in \(j\) with nonzero leading coefficient. Thus rank below \(h\) for **some** \(\lambda\) has probability at most \((h+h^2)/S_0\) after the two shifts.

For the original uniform cube draw, the total variation cost of the combined translation is at most \(2mS_0D_g/R\), by one-coordinate interval overlap. Mixing the two shifts has the same bound. The unshifted failure probability over **all** frames, cuts and scalar penalties is therefore at most
\[
              {\cal N}\big((h+h^2)/S_0+2mS_0D_g/R\big).
\]
Use the least powers of two \(S_0\ge4{\cal N}(h+h^2)/\rho\) and \(R\ge8{\cal N}mS_0D_g/\rho\), for \(0<\rho<1\). Their bit lengths and the work to sample and write \(G'\) are polynomial in \(n\), original bit length, \(\log(2H)\) and \(\log(1/\rho)\). The sampler never enumerates the frames or verifies the simultaneous conclusion. The source-minimum transfer holds on every draw, and the rank guarantee holds with probability at least \(1-\rho\).

The rank is visible on the packed grid. On each side of the cut use the zero baseline and assignments changing a single lane digit at a selected site from zero to one. Mixed differences of their score table expose twice the cross matrix on those rows and columns. Thus the bound also applies to the rank of the centered crossing score as a sum of products of arbitrary functions of the two visible halves. A circuit with internal variables or a different contraction rule requires its own analysis.

## Several prescribed penalty directions

For each frame one may prescribe \(k\ge1\) correction matrices \(U_1,\ldots,U_k\) and allow all real coefficients in \(L^{\mathsf T}G'L+\sum_j\lambda_j U_j\). The matrices may be functions of the frame and of the **original** input. For each possible frame the prescription must be fixed before the perturbation. A finite menu of at most \(M\) prescriptions per frame costs an additional factor \(M\) in the union bound.

For \(k+1\le m/128\), choose \(k+1\) frequent lag pairs. To build an induced matching of one color in their union, each selected edge discards at most \(8(k+1)\) edges of that color: the endpoints have at most \(4(k+1)\) neighbors and each neighbor has at most two chosen-color edges. Use \(h=\lfloor m/(64(k+1))\rfloor\) edges per matching. At a fixed base point its \(j\)-th determinant \(f_j(i_j,\lambda)\) depends only on its own shift \(i_j\) and the shared parameters. After a constant rescaling it is monic of degree \(h\) in \(i_j\), with total degree at most \(h\).

There is a nonzero polynomial of total degree at most \(T_0=(k+1)h^{k+1}\) in the shifts alone that vanishes whenever the determinants have a common \(\lambda\). By the monic relations, every shift monomial of degree at most \(T_0\) reduces to a linear combination of the \(h^{k+1}\) monomials with all individual exponents below \(h\), with coefficient polynomials in the \(k\) variables \(\lambda\) of degree at most \(T_0\). Reduction never increases total degree. Since
\[
 \binom{T_0+k+1}{k+1}>h^{k+1}\binom{T_0+k}{k},
\]
linear dependence gives the required polynomial. Its probability of vanishing on independent uniform shifts is at most \(T_0/S_0\) by polynomial root counting. Substitute this for the two-minor bound above and use translation allowance \(m(k+1)S_0D_g/R\). The resulting rank is \(\Omega(m/(k+1))\) on every balanced cut for the whole prescribed family. The extra bit costs are \(O((k+1)\log m+\log M)\) for the sampling ranges; the proof does not construct the elimination polynomial. The uniform-in-\(\lambda\) result for a prescription grants no correction space chosen freely after observing \(G'\).
