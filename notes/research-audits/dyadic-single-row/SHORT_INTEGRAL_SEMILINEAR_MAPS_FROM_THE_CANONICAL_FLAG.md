# Short integral semilinear maps from the canonical flag

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\), with \(n\) dyadic, \(K=\mathbb Q R\), and let \(L\) have fixed ring rank \(r\) and a written positive rational invariant Gram. For each specified \(\sigma\in\operatorname{Gal}(K/\mathbb Q)\), one can construct an integral \(\sigma\)-semilinear map \(A:L\to L\) of full field rank with
\[
                         \|A\|_{\rm op}=O_r(n^{3/2}).
\]
At any named odd prime \(P=\sigma P\), one can require that \(A\) also induce a bijection on \(L/PL\), with \(\|A\|_{\rm op}=O_r(n^2)\). These are physical operator norms in the original Gram. Preparation costs \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) expected quantum time, where \(\beta\) includes the written chart, Gram, automorphism and any specified place. Full field rank means invertibility on \(K L\). The construction allows a nontrivial integral cokernel. It supplies the input map for the modular recurrence search. Whether a first word satisfies one of the searched recurrences remains a separate coverage condition. [Unary supplier and recurrence search](UNKNOWN_SCALARS_IN_MODULAR_SEMILINEAR_KERNELS.md) · [Integral semilinear Hom metrics](AFFINE_SEMILINEAR_MAPS_IN_DENSE_TOWERS.md)

## Largest slope on the flag-preserving maps

Compute the canonical filtration \(0=L_0\subset\cdots\subset L_m=L\), write \(V_i=KL_i\), and let \(Q_i=L_i/L_{i-1}\) have the quotient metric. The first ordinary canonical term is invariant under the isometry \(\zeta_{2n}\) by uniqueness, and the same holds on each quotient. Thus the \(V_i\) are \(K\)-spaces, \(L_i=L\cap V_i\), \(m\le r\), and the \(Q_i\) are semistable with increasing squared length scales \(s_i\). Transport the metric to \(\sigma L\) by permuting embeddings. This carries its flag and scales along with it. [Canonical filtration algorithm, Corollary 9.9](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L385)

Let \(\mathcal P\) consist of the \(R\)-linear \(D:\sigma L\to L\) taking \(\sigma V_i\) into \(V_i\). Then \(A=D\sigma\). In the transported source and target metrics give \(D\) squared Hilbert norm \(n^{-1}\sum_{\nu:K\hookrightarrow\mathbb C}\|D_\nu\|_{\rm HS}^2\). Hence
\[
                    \|D\sigma\|_{\rm op}\le\sqrt n\,\|D\|_{\rm H}.
\]
In integral coordinates the full lattice of maps is the integer kernel of the mark intertwining and rational flag equations. Its Hilbert Gram is rational, obtained from trace and the given source and target metrics. Its ordinary rank \(d\) is at most \(nr^2\).

For \(0\le a\le m\), let \(\mathcal P_a\) require \(D(\sigma V_i)\subset V_{i-a}\), where \(V_j=0\) at \(j\le0\). The image on the first surviving blocks identifies the saturated quotient, with its actual metric, as
\[
             \mathcal P_a/\mathcal P_{a+1}
                =\bigoplus_{i>a}\operatorname{Hom}_R(\sigma Q_i,Q_{i-a}).
\]
Indeed, all the \(Q_i\) are projective over the Dedekind domain \(R\), so the underlying integral filtrations split. Every tuple of integral block maps lifts. At each embedding an orthogonal splitting computes the quotient metric by deleting all other blocks. The integral and orthogonal splittings can be chosen separately.

The block Hom is the tensor of the algebraic dual of \(\sigma Q_i\) with \(Q_{i-a}\), with the corresponding dual Hermitian metrics. The pairing \((x,y)\mapsto n^{-1}\operatorname{Tr}_{K/\mathbb Q}(x\bar y)\) makes the coefficient powers of \(\zeta_{2n}\) orthonormal on \(R\). Thus with this normalization the ordinary trace dual and the Hermitian dual agree after conjugating the dual action. In length units, the two semistable factors have scales \(s_i^{-1/2}\) and \(s_{i-a}^{1/2}\). Apply the two-factor maximal Arakelov slope inequality to the **dual** tensor and invert. Its largest normalized length scale is at most
\[
                         \sqrt r\,\sqrt{s_{i-a}/s_i}\le\sqrt r .
\]
Here the squared-scale loss is at most the smaller factor rank. This uses the published two-factor inequality for every fixed \(r\). [Bost and Chen, Theorem A](https://webusers.imj-prg.fr/~huayi.chen/Recherche/bost_chen.pdf#page=17) · [Ordinary and marked normalization](TENSOR_PROFILE_TUBES_IN_THE_ORIGINAL_METRIC.md)

In a metrically exact extension the largest length scale is bounded by the larger of the endpoint bounds. Dually, every sublattice of the dual extension has covolume at least the product of the covolumes of its kernel and projected image, since projection to the full quotient can only shrink the remaining volume. This also proves the bound for orthogonal sums. Across all the displayed grades it gives \(\operatorname{nd}_{d}(\mathcal P)\le\sqrt r\), even when the ratio of the largest and smallest scales of \(L\) is arbitrarily large.

## Full rank over the field and at a named place

The marked approximate SIVP theorem returns \(d\) ordinary independent maps \(D_i\) of Hilbert length at most \(H=\sqrt r\,\Phi_d\), where \(\Phi_d=(\sqrt d+7)^2/(2\pi)\). This step uses its normalized-determinant guarantee. The polynomial \(\det(\sum t_iD_i)\) over \(K\) is nonzero because the maps span the flag-preserving field space and the two flags have equal successive ranks. Some monomial of its degree \(r\) uses at most \(r\) variables. Try each subset of at most \(r\) variables, set the others to zero, and test coefficients \(0,\ldots,r\) on the subset. At least one subgrid gives nonzero determinant by polynomial interpolation. The tests number \(O_r(d^r)\), and the sum of the absolute integer coefficients is at most \(r^2\). The operator bound is \(\sqrt n\,r^2 H\). [Theorem B(b), including the normalized-determinant guarantee](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L423)

For a specified \(P\), first acquire a full **integer basis** \(B_1,\ldots,B_d\) of \(\mathcal P\). In the saturated prefix \(\mathcal P\cap\operatorname{span}_{\mathbb Q}(D_1,\ldots,D_i)\), lift a primitive generator of the quotient by the preceding saturated prefix. Its Gram–Schmidt projection has length at most \(H\) since the projection of \(D_i\) is a nonzero integer multiple of it. Nearest-plane reduction by the preceding basis gives
\[
                         \|B_i\|_{\rm H}\le H\sqrt{1+(i-1)/4}.
\]
All prefix lattices are computed against the original integer kernel by HNF. Their input consists of the original equations and the independent maps. A lower eigenvalue bound on their original rational Gram converts the displayed norm bound to polynomial written height for the reduced basis. Exact Gram–Schmidt and HNF use polynomial bit work. The original flag and Gram also have polynomial written height at fixed rank, by the filtration certificate and rational quotient formulas.

Reduce these maps in local bases of \(\sigma L\) and \(L\). Projectivity and the integral flag splittings show that they span the entire space of matrices preserving the two reduced flags over \(R/P\). For instance, a compatible isomorphism of the graded spaces at \(P\) can be lifted blockwise because reduction of each projective Hom is onto. The reduced determinant polynomial in the \(B_i\) is therefore nonzero. Distinct powers \(1,\zeta,\ldots,\zeta^r\) remain distinct at every odd \(P\) when \(2n>r\), since \(\zeta^n=-1\) and its order is a power of two. Use these \(r+1\) roots on each of the same sparse subgrids and check the resulting determinant over the residue field. All coefficients have house one; a successful map has
\[
            \|D\sigma\|_{\rm op}\le\sqrt n\,r H\sqrt{1+(d-1)/4}.
\]
For \(2n\le r\) the dimension is bounded in terms of \(r\). If the residue characteristic exceeds \(r\), use \(0,\ldots,r\) instead. In the remaining finite residue fields, enumerate the prime-field coefficients of the full integer basis; the reduction of the integral Hom itself is onto, so some combination works. The small-degree constants depend only on \(r\). A named prime is used through its ideal presentation, with local bases, reductions and rank tests computed by normal forms and finite-field linear algebra. The two marked quantum calls have detectable failure and can be repeated. Subsequent trials have deterministic, polynomial bit cost at fixed \(r\), including the unsuccessful ones.

One may prescribe \(s\) distinct odd \(\sigma\)-fixed primes simultaneously when \(2rs\le2n\). Choose the coefficient of **every** \(B_i\) independently and uniformly from \(2rs\) distinct roots. At each prime the polynomial is nonzero and its failure probability is at most \(1/(2s)\). Even when the residues at different primes are correlated, a union bound gives success probability at least \(1/2\). Verify every determinant and repeat if needed. This gives a Las Vegas selection with \(\|D\sigma\|_{\rm op}\le\sqrt n\,d H\sqrt{1+(d-1)/4}=O_r(n^3)\), including the cost of checking the whole prime list. No residue or identity for a minimizing word enters the construction. [Use in a source search over modular kernels](SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md) · [Separation over specified map families](SEPARATING_FULL_MARKED_FAMILIES_OF_ENDOMORPHISMS.md)

The sparse grid already gives an **unnamed-prime** result. When \(2n>r\) its \(O_r(n^r)\) maps depend only on \(L,\sigma\). At every odd \(\sigma\)-fixed prime at least one of them is invertible there, with physical operator norm \(O_r(n^2)\). Filter for full field rank once before starting any prime search.

For an unnamed tuple of \(s\) places with \(2rs\le2n\), take the support of one nonzero determinant monomial at each place. Their union has size at most \(rs\). Setting the other variables to zero preserves one nonzero polynomial at every place. On this union the preceding root sampling bound proves that some choice is good everywhere on the tuple. Enumerate all subsets of size at most \(rs\) and all \(2rs\) root coefficients on each. This costs \((1+2rsd)^{O(rs)}\operatorname{poly}(\beta)\) after setup. Each map has physical operator norm at most \(\sqrt n\,rs H\sqrt{1+(d-1)/4}\). Thus \(s=O(\log(2n))\) still gives strict quasipolynomial cost for a deterministic bank independent of all places in the tuple. An invertible reduction remains invertible over every prime power at that place.
