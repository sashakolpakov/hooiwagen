# Recovering an original word from short preimages of an unknown retraction

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\), \(K=\mathbb Q R\), and use the coefficient Euclidean norm on each copy of \(R\). Let \(L\) be an original projective \(R\)-lattice of native rank \(r\), with its own positive rational invariant metric, and let \(F:L\longrightarrow R^m\) be a written primitive embedding. A retraction is an integral \(R\)-linear \(B:R^m\longrightarrow L\) with \(BF=1\). Integer linear equations obtain one such map \(B_0\). Existence follows because the quotient of the primitive image is projective over the Dedekind ring \(R\). A finite list \(W\subset R^m\) is charged at its actual construction cost. Examples include a cubic ball and the complete translated lists for a supplied binary product. [Primitive cubic sections](UNIVERSAL_CYCLOTOMIC_CUBE_SECTIONS_AND_THE_COST_OF_SHORTEST_WORD_SEARCH.md) · [Integral retraction module](../../ORDINAL_FRAME_RETRACTIONS.md) · [Binary-product lists](COMPLETE_TRANSLATED_LISTS_IN_PRODUCTS_OF_BINARY_LATTICES.md).

## Coincident preimages

Put \(d=m-r\). Suppose some retraction \(B\) maps \(d+1\) words \(w_0,\ldots,w_d\in W\) to one original first, with \(w_i-w_0\), \(1\le i\le d\), linearly independent over \(K\). Enumerate the tuples. Over \(K\) their differences span the kernel of this \(B\), complementary to \(F(L_K)\). Solve for the map that vanishes there and inverts \(F\) on the image. Test complementarity, integrality on all of \(R^m\), and the source membership and physical grade of \(Bw_0\). The least nonzero verified candidate is an original first under the hypothesis. Work beyond the list is \(|W|^{d+1}\operatorname{poly}(\beta,\log(2+|W|))\), where \(\beta\) includes the word and matrix bit heights and the written dimensions. For the \(r+1\)-track hyperplane this needs just two distinct preimages. A kernel word of squared norm at most \(D\) and a preimage of squared norm at most \(C\) give two preimages through \((\sqrt D+\sqrt C)^2\) in the same ambient metric. The enumeration requires actual listed words, with no enumeration over possible retraction coefficients.

More generally enforce any proposed coincidences by \(B(w_i-w_0)=0\) together with \(BF=1\) and equivariance in integral coordinates. If this system is feasible let \(B_1\) be one solution. In \(Q=R^m/F(L)\) saturate the submodule of projected differences and quotient by that saturation, obtaining the projective module \(Q'\). Let \(v\in Q'\) be the image of \(w_0\) and let \(D_v\subset R\) be the ideal of all \(\phi(v)\) for \(\phi\in\operatorname{Hom}_R(Q',R)\). All possible source values are exactly \(B_1w_0+D_v L\). Indeed differences of solutions factor through \(Q'\) because \(L\) is torsion-free, and any such difference is permitted. Projectivity identifies \(\operatorname{Hom}_R(Q',L)=L\otimes_R (Q')^\vee\), whose evaluation image is \(D_v L\). These data can be acquired by integer linear equations and saturation, or by a pseudobasis. In particular \(D_v=0\) gives one value without fully determining the retraction.

## One preimage on a unary field line

Write \(L=I\), a fractional ideal, \(m=2\), and \(F(x)=(ax,bx)\) where \((a,b)=I^{-1}\). Solve \(ac+bd=1\) with \(c,d\in I\), so \(B_0=(c,d)\). For a listed word \(w=(u,v)\), put
\[
                \delta=av-bu,\qquad D=(\delta)I.
\]
The possible values \(B(w)\) over all integral retractions of this fixed embedding are exactly
\[
                  cu+dv+\delta I^2 = cu+dv+D I .                \tag{1}
\]
Every retraction has row \((c-bt,d+at)\) for \(t\in I^2\). The parameter condition follows from \(t(a,b)\subset I\). Equivalently, for \(x\in I\), (1) is the pair of congruences \(ax\equiv u,\ bx\equiv v\bmod D\), with ideal \(0\) interpreted as equality. Indeed \(a(cu+dv)-u=d\delta\), \(b(cu+dv)-v=-c\delta\), and applying \(c,d\) recovers the converse. For \(D\ne0\), (1) has index \(ND\) in \(I\). Jointly changing \(F,w\) by the same \(U\in\mathrm{GL}_2(R)\) multiplies \(\delta\) by the unit \(\det U\) and preserves \(D\). A source rechart \(I\mapsto\gamma I,\ (a,b)\mapsto(a,b)/\gamma\) also preserves \(D\).

Let \(g=\det(\operatorname{Gram} I)^{1/n}\) in the original metric and let \(R_0\) bound the original first length. For \(D=0\) test the single value directly. For \(D\ne0\) and \((ND)^{1/n}\sqrt g\ge3R_0\), the unary marked affine decoder gives the full list on (1) in the original ball, from \(F,w\) alone. Indeed the unary ideal \(DI\) is semistable under its irreducible scalar mark and has normalized determinant length \((ND)^{1/n}\sqrt g\). A passing word and an original first in its coset suffice. The written work per word, apart from the fixed-rank quasipolynomial decoder, is polynomial in the binary input. Calls can be repeated to budget the total failure probability across the finite list. This is a forward one-preimage criterion, with an explicit condition on the acquired congruence. [Original unary affine decoder](RECOVERING_A_UNARY_WORD_FROM_POWERED_PARTIAL_FRAME_LABELS.md).

## Uniform uniqueness for high-minimum classes

Let \(\mathcal H\) be the canonical unitary subgroup of the dyadic ideal class group. On a proportion \(1-\exp(-\Omega(n))\) of its classes, every nonzero integral scalar reading of every nonzero word of either \(I\) or \(I^{-1}\) has mean absolute embedding value greater than \(c_*n^{3/4}\), for an absolute \(c_*>0\). Apply the [ideal-class measurement theorem](../../IDEAL_CLASS_MINIMUM.md) to the class and its inverse, using the inversion bijection of \(\mathcal H\). Write \(A_K(u)=\operatorname{av}_\sigma |\sigma u|\). Normalized Parseval gives \(A_K(u)\le\|u\|_{\rm coeff}\).

For any surjective row \(B=(c,d):R^2\longrightarrow I\), \((c,d)=I\) and
\[
                      \ker B=\{(-dz,cz):z\in I^{-1}\}.
\]
At least one track of a nonzero kernel vector is a nonzero integral native reading of \(z\). Every such vector therefore has cubic squared length \(>c_*^2 n^{3/2}\). This holds for every surjection simultaneously, without knowing a section or retraction. In any fixed translate of the cubic ball of squared radius \(C\), no fiber has two points when \(4C\le c_*^2 n^{3/2}\).

The same uniqueness holds across all reduced tensor shapes in the same written dyadic axes, at a fixed translated center, if \(4NC\le c_*^2 n^{3/2}\), with ordinary ambient dimension \(N=2n\). Each normalized Gauss-reduced binary factor \(\left(\begin{smallmatrix}1&u\\u&s\end{smallmatrix}\right)\) with \(|u|\le1/2,\ s\ge1\) dominates \(I_2/2\), so its normalized \(h\)-fold product dominates the cube Gram divided by \(2^h=N\). Each point in the union thus has cubic displacement at most \(\sqrt{NC}\). This includes the complete-list quasipolynomial range \(C=O((\log N)^{\log_2(3/2)})\) for all sufficiently large hard \(n\). Distinct centers or unrestricted hidden integral rechartings need their own displacement estimates. [Reduced-shape search](SEARCHING_TENSOR_SECTIONS_WITH_UNKNOWN_BINARY_SHAPES_AND_A_LATTICE_OF_CENTERS.md).

There is a distinct test for arbitrary integral multiples of the same nonzero \(x\in I\). If \(B(w_1),B(w_2)\in(x)\), then \(c\det(w_1,w_2),d\det(w_1,w_2)\in(x)\) by the two-by-two determinant identities. Thus \(\det(w_1,w_2)\in (x)I^{-1}\), the ideal of integral native scalar multiples of \(x\). Also
\[
 A_K(\det(w_1,w_2))\le\sqrt{q_{\rm cube}(w_1)\,q_{\rm cube}(w_2)}
\]
by the determinant inequality at each embedding and Cauchy over the embeddings. Consequently, in the centered cubic ball through \(C\le c_*n^{3/4}\), the preimages of the entire principal subideal \((x)\) span at most one \(K\)-line on the hard classes. No bound is imposed on the units or other integral multipliers relating the image words.

For the union \(W\) of centered balls of the reduced shapes at the complete-list quasipolynomial radius there is also a counting version. The endpoint theorem makes \(W\) a universal set of size \(\exp(O(\log^2 n))\) in the fixed axes, independent of the input class. Each coordinate is at most \(\sqrt{NC}\) in absolute value, hence every nonzero determinant of a pair in \(W\) has house \(n^{O(1)}\). Its principal ideal has at most \(\exp(O(n))\) divisors since every odd prime ideal has norm at least \(2n+1\), while the exponent at the single dyadic prime contributes only a polynomial divisor count. If such a determinant belongs to \((x)I^{-1}\), that integral ideal divides the determinant and represents \([I]^{-1}\). Union over the pairs covers at most \(\exp(O(n+\log^2 n))\) classes, against \(|\mathcal H|\ge n^{n/4}\exp(-O(n))\). Thus, outside a fraction \(\exp(-\Omega(n\log n))\), all preimages in \(W\) of any one nonzero principal subideal \((x)\) are \(K\)-collinear, simultaneously for every surjection. [Divisor count for native readings](CLASS_COVERAGE_OF_ROUNDED_TENSOR_TREES_IN_NATIVE_READINGS.md).

## Why even one unit preimage can exist on every input

For every nonzero \(x\in I\), choose \(y\in I\) such that \((x,y)=I\), by CRT on the primes dividing \((x)I^{-1}\). With \(B=(x,y)\), choose \(a,b\in I^{-1}\) satisfying \(ax+by=1\). Thus \(F_0=(a,b)\) is a primitive section of \(B\), and \(B(1,0)=x\). This remains true while approximating an arbitrary original unary metric \(q_\alpha(z)=\operatorname{av}_\sigma\alpha_\sigma|\sigma z|^2\) to arbitrary relative precision up to scale. Keep \(B\) fixed and use the sections
\[
                   F_t=(a+ty,\ b-tx),\qquad t\in I^{-2}.
\]
In the real tensor of the field prescribe the conjugate-compatible values \(t_\sigma^*=D_0\sqrt{\alpha_\sigma}/\sqrt{|\sigma x|^2+|\sigma y|^2}\). Round in a fixed full ordinary basis of \(I^{-2}\). The errors in all embeddings are bounded independently of \(D_0\). The two-track site norm of \(F_t\) then differs from \(D_0\sqrt{\alpha_\sigma}\) by a bounded amount uniformly over sites for this input. Hence its squared Gram divided by \(D_0^2\) tends relatively to \(q_\alpha\). Since \(x\ne0\), the absolute value of \(b-tx\) grows linearly with \(D_0\) at every site. The ideal norm of \((b-tx)I\), the determinant ideal \(D\) for \(w=(1,0)\), tends to infinity. The affine decoding threshold can thus be met simultaneously.

This last construction uses \(x\) to choose the retraction and the embedding. For \(x\) an unknown minimum it establishes feasibility, while (1) provides a decoder when a qualifying embedding has actually been acquired. The inverse-class bound shows why a second short preimage cannot be inferred from this one even at large growing radii.


## What the standard one-row shear can and cannot supply

Fix \(a,b\in I^{-1}\) with \((a,b)=I^{-1}\), choose \(ac+bd=1\), and consider the usual primitive sections \(F_t=(a,b')\) with \(b'=b+ta,\ t\in R\). Fix a physical squared cap \(B_*>0\) in the original unary metric and an ambient coordinate bound \(q_0(u),q_0(v)\le C_0\) for the tested words \(w=(u,v)\), increasing \(C_0\) to at least one. Put
\[
 m_*=\max_\sigma\frac{|\sigma a|}{\sqrt{\alpha_\sigma}}\sqrt{B_*}+\sqrt{C_0},
 \qquad L_*=\sqrt{n C_0}.
\]
For any eligible \(x\), AM–GM and the triangle inequality give \(|N(ax-u)|^{1/n}\le m_*\). If \((ND_w)^{1/n}>m_*\) for \(D_w=(av-b'u)I\), the congruence \(ax-u\in D_w\) forces \(ax=u\). For \(\delta=av-b'u\ne0\) this would imply \(v-b'x=\delta/a\in\delta I\), hence \(1/a\in I\). It is impossible when \(aI\subsetneq R\).

This test holds uniformly at sufficiently large shear scale for every \(u\ne0\). Indeed \(|\sigma v|,|\sigma u|\le L_*\), and \(|\sigma u|\ge L_*^{-(n-1)}\) from its nonzero integer norm. Consequently it is sufficient that
\[
 \min_\sigma|\sigma b'|>L_*^{\,n-1}
 \left( L_*\max_\sigma|\sigma a|+\frac{m_*}{(NI)^{1/n}}\right).
\]
Then \(\delta\ne0\) and the norm test holds. The accurate-metric compiler achieves this bound at the same time as its relative Gram test by targeting \(b'_\sigma\) near \(D_0\sqrt{\alpha_\sigma}\), with site rounding errors bounded independently of \(D_0\). The logarithmic threshold has polynomial bit length in the written data including \(\log(2+C_0+B_*)\). One can take outward rational bounds for the algebraic data. For \(u=0\), use the initial retraction \((c-td,d)\) of \(F_t\) in (1). The set of possible source values is exactly \(v(d+a I^2)\), for every \(t\). Thus when \(aI\) is proper, increasing the standard shear past this threshold leaves only the second-track tests, on one fixed affine ideal coset multiplied by the listed values \(v\).

There is an input-derived control on **every** unary source. Let a finite bank \(W\subset R^2\) and a bound \(C_0\) as above be fixed before the following random choice. They may depend arbitrarily on the original input; a universal full reduced-axis list at centered quasipolynomial radius is one option. Take any nonzero \(a_0\in I^{-1}\) and set \(a=16a_0\), so \(aI\subseteq16R\). Draw \(b\bmod16 I^{-1}\) uniformly among the residues outside \(\pi I^{-1}\), where \(\pi=1-\zeta\). This costs constant expected trials. At the odd primes of \((a_0)I\) choose local generator residues for \(I^{-1}\) by the factor-free generator algorithm in the cubic-section theorem. The odd part is found by dividing off powers of the known ramified prime. Combine the two choices by ideal CRT. This ensures \((a,b)=I^{-1}\) with the prescribed dyadic marginal. Use any original incumbent for \(B_*\). Carry out the standard high-scale shear just described, enforcing any requested relative metric accuracy. The construction uses no original first. The input frame operations are polynomial in the binary data and precision; forming the bank is charged separately.

For a first \(x\), \(x\notin2I\) because division by two would give a shorter nonzero word. Thus \(e=v_\pi((x)I^{-1})\le n-1\). On \(I^{-1}/16I^{-1}\), multiplication by \(x\) followed by reduction modulo \(16R\) has image of size \(16^n/2^e\), since \(v_\pi(16)=4n\) and all other places disappear from the quotient. Conditioning on the dyadic generator condition costs a factor two. For every specified \(v\in R\),
\[
                     \Pr[bx=v\bmod16R]\le 2^{e+1}/16^n\le 8^{-n}.
\]
All words with \(u\ne0\) have already been excluded, uniformly in the sample. If \((0,v)\) hits \(x\) under any retraction, (1) gives \(b'x-v\in(av)I\subseteq16R\). Since \(tax\in16R\), this requires the event displayed above. There are at most \(3^n\) original firsts by packing open balls of radius one half the minimum length. The probability that any original first is obtainable from \(W\) under any integral native retraction of the output section is therefore at most \(|W|(3/8)^n\). This includes the complete quasipolynomial bank of centered reduced-shape short words in the fixed axes. A bank changed after seeing the dyadic sample needs a new count. The example shows why making a primitive section arbitrarily accurate, even on a very easy underlying lattice, cannot itself supply a short preimage from such a bank.

