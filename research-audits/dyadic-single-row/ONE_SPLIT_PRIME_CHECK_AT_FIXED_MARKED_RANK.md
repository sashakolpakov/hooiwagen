# One degree-one prime check at arbitrary fixed marked rank

Given a rank-\(r\) projective lattice over \(R=\mathbb Z[\zeta_{2n}]\) by its ordinary rational Gram \(G\) and dyadic mark, one can produce an exact shortest-vector equivalent instance
\[
    \{(z_1,\ldots,z_r)\in R^r:\ z_r(a)=0\bmod p\},\qquad q'(z),
\]
where \(p\equiv1\bmod2n\) is a single rational prime, \(a\in\mathbb F_p\) has order \(2n\), and \(q'\) is a positive rational mark-invariant Gram on the ambient coefficient space. Both directions of the isometry are explicit and preserve all lengths. The reduction takes expected classical polynomial bit time; \(\log p\) is bounded by a fixed polynomial in \(n\), independently of the input basis height. This is a Steinitz form with a degree-one prime chosen in its specified class. The metric \(q'\) can contain interactions among all coordinates. Exact SVP on these instances in \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta)\) is equivalent under this reduction to the original fixed-rank question. [Prescribed-class prime sampler](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md) · [Stronger canonical metric in the integral unimodular unary case](HIDDEN_UNIMODULAR_REDUCTION_TO_ONE_SPLIT_PRIME.md)

## Splitting off the fractional ideals

Take a rational field chart by selecting \(r\) vectors whose mark orbits form a rational basis. Let \(L_i=L\cap K^i\), using the first \(i\) chart coordinates, and \(I_i\) be its last coordinate image. These are all computed by HNF from the original lattice. Projection \(L_i\to I_i\) has kernel \(L_{i-1}\) and splits \(R\)-linearly because the nonzero fractional ideal \(I_i\) is projective over the Dedekind domain \(R\). Compute a section by writing an unknown integer matrix in the ordinary lattice bases, imposing the right-inverse equation and commutation with the two mark matrices, and solving the linear Diophantine system. Thus the sum of the sections maps \(\bigoplus_i I_i\) isomorphically onto the input. All systems use original flag lattices, which prevents growth from repeatedly changing the flag basis. Bit sizes and solution costs are polynomial by integer normal forms.

For any fractional ideal \(J\), LLL on the ordinary coefficient lattice \(J^{-1}\) gives a nonzero \(d\) with \(dJ\) integral of norm at most \(2^{n(n-1)/4}\). Indeed \(|Nd|\le q(d)^{n/2}\) and the ordinary LLL determinant bound uses \(\operatorname{covol}(J^{-1})=1/NJ\). Store every reducing scalar as part of the chart. The HNF of a reduced integral ideal has polynomially many bits in \(n\) alone.

## Combining two ideals without factoring

For integral \(A,B\) we can replace \(B\) by \(B'=yB\) integral with \(A+B'=R\). For \(A=R\) take \(y=1\). Otherwise take a \(\mathbb Z\)-basis \(b_i\) of \(B^{-1}\), and \(C_i=b_iB\). The \(C_i\) are integral and their sum is \(R\). Start with \(J=A,\ k=\lceil\log_2 NA\rceil\). For each \(i\) set \(J_{\rm bad}=J+C_i^k,\ J_i=J/J_{\rm bad}\), then replace \(J\) by \(J_{\rm bad}\). At each prime of the old \(J\), the full prime power goes to \(J_{\rm bad}\) if \(C_i\) is divisible there, and otherwise to \(J_i\). Indeed its exponent is at most \(k\). The nonunit \(J_i\) are pairwise coprime with product \(A\); no factors remain after the last basis element. By CRT choose \(y\in B^{-1}\) with \(y=b_i\bmod J_i B^{-1}\) on these factors, solving linear congruences by normal forms. At each prime dividing \(A\), the corresponding \(b_i\) generates \(B^{-1}\) locally, so \(yB\) is coprime to \(A\). The powers and the CRT calculation have polynomial bit cost.

Choose \(a_0\in A,c_0\in B'\) with \(a_0+c_0=1\). The concrete isomorphism to \(R\oplus AB'\) is
\[
     (u,v)\longmapsto (u+v,\ c_0u-a_0v),\qquad
     (t,w)\longmapsto (a_0t+w,\ c_0t-w).
\]
Iterate and reduce the accumulated ideal after each join. The operands of each join can first be reduced by the LLL step; after this step their coefficient input size depends polynomially on \(n\) alone. The stored matrices and original basis changes compose with polynomial bit growth: there are \(O(r)\) factors of bounded binary height, in the power basis of a ring with signed cyclic multiplication. Thus this constructs \(R^{r-1}\oplus J_*\) and its physical transport with a reduced integral \(J_*\). No hypothesis on equality of ideal classes was used. The module decomposition itself is the usual Steinitz theorem.

Polynomial algorithms for module normal forms and reductions to free modules give the earlier context. Earlier split-check constructions with the standard metric use additional tracks. The transported dense Gram allows the prime substitution at the original rank. [Biasse–Fieker–Hofmann, module HNF](https://arxiv.org/abs/1612.09428) · [De Micheli–Micciancio–Pellet-Mary–Tran, reductions to free modules](https://eprint.iacr.org/2023/886) · [Standard-metric single split syndrome](../../SINGLE_SPLIT_SYNDROME_REDUCTION.md) · [Earlier exact-grade reduction](../../EXACT_GRADE_ONE_CHECK.md)

## Replacing the last coordinate

Apply the class-prescribed sampler once to \(J_*\). It gives \(P=xJ_*=(p,\zeta_{2n}-a)\); its input size after reduction, and therefore the prescribed output bit cap, are polynomial in \(n\). Multiply the last coordinate by \(x\). If \(\Phi\) is the composed field-linear map from the source, put \(q'(z)=q(\Phi^{-1}z)\) by rational matrix arithmetic. The last ideal is characterized exactly by the one evaluation check. Conversely a one-check instance is a marked lattice with an ordinary rational basis obtainable by HNF. This proves the equivalence, including recovery of witnesses. A unit-cost enumeration of \(p\) syndrome states would not have the required binary-height bound.

One can also move the congruence into the metric at the cost of one additional ring coordinate. The surjection \((u,v)\mapsto pu+(\zeta_{2n}-a)v\) from \(R^2\) to \(P\) splits over \(R\), with an explicit integral section from the same linear equations as above. Extend it by identity on the other coordinates to a surjection \(T\) and section \(S\). On \(R^{r+1}\) take
\[
       q''(z)=q'(Tz)+W q_0(z-STz)
\]
where \(q_0\) is the standard sum of coefficient squares and \(W\) exceeds a verified nonzero incumbent in the target. The residual is integral and has grade at least one whenever nonzero. All shortest vectors are therefore exactly the section lifts of the physical winners. This last observation is a split-projective lift and supplies no bound for optimizing an arbitrary dense \(q''\).
