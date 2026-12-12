# One affine list for Hermitian profiles near the arithmetic–geometric mean bound

Let \(K\) be a power-of-two cyclotomic field of degree \(n\ge4\), with ring \(R\), maximal real subfield \(M\) of degree \(m=n/2\), and complex conjugation denoted by a bar. Let \(I\) be a fractional \(R\)-ideal, \(\alpha\in M\) totally positive, and \(U>0\) a rational squared-norm cap. The original squared norm and determinant scale are
\[
 q_\alpha(x)=\operatorname{av}_{M}(\alpha x\bar x),\qquad
 g=g_\alpha(I)=\operatorname{GM}_{M}(\alpha)(N_K I)^{1/m}.
\]
For a nonzero word write \(C_x=(x)/I\), its integral cofactor ideal. Consider the words with \(q_\alpha(x)\le U\) and \(N_K C_x\ge D\), for an integer \(D\ge1\). A proven lower bound on every cofactor norm in a family lets this test cover that family. For example a required odd exponent in a relative norm ideal contributes the absolute norm of its prime to such a lower bound. The user of the theorem must establish which words the bound covers.

Put \(G=gD^{1/m}\). When \(U<G\) the proposed set is empty by the arithmetic–geometric mean inequality. For \(U\ge G\), put \(\delta=U/G-1\) and
\[
 L=2 U^2\min(m,\,2+2m\delta)\delta .
\]
For every fixed rational \(C>0\), the test \(L\le Cg^2\) permits one bounded-error complete affine-ball call on a standard marked unary \(K\)-ideal to acquire a list containing **all** profiles \(h=x\bar x\) in this set. The bit cost of this call is \(2^{O_C(\log^2(2n))}\operatorname{poly}(\beta)\) at fixed confidence, where \(\beta\) includes the written cap and floor. At \(U=G\) the sole possible profile is obtained by direct division. The field and all inputs in this call are available before any choice of real ideal parity or conjugate prime above a split site.

## Concentration and the original affine call

For an eligible word put \(s_i=\sigma_i(\alpha h)/U\) at the \(m\) real places. All are positive, their average is at most one, and
\[
 \operatorname{GM}(s)=g(N_K C_x)^{1/m}/U\ge (1+\delta)^{-1}.
\]
For \(\phi(s)=s-1-\log s\), this gives \(\sum_i\phi(s_i)\le m\log(1+\delta)\). Individually \(s_i\le m\); also \(\log s\le s/2\) and \(\phi\ge0\) give \(s_i\le2+2m\delta\). Integration of \(\phi'(s)=(s-1)/s\) gives \((s-1)^2\le2\max(1,s)\phi(s)\) on either side of one. Therefore
\[
 \operatorname{av}_M(\alpha h-U)^2\le
 2U^2\min(m,2+2m\delta)\log(1+\delta)\le L.
\]
Here the left side denotes the average of the squared coordinate deviations. Equality \(U=G\) forces every \(s_i=1\), so test \(h=U/\alpha\) directly.

Compute \(J_0=N_{K/M}I\). The identity \((h)=J_0N_{K/M}C_x\) gives \(h\in J_0\). List in \(J_0R\) about the rational field center \(U/\alpha\), with positive invariant metric \(\alpha^2\). For real \(h\) its cost is the displayed squared deviation. By transitivity of ideal norms the squared determinant scale of this new problem is
\[
 g_{\alpha^2}(J_0 R)=\operatorname{GM}_{M}(\alpha)^2
             (N_M J_0)^{2/m}=g^2.
\]
Thus the test allows the original fixed-radius affine-list theorem. To supply a rational radius, express the affine cost in an ordinary integral basis of \(J_0R\) and clear all denominators of its coefficients by \(d_0\). List to \(d_0^{-1}\lfloor d_0 Cg^2\rfloor\). The rational value grid retains every eligible point on the boundary. The scale powers \(g^m\) and \(G^m\) are rational, so the floor and comparisons use exact algebraic arithmetic of degree at most \(m^2\) and polynomial bit cost. A zero list radius can be handled by exact center membership. Charge all nonreal and extraneous results in the list cost. [Complete affine balls in every fixed cyclotomic module rank](COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md)

## Original words and the cost of split-prime choices

Keep the totally positive real list entries in \(J_0\) with \(\operatorname{av}_M\alpha h\le U\) and \(N_M(h)/N_K I\ge D\). For each retained profile acquire the integral ideal \((h)/J_0\), factor it, and test its upper allocations by the prescribed-profile algorithm. An inert exponent must be even, a ramified exponent has a unique lift, and a split exponent \(e\) has \(e+1\) allocations. Prefixes with the same ideal class and conjugate product have a norm-one transport, so one representative per class suffices for one word when the final predicates depend only on the profile. Charge all reached prefix classes and the labels actually returned. In the three-quadratic-subfield family with common real base \(B\), membership depends only on \(N_{M/B}h\) relative to the seed and the bank. A generic word-dependent restriction may require further state or all outputs. [Prescribed-profile recovery and its costs](ONE_LIST_FOR_ORIGINAL_HERMITIAN_PROFILES_OF_PRESCRIBED_REAL_IDEAL_PARITY.md) and [three-subfield membership](THREE_QUADRATIC_SUBFIELDS_PARITY_CONSTRAINTS_AND_ORIGINAL_SHORT_WORD_SEARCH.md)

In degree four take \(K=\mathbb Q(\zeta_8)\). Choose \(t\) distinct primes \(p_i\equiv1\pmod8\) and one upper prime \(P_i\) at each. Put \(A=\prod_iP_i\), \(D=\prod_i p_i\), \(I=A^{-1}\), and \(\alpha=1\). The three-subfield family of the seed one has rational square field norm. Its cofactor norm consequently has odd exponent at every \(p_i\), and is at least \(D\). Here \(G=1\) and \(U=1\) gives the unique profile one. For every independent conjugate switch \(P_i\leftrightarrow\bar P_i\) let \(A'\) be the resulting ideal. The fractional ideal \(I A'\) is principal since this field has class number one, and its conjugate product is the unit ideal. A generator can be scaled to have absolute square one because every totally positive real unit is a square. Each switch therefore yields a word in \(I\) in the specified family and on the boundary. Distinct cofactors give distinct root-of-unity orbits. One profile covers at least \(2^t\) such orbits. In this example a single representative per ideal class suffices for one original answer, while an all-ties request incurs the actual output cost.

The example also permits a positive-width cap. Take \(U=1+1/(16D)\). Since \(m=2\), the proposed radius is \(4U^2/(16D)<1/D=g^2\) for \(D\ge17\). Moreover \(DJ_0\) is integral and the original squared grades lie in \((2D)^{-1}\mathbb Z\). The family therefore has precisely grade one in this cap, with the same switch choices, even as \(U/g\) becomes arbitrarily large.

The test uses a numerical lower bound on cofactor norms without requiring a complete real parity pattern. Its radius condition and the cost of attaining a profile remain separate hypotheses for general input. A high minimum in the unrestricted lattice alone supplies neither hypothesis.
