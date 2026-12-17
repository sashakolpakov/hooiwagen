# Finite-cap arithmetic certificates and original-word recovery

Alexander Kolpakov — Advent 2026

Working Chapter 47, 11 December 2026.

[Chapter 46](CONVEX_ORIGINAL_CAPS_AND_ACQUIRED_EQUATIONS.md) acquired a metric whose evaluation bound holds throughout a continuous convex cap. Actual lattice words satisfy additional arithmetic inequalities: an integer \(t\) always has \(t(t-1)\ge0\), although the real interval between zero and one does not. This chapter uses such information in a finite polynomial certificate and retains the exact original source and objective.

There are now two acquired outcomes. A passing metric has a complete original-word algorithm: a canonical prefix, a scalar affine-ball list, or a small physical-fiber search. In a specifically constructed scalar-menu class, every failed test instead supplies exact rational normalized positive moment data whose original mean energy is at most the queried grid grade plus one quarter of the grade spacing. This second outcome is obtained by an explicit classical convex computation, without assuming a representing measure or a hidden shortest shell.

The moment data have further exact terminals. Small covariance rank leads to an original closest-vector problem; flat moments admit complete atom extraction; a negative polynomially weighted integer gap gives an original-valid cut. Two additional tests acquire a scalar inverse-covariance metric or an integral content-normalized statistic from the same query. When their measured gates pass, complete unary lists and actual original inverses return a competitor or a cap-valid cut negative at that unchanged query. We prove the formation, readout and bit costs, with every zero exclusion, false candidate and list-completeness error charged. For the homogeneous marked-lattice task, a certified score frame also gives one orbit-constant quartic tag with a complete inverse on every written small affine tag plane. A controlled first covariance replacement retains one projector statistic at rank at most eight; cuts obtained from a later replacement are still tested at the unchanged original query. A primitive-domain version reduces the tag modulus to a linear function of the certified score bound while retaining every first. Covariance objectives can be optimized before exact low-rank compression, and small positive conjugate labels give a separate complete linear-fiber reader.

A separate complete-list theorem now handles every fixed native rank and every fixed multiple of the least squared canonical slope, at arbitrary rational targets. It applies to nonfree modules and arbitrary positive rational invariant metrics. Its equations, dyadic residue covers and original affine lifts are acquired from the input. Section 19H proves this full fixed-rank result from the earlier unary, projective and curve constructions. The rank and radius multiple are fixed before the degree varies; the parameter constants can be extremely large and give no practical efficiency or unrestricted high-minimum guarantee.

A weighted coefficient bank also gives a quantified growing unary cutoff, with a general quasipolynomial clock and an absolute exponent on the original input height. Combining its complete list with the primary independent-vector and closest-vector routines yields an approximation guarantee on every unary input. The SVP branch is exact if its complete cutoff list contains a nonzero point; the CVP branch is exact if its complete cutoff list contains any point. The fallback carries the explicit length factor, not an unrestricted exact-minimum claim.

A shared finite menu also makes the homogeneous rank-two cutoff tend to infinity, with a uniform quasipolynomial clock and an absolute original-height exponent. Its full multihomogeneous value lattice protects saturated lines through their actual content ideals; both the binary equation and every resulting unary list are paid at the same cutoff. It gives an all-input rank-two SVP length factor tending to zero relative to the field degree. This predecessor by itself is not a growing affine rank-two theorem; Section 19I supplies the later all-rank growing cutoff and approximation result. Neither gives unrestricted exact minimum recovery.

Mixed bracket forms give a further fixed-radius extension. A supplied geometrically integral spanning curve admits complete line lists at every fixed determinant multiple. Without a supplied curve, the resulting homogeneous bounds are every fixed ratio below \(\exp(5/6)\) in rank three and below \(\exp(3/4)\) in every fixed native rank. An actual tag-one construction also gives complete affine balls through \(1.34\,s_1(L)\) in rank two and \(1.28\,s_1(L)\) in higher fixed ranks, at arbitrary rational targets. Section 19H removes these numerical radius restrictions for every fixed native rank, using a dichotomy on the acquired joint variety. Section 19H alone gives a fixed-multiple theorem; Section 19I separately supplies uniform growing affine cutoffs and improves the approximation factors.

Section 19I then converts complete affine lists into Gaussian sampling on every canonical prefix, including unequal slopes. Pooling all quotient cuts gives approximation of arbitrary-target CVP and all ordinary successive minima. For unary inputs the explicit cutoff improves the length factor to \(O_\varepsilon(N/R_\varepsilon(N))\). A separate height reduction and budgeted uniform program give every fixed native rank an input-reported affine cutoff with a uniformly diverging worst-case lower bound, and an all-input \(o_r(N)\) length approximation, at \(2^{O_r(L^2w(N))}\operatorname{poly}_r(\beta)\), where \(L=\lceil\log_2(2N)\rceil\) and any efficiently computable \(1\le w(N)\le L\) tends to infinity. The reported cutoff is not asserted to equal \(w(N)\). These conclusions still leave unrestricted exact minima and practical running times open.

The ordinary physical certificate degree, the native coefficient rank and the original binary height remain separate. Metric and moment acquisition are classical after the stated source data are present. Their original-word algorithms use the quantum constructions already developed in [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md), the complete unary decoder, and the charged ordinary CVP algorithms. No new quantum primitive is introduced.

The distinction between a competitor and a first is essential. A candidate through the unknown first grade is a first; a candidate through a larger trial grade need not be. The chapter gives robust grade search when a first-bearing metric margin is proved. It does not guarantee low rank, flatness, a passing covariance/content gate, a useful negative localizer or a bounded number of refinements on every failed test. These are the remaining requirements for turning the new acquired data into unrestricted exact minimum recovery.

## 1. Sources, targets, and three different dimensions

Let
\[
 K=\mathbb Q(\zeta_{2N}),\qquad
 R=\mathbb Z[\zeta_{2N}],\qquad N\ge2\text{ dyadic},
 \qquad \operatorname{av}=N^{-1}\operatorname{Tr}_{K/\mathbb Q}.
 \tag{47.1}
\]
An attained rational affine lattice \(\mathcal L\) is supplied by an offset and an ordinary integral basis. Use its actual integer coordinates \(y\in\mathbb Z^d\). The unchanged original objective is
\[
 q(y)=E+(y-p)^{\mathsf T}G(y-p),\qquad
 G=G^{\mathsf T}>0,\quad E\ge0,
 \tag{47.2}
\]
with rational data. A written rational polytope \(P\) specifies the branch, and
\[
 C_U=P\cap\{q\le U\},\qquad 0\le U\le U_{\max}.
 \tag{47.3}
\]
The positive incumbent \(U_{\max}\) is written; its attaining original word may belong to another branch. Exact affine equalities may first be eliminated. A zero-dimensional source is tested directly. No continuous interior or actual point in \(C_U\) is assumed.

A rational affine packing \(Y:\mathbb Q^d\to K\) is injective, and its exact inverse on its image is retained. The constructions in Chapters 43–46 supply this interface also for ordinary lattices without a pre-existing field action. The packed additive source need not be an ideal.

Initially use a nonconstant polynomial \(g\in K[X]\), of degree \(D\), a field center \(z\), and the feature
\[
 v(y)=\bigl(1,g(Y(y))-z,\ldots,(g(Y(y))-z)^T\bigr)^{\mathsf T}.
 \tag{47.4}
\]
Put \(e=DT\), \(u=T+1\), and choose a separate integer \(s\ge e\). The relevant sizes are

| Quantity | Meaning |
| --- | --- |
| \(d\) | ordinary physical source dimension |
| \(N\) | degree of the packing field |
| \(u=T+1\) | native rank of the coefficient module |
| \(Nu\) | ordinary coefficient dimension |
| \(2s\) | maximum degree of the positivity certificate |
| \(W=\binom{d+s}{s}\) | size of its real monomial Gram matrix |

Increasing \(s\) does not enlarge the coefficient rank \(u\). Increasing \(T\) does. Both costs will be charged.

Fix a protected subset
\[
 \mathcal A\subseteq\mathcal L\cap C_{U_{\max}}.
 \tag{47.5}
\]
The set need not be enumerated. It may be the whole actual cap, or only the original firsts remaining after explicitly saved exceptions. Supply written rational polynomials \(h_1,\ldots,h_m\), of degree at most \(2s\), with proofs that
\[
 h_j(y)\ge0\qquad(y\in\mathcal A).
 \tag{47.6}
\]
These polynomials, their sign justifications, the target subset and the budget are fixed before the energy search.

Here is the main conditional guarantee. For the bounded class constructed below, let \(D_M^*(U)\) be its optimal ordinary coefficient determinant. If a branch protects an original first of grade \(\mu\) and
\[
 D_M^*(\mu)<1-2\eta,\qquad 0<\eta\le\tfrac14,
 \tag{47.7}
\]
the algorithm recovers an original minimum at the stated finite cost. For the scalar and conjugate-feature terminals, explicit larger thresholds replace one. The algorithm does not need \(\mu\), a named protected word, or a test recognizing an occupied branch.

**Acquired alternative at every queried grade.** Under the actual source and scalar-fiber interfaces of Section 12, choose the structural floors, budgets and independent radial budget as in Section 13. At every original grid grade \(U\), a bounded classical computation returns either a passing scalar menu or an exact rational functional \(\ell\) satisfying
\[
 \ell(1)=1,\qquad M_s(\ell)\succeq0,\qquad
 \ell(q)\le U+\frac1{4D_q}.
\]
Here \(M_s(\ell)\) records the values \(\ell(y^{\alpha+\beta})\) for monomials of degree at most \(s\), and \(D_q\) clears the objective in the actual integer source coordinates. Its positivity means that \(\ell(p^2)\ge0\) through degree \(2s\); it does not by itself give a probability measure on original words. Sections 13--15 prove acquisition; Sections 16--19C develop the original word-or-cut terminals, with each complete-list confidence and cap-validity scope stated separately. The budget is constructed for this theorem, rather than being an arbitrary previously chosen finite budget.

## 2. Acquiring arithmetic inequalities and retaining exceptions

An affine reading \(\ell\) is integral on \(\mathcal L\) precisely when its value at the supplied offset and its values on the difference basis are integers. This is an exact rational test. For every written integer \(k\),
\[
 (\ell-k)(\ell-k-1)\ge0
 \tag{47.8}
\]
on all source words. Products of these gaps, squares, and nonnegative branch clauses are permitted when their degree and expanded list size are charged. A complete gap list over a numerical range \([-B,B]\) costs \(O(B+1)\) per reading; binary length alone does not pay that enumeration. Section 17 later gives a different operation: exact separation of all integer indices in a dual moment query, without writing that entire primal predicate bank.

The published singleton-chamber construction supplies short integral readings with polynomial numerical first-word range on its declared successful preprocessing event. This is useful input to (47.8). It does not supply the actual values of those readings at the isolated word.

There is a second source of predicates that is valid only on firsts. Here “first” means a nonzero minimum of the original homogeneous lattice, even when the current branch is an affine section. For an affine or constrained original optimization problem, the move must preserve that original admissible domain before optimality implies the sign below. Preservation of the ambient lattice alone does not replace this requirement. Let \(A\) be an injective rational linear map preserving the original lattice, and let \(w\) be an actual original lattice word. Every original first \(x\) with \(Ax+w\ne0\) satisfies
\[
 q(Ax+w)-q(x)\ge0.
 \tag{47.9}
\]
The zero image is an exception, not evidence for this inequality. Solve \(Ax=-w\) rationally, test original membership and nonzeroness, and save any solution through the incumbent. For a finite move bank, put all such solutions in a separate candidate pool. Define \(\mathcal A\) to be the original firsts in the branch excluding that pool. Then every predicate (47.9) is valid on \(\mathcal A\). If an excluded word is first, it is already available for original comparison. Otherwise every first remains protected. No polynomial disjunction is needed.

The move bank itself must be acquired. One priced construction is the public [low-rank affine-move portfolio](../research-audits/dyadic-single-row/LOW_RANK_AFFINE_MOVES_AND_NECESSARY_INEQUALITIES_ON_FIRST_WORDS.md). For completeness, let \(M_0\) be a nonzero written ordinary rank-\(k\) correction lattice with \(k\ge1\), let \(m_0=\mu(M_0)\), and verify \(\|A\|_{q\to q}\le C\). Through an incumbent at most \(m_0\), every lowering correction satisfies
\[
 \|w\|\le(C+1)\sqrt{m_0}.
\]
Choose \(t=1+\lfloor2(C+1)\rfloor\). A closed ball of that radius contains at most one point in each coset of \(tM_0\): two would have distance both at most \(2(C+1)\sqrt{m_0}\) and at least \(t\sqrt{m_0}\). One exact rank-\(k\) CVP call per coset therefore lists all corrections, including ties. Exact fixed-rank SVP supplies \(m_0\). The price is
\[
 (1+C)^{O(k)}2^{O(k)}\operatorname{poly}(\text{written height},d).
 \tag{47.10}
\]
For the rank-zero correction lattice, test its sole correction zero directly, without defining or computing a nonzero minimum. The numerical \(C\), every selected sublattice, and every rejected trial are charged. This proves acquisition of the predicates; it does not prove local optimality implies global optimality.

## 3. The whole-source coefficient module and the metric convention

For (47.4), acquire
\[
 \Lambda_g^{\rm un}=\{P_0\in K[S]:\deg P_0\le T,
                           P_0(g(Y(\mathcal L)))\subseteq R\}.
 \tag{47.11}
\]
This is integrality on the entire unbounded source. In actual integer coordinates, the composition has total degree at most \(e\). Its values on the Newton simplex
\[
 \alpha\in\mathbb Z_{\ge0}^d,\qquad |\alpha|\le e
 \tag{47.12}
\]
determine all forward differences. Integral values there are equivalent to integral values at every integer point, because all multivariate binomial coefficients are integers even at negative arguments. Clearing denominators and taking an integral dual by HNF gives \(\Lambda_g^{\rm un}\).

The module has full native rank \(u\). Indeed a nonzero coefficient polynomial cannot vanish identically on the infinite image of a nonconstant affine line under \(g\circ Y\). The generic acquisition price is
\[
 (d+N+e+1)^{O(e+1)}\operatorname{poly}(\beta).
 \tag{47.13}
\]
This is independent of the auxiliary order \(s\). Faster unary q-ordering methods may be used under their established input hypotheses; they are not needed for the bound here.

The feature (47.4) uses the centered variable \(S=g(Y)-z\), so its operative coefficient module must be transported into that basis. Define
\[
 \tau_zP(S)=P(S+z),\qquad
 \Lambda_g:=\tau_z\Lambda_g^{\rm un}
   =\{P_c:\deg P_c\le T,\ P_c(g(Y(\mathcal L))-z)\subseteq R\}.
\]
Indeed \(P_c=\tau_zP_{\rm old}\) satisfies
\(P_c(g(Y)-z)=P_{\rm old}(g(Y))\), and the inverse is
\(P_{\rm old}(T)=P_c(T-z)\). Apply this exact field translation to every acquired basis vector BEFORE forming coefficient Grams or running a canonical algorithm. If \(C_z\) is its ordinary rational coefficient matrix and \(B_{\rm un}\) the acquired ordinary basis, the centered basis is \(B_c=C_zB_{\rm un}\); a centered coefficient metric \(H_{\rm ord}\) therefore gives the actual Gram \(B_c^{\mathsf T}H_{\rm ord}B_c\). Equivalently its unshifted-coordinate metric is \(C_z^{\mathsf T}H_{\rm ord}C_z\).

The translation is triangular with diagonal one over \(K\), and hence has ordinary determinant one. Thus the raw coefficient determinant is unchanged, although the basis and metric coordinates must be changed. Its binomial coefficients and powers of the written center have polynomial bit cost in the numerical degree and written heights. From this point onward, \(\Lambda_g\) denotes this centered module.

We use one convention throughout this chapter. A positive Hermitian value matrix \(Q\) gives
\[
 \Psi_Q(y)=\operatorname{av}\bigl(v(y)^*Qv(y)\bigr).
 \tag{47.14}
\]
Coefficient evaluation is bilinear, \(a^{\mathsf T}v\). Its coefficient metric is therefore
\[
 H=\overline{Q}^{\,-1},
 \tag{47.15}
\]
so that its squared dual evaluation norm is \(v^*Qv\). This is equivalent to the \(v^{\mathsf T}H^{-1}\bar v\) convention of Chapter 46. A center computed in one convention must not be inserted into the other without conjugating.

Let \(Q_{\mathrm{ord}}\) be the normalized-trace ordinary matrix of \(Q\), of size \(D_0=Nu\), and let \(J_0\) be the simultaneous signed scalar rotation on its tracks. Compatibility is the rational linear condition
\[
 J_0^{\mathsf T}Q_{\mathrm{ord}}J_0=Q_{\mathrm{ord}}.
 \tag{47.16}
\]
The ordinary realization is linear and reconstructs one \(K\)-Hermitian matrix. The real coefficient vector of \(v(y)\) is \(Fv_s(y)\), where \(v_s\) lists all monomials of degree at most \(s\) and \(F\) is rational. Thus
\[
 \Psi_Q(y)=v_s(y)^{\mathsf T}F^{\mathsf T}
                       Q_{\mathrm{ord}}Fv_s(y).
 \tag{47.17}
\]
All entries and expanded coefficients are retained exactly.

If \(K_\Lambda\) is the raw ordinary Gram determinant of \(\Lambda_g\), then conjugation has ordinary determinant of absolute value one and
\[
 \mathcal D(Q)=\det G_{\Lambda_g,H}
             =K_\Lambda/\det Q_{\mathrm{ord}}.
 \tag{47.18}
\]
No source ideal factor or affine offset is discarded.

## 4. Fixed budgets and an identity that survives energy search

Introduce nonnegative scalars \(\lambda,\mu_1,\ldots,\mu_m\) and a symmetric \(W\)-by-\(W\) matrix \(Z\). Impose the polynomial identity
\[
 1-\Psi_Q+\lambda\bigl((1+q)^s-(1+U_{\max})^s\bigr)
       -\sum_j\mu_jh_j=v_s^{\mathsf T}Zv_s.
 \tag{47.19}
\]
Its coefficient equalities do not depend on the queried grade. At grade \(U\), require
\[
 S_U=Z+\lambda\Delta(U)e_0e_0^{\mathsf T}\succeq0,\qquad
 \Delta(U)=(1+U_{\max})^s-(1+U)^s,
 \tag{47.20}
\]
where \(e_0\) denotes the constant monomial. Equation (47.19) then becomes an SOS identity with \((1+U)^s\) in place of \((1+U_{\max})^s\).

For a protected word through \(U\), the energy term is nonpositive, all \(h_j\) are nonnegative, and the SOS is nonnegative. Hence \(\Psi_Q\le1\). This implication uses no sign information at nonlattice points.

Choose a rational budget \(M\) and impose
\[
 0\preceq Q_{\mathrm{ord}}\preceq MI,\quad
 -MI\preceq Z\preceq MI,\quad
 0\le\lambda,\mu_j\le M.
 \tag{47.21}
\]
The bounded variable is \(Z\), not the changing \(S_U\). Lowering \(U\) adds a positive semidefinite matrix to (47.20), so every certificate remains feasible at every smaller grade with exactly the same bounded variables. This gives genuine nesting even when the cap is empty, tangent or supported only on lattice points.

Only \(\log(2+M)\) is charged numerically in optimization. This does not assert that a useful unknown certificate fits a particular budget.

### A strict rational baseline without target points

Rational LDL gives an invertible rational affine coordinate change in which
\[
 q=E+\sum_i d_iw_i^2,\qquad d_i>0.
\]
The multinomial expansion of \((1+E+\sum_i d_iw_i^2)^s\) has a positive coefficient on every squared monomial of degree at most \(s\). Pulling its positive diagonal Gram back gives
\[
 (1+q)^s=v_s^{\mathsf T}Cv_s,\qquad C>0
 \tag{47.22}
\]
with rational entries. Let \(c_0>0\) be a rational lower eigenvalue bound, for example \(\det C/(\operatorname{tr}C)^{W-1}\).

Write \(h_j=v_s^{\mathsf T}H_jv_s\) by splitting each monomial into factors of degrees at most \(s\). The \(H_j\) need not be positive. Acquire rational operator-norm bounds \(B_j\ge\|H_j\|\) and \(R_F\ge\|F^{\mathsf T}F\|\) from absolute entries. Define
\[
 \lambda_0=\frac1{4(1+U_{\max})^s},\qquad
 t_0=\frac{\lambda_0c_0}{4(1+R_F)},\qquad
 Q_0=t_0I,
 \tag{47.23}
\]
and, when \(m>0\),
\[
 \mu_{j,0}=\frac{\lambda_0c_0}{16m(1+B_j)}.
\]
Set
\[
 Z_0=\lambda_0C-t_0F^{\mathsf T}F
       +\tfrac34e_0e_0^{\mathsf T}-\sum_j\mu_{j,0}H_j.
 \tag{47.24}
\]
This satisfies (47.19) exactly, and
\[
 Z_0\succeq\tfrac12\lambda_0c_0I+
                  \tfrac34e_0e_0^{\mathsf T}>0.
\]
The estimate follows by charging at most \(\lambda_0c_0/4\) to the feature matrix and at most \(\lambda_0c_0/16\) to all predicate Grams. No target-node interpolation is involved.

For a rational \(B_Z\ge\|Z_0\|\), every
\[
 M\ge M_0=4\left(1+t_0+\lambda_0+
                         \sum_j\mu_{j,0}+B_Z\right)
 \tag{47.25}
\]
puts this baseline strictly inside the scalar and matrix bounds. Its positivity remains strict at every \(U\), because \(S_{U,0}\succeq Z_0\). All logarithmic slack bounds have polynomial height in the expanded data.

## 5. A finite rational optimizer

Let \(\operatorname{OPT}_M(U)\) be the maximum of \(\det Q_{\mathrm{ord}}\) in (47.16), (47.19)–(47.21). This is a compact set with nonempty relative interior. Real optimal variables can be approximated by rational feasible ones after mixing with the rational strict baseline, so the real optimum is the relevant limit for rational acquisition.

Put
\[
 \ell=t_0^{D_0},\qquad
 \lambda_*=\ell/M^{D_0-1}.
 \tag{47.26}
\]
The optimum lies in \([\ell,M^{D_0}]\). Every maximizing \(Q_{\mathrm{ord}}\) has least eigenvalue at least \(\lambda_*\), since its other eigenvalues are at most \(M\). Adding
\[
 Q_{\mathrm{ord}}\succeq(\lambda_*/8)I
\]
therefore preserves the optimum and leaves the baseline strict.

Eliminate the rational coefficient and compatibility equalities once. In the resulting affine equality space, the baseline is the origin, the budget gives a finite enclosing radius \(R_{\mathrm{out}}\), and the explicit slacks give an inner radius \(\rho_0>0\). For (47.20), use the common variation bound involving \(\Delta(0)\); it controls every grade. All coordinate-map norms and logarithms of these radii have polynomial written height. A zero-dimensional equality space is simply tested.

To price approximation near a possibly singular boundary optimum, choose
\[
 a=\eta/(8D_0),\qquad
 h=\min\{a\rho_0/2,\ a\lambda_*/(2C_Q)\},
 \tag{47.27}
\]
where the positive rational \(C_Q\ge1\) bounds the matrix change per equality-coordinate displacement. Mix an optimal full certificate \(x_*\) with the baseline \(x_0\):
\[
 x_a=(1-a)x_*+ax_0.
\]
Convexity supplies a feasible ball of radius \(a\rho_0\) there. On the smaller radius \(h\), the matrix is at least \((1-3a/2)Q_*\), so its determinant exceeds \((1-\eta)\operatorname{OPT}_M(U)\). The center \(x_a\) is used only in the proof.

At a rational query, exact symmetric elimination either verifies each PSD condition or gives a rational negative quadratic witness. Scalar constraints are rational. If all constraints hold but \(\det Q_{\mathrm{ord}}<b\), matrix AM–GM gives the valid central cut
\[
 \operatorname{tr}(Q_{\mathrm{ord}}^{-1}X_{\mathrm{ord}})
       \ge D_0
 \tag{47.28}
\]
for every candidate with determinant at least \(b\). Indeed the determinant ratio is greater than one, so the trace of the relative positive matrix exceeds its dimension.

The rounded rational ellipsoid algorithm proved in Chapter 46 now returns an exact feasible witness or certifies that the target has no radius-\(h\) ball. The latter answer implies \(b>(1-\eta)\operatorname{OPT}_M(U)\); it is not an exact emptiness answer. Bisect \([\ell,M^{D_0}]\), keeping the feasible lower witness, until the interval width is at most \(\eta\ell\). The output satisfies
\[
 (1-2\eta)\operatorname{OPT}_M(U)
    \le\det Q_{\mathrm{ord}}\le\operatorname{OPT}_M(U).
 \tag{47.29}
\]
If a negative answer occurs, its upper endpoint remains above \((1-\eta)\operatorname{OPT}\); if none occurs, the original upper bound does. Subtracting the final width proves (47.29), even when ambiguous threshold answers are not monotone.

This is a deterministic classical algorithm polynomial in \(W,N,u,s,m\), expanded coefficient heights, original input height, \(\log(2+M)\), and the written accuracy bits. It makes no numerical loop over a small eigenvalue, a large budget, or an unknown word count.

## 6. From a mean certificate to original words

For any fixed protected word, let \(A_\sigma\) be its local squared evaluation norm. The mean certificate implies
\[
 \operatorname{GM}_\sigma A_\sigma
      \le\operatorname{av}_\sigma A_\sigma\le1.
 \tag{47.30}
\]
Evaluation is an integral map \(\Lambda_g\to R\), because \(\Lambda_g\) was acquired on the entire source.

We recall the complete-prefix argument. Let a semistable canonical constituent have squared scale \(\lambda<1\). If evaluation there were nonzero, quotient by its saturated kernel. Semistability and multiplicativity of covolumes bound that quotient's squared scale by \(\lambda\). The evaluation operator changes a rank-one scale by at most the product of its local squared norm bounds. Its image is a nonzero integral ideal of \(R\), with coefficient squared scale at least one. Equation (47.30) therefore contradicts \(\lambda<1\).

After evaluation kills a term, it descends to the orthogonal quotient. Minimum-norm lifts do not increase the local operator bound. Induction kills the entire strict prefix, not just its first line. If
\[
 \mathcal D(Q)<1,
 \tag{47.31}
\]
that prefix is nonzero: the determinant scale of the whole module is the dimension-weighted geometric mean of the constituent squared scales.

Choose a nonzero centered polynomial \(P_c\) in the prefix. Then \(P_c(g(X)-z)\) is a nonzero polynomial of degree at most \(e\). Equivalently, first translate back to \(P_{\rm old}(T)=P_c(T-z)\in\Lambda_g^{\rm un}\) and factor \(P_{\rm old}(g(X))\). Classical exact factorization over the specified field lists all its roots in \(K\). Invert \(Y\), and test actual source membership, original clauses, original energy and nonzeroness. Constants, false field roots and empty inverse images are all charged. Every protected nonzero word through \(U\) is returned on the canonical algorithm's complete-success event.

If \(\mathcal A\) is the full actual cap, this lists that cap apart from zero. If \(\mathcal A\) consists only of retained firsts, it need not list every other cap word. It need not recognize membership in \(\mathcal A\): the least verified original candidate is enough once one original first is present. The degree bound constrains \(|\mathcal A\cap C_U|\), counting zero if it belongs to the protected set, rather than the size of an unprotected cap.

### Original grades and bounded search

Handle grade zero first. In (47.2) it is possible only when \(E=0\), at the unique real point \(y=p\). Test that point exactly for source membership, original admissibility and nonzero original-word status. If it is admissible, it is already a minimum; otherwise every admissible grade is positive. For ordinary homogeneous SVP the sole zero word is excluded.

Acquire a common denominator \(D_q\) in the actual integer source coordinates, including all affine terms of \(q\) and the written external incumbent. Then \(D_qq(\mathcal L)\subseteq\mathbb Z\) and \(K_{\max}=D_qU_{\max}\) is an integer of polynomial binary length. Equivalently one may use \(\lfloor D_qU_{\max}\rfloor\) if only source grades were cleared.

Set
\[
 D_M^*(U)=K_\Lambda/\operatorname{OPT}_M(U).
\]
It is nondecreasing with \(U\). The returned determinant obeys
\[
 D_M^*(U)\le\widehat D(U)
                  \le D_M^*(U)/(1-2\eta).
 \tag{47.32}
\]
Use this bounded procedure:

~~~text
Acquire the fixed source module, feature map, predicates and budget.
Put lo = 0 (YES sentinel), hi = Kmax + 1 (NO sentinel).
While hi - lo > 1:
    j = floor((lo + hi)/2).
    Acquire an exact bounded certificate at U = j/Dq.
    If its determinant is below the selected threshold:
        lo = j; store this certificate.
    Else:
        hi = j.
If lo = 0, return only the separately saved original exceptions.
Otherwise run the selected complete terminal once at the stored grade.
Compare all verified terminal words and exceptions in the original norm.
~~~

Under (47.7), every actual query through \(\mu\) is YES. Thus every encountered NO is above \(\mu\), and the final lower YES is at least \(\mu\). This invariant does not require approximate answers above \(\mu\) to be monotone. The sentinel at zero is not treated as a metric certificate.

For the polynomial-prefix terminal, the final canonical call has native rank \(u\) and cost
\[
 \exp\!\bigl(O(u^4\log^2(2N)+u^8)\bigr)
      \operatorname{poly}(\text{acquired heights},\log(1/\varepsilon)).
 \tag{47.33}
\]
This is the developed algorithm, not an unpriced oracle. At fixed \(u\), \(s=O(\log n)\), polynomial physical/field dimensions and cut counts, and polynomial \(\log(2+M)\), both \(W\) and (47.13) are strict quasipolynomial in \(n\), with a fixed exponent on separate original binary height.

A bank of branches, budgets or move lists is processed at its full size. Allocate the completeness error over all final calls and over the source-preparation events. Checking returned candidates certifies their validity, not completeness of a possibly failed quantum computation.

## 7. An exact degree-four finite-cap gain

The following example makes the distinction from continuous caps concrete. On the coefficient lattice \(R\), write
\[
 x=1+\sum_{i=0}^{N-1}t_i\zeta^i,\qquad |t_i|\le\tfrac34.
 \tag{47.34}
\]
Every actual \(t_i\) is an integer, so the only source word in the box is \(x=1\). It is not a tangent point of the real energy constraint: the real minimum of \(q_0\) on the box is \(1/16\). The written incumbent
\[
 b=2+\sum_{i=1}^{N-2}\zeta^i,\qquad q_0(b)=N+2
\]
contains the entire box, whose maximum energy is \((9N+40)/16<N+2\).

For a scalar integer \(t\) in \([-\delta,\delta]\), \(0<\delta<1\), set
\[
 h(t)=t^2(t^2-1),\qquad k(t)=t^2(\delta^2-t^2).
\]
The first is nonnegative at integers, and the second is nonnegative on the interval. Their sum is
\[
 h(t)+k(t)=-(1-\delta^2)t^2.
 \tag{47.35}
\]
These are products of the ordinary adjacent-integer gaps and of the actual endpoint clauses with a square multiplier.

Take \(\delta=3/4\), \(T=1\), \(z=1\), and \(Q=\operatorname{diag}(1/2,4)\). Then
\[
 1-\Psi_Q-\frac{64}{7}\sum_i(h(t_i)+k(t_i))=\frac12.
 \tag{47.36}
\]
The feature degree is one, the native coefficient rank is two, and the certificate degree is four. Its physical Gram size is \(\binom{N+2}{2}\).

The actual coefficient module is \(R^2\), and \(H=\operatorname{diag}(2,1/4)\) has ordinary determinant \(2^{-N}\). Its strict prefix is explicitly \(RS\) in the centered variable; translating back gives \(R(X-1)\), recovering the original word.

This witness can be made strict in the entire degree-two monomial Gram cone. Let \(C>0\) represent \((1+q_0)^2\), and choose
\[
 0<\lambda\le
 \min\{[4(1+U_{\max})^2]^{-1},[4(1+\|C\|)]^{-1}\}.
\]
Then the fixed Gram
\[
 Z=\lambda C+
       \bigl(\tfrac12-\lambda(1+U_{\max})^2\bigr)e_0e_0^{\mathsf T}
 \tag{47.37}
\]
is positive definite with norm below one. The grade-dependent matrix is \(Z+\lambda\Delta(U)e_0e_0^{\mathsf T}\). The entries of \(Q\), multipliers \(64/7\), and \(Z\) fit explicit polynomial-bit budgets with room. This is an actual bounded witness, not merely an unbounded determinant infimum.

For comparison, suppose an arbitrary compatible degree-one mean matrix bounds the entire real box. Average it under \(x-1\mapsto-(x-1)\). Feasibility is preserved, and concavity of log determinant increases or preserves \(\det Q_{\mathrm{ord}}\). The averaged field matrix is diagonal, say \(\operatorname{diag}(A,d)\). Corner averaging gives
\[
 a+N\delta^2 b\le1,\qquad
 a=\operatorname{av}A,\quad b=\operatorname{av}d.
\]
AM–GM gives
\[
 \det Q_{\mathrm{ord}}\le(ab)^N
                \le(4N\delta^2)^{-N}.
\]
Thus every continuous-mean coefficient metric, including every acquired center, has
\[
 \mathcal D_{\mathrm{continuous}}\ge(9N/4)^N.
 \tag{47.38}
\]
Constant weights attain equality. Likewise every invariant affine ball covering the whole box has normalized squared radius at least \(N\delta^2=9N/16\), by averaging its cost over signed corners. For dyadic \(N\ge4\), this exceeds two, while (47.38) exceeds \(8^N\).

This compares the full degree-one continuous class and the displayed finite-cap class at the same incumbent cap. It does not rule out continuous metrics at smaller grades or larger features. The example itself is easy by direct coordinate rounding; its purpose is to verify a strict difference between the certificate classes.

## 8. A scalar mean metric gives an affine-ball terminal

For degree one, the full prefix is often unnecessary. Let the actual scalar source be \(w_0+A\subset K\), with ideal hull \(J=RA\ne0\). It may be a proper additive subset of \(w_0+J\). For the basis \((1,X-z)\), integrality on the entire source is
\[
 \Lambda=\{a_0+a_1(X-z):
       a_1\in J^{-1},\ a_0+a_1(w_0-z)\in R\}.
 \tag{47.39}
\]
Its raw ordinary determinant is \(\operatorname{Norm}(J)^{-2}\); the translation has determinant one.

Write \(Q=\left(\begin{smallmatrix}A&b\\\bar b&d\end{smallmatrix}\right)>0\). In the column convention (47.14), put
\[
 \delta=A-b\bar b/d,\quad
 s_0=\operatorname{av}\delta,\quad
 c=z-\bar b/d.
\]
Then
\[
 \Psi_Q=s_0+q_d(Y-c),\qquad
 Y\in w_0+J,\quad q_d(Y-c)\le R_0:=1-s_0.
 \tag{47.40}
\]
Negative \(R_0\) excludes protected points. At zero radius test the sole scalar \(c\) directly. If \(J=0\), test the already supplied scalar value instead.

Let \(g_d(J)=\operatorname{Norm}(J)^{2/N}\operatorname{GM}(d)\). The actual coefficient determinant obeys
\[
 g_d(J)\operatorname{GM}(\delta)=\mathcal D^{-1/N},
\qquad
 \frac{R_0}{g_d(J)}
 \le s_0(1-s_0)\mathcal D^{1/N}
 \le\frac{\mathcal D^{1/N}}4.
 \tag{47.41}
\]
Therefore
\[
 \mathcal D\le8^N
 \tag{47.42}
\]
suffices for \(R_0\le2g_d(J)\). The sharper direct test is \(R_0\le2g_d(J)\) itself; both are exact rational tests after positive integer powers.

Apply the published complete unary affine-ball decoder to \(J\), target \(c-w_0\), and squared radius \(R_0\). It lists every point in the ball through the closed \(2g\) threshold with bounded-error cost \(2^{O(\log^2(2N))}\operatorname{poly}(\beta,\log(1/\varepsilon))\). Its list size and every false candidate are included. Translate, invert the scalar packing, and apply all original filters. The decoder is an established algorithmic import, including its quantum development; “one final call” does not mean one internal quantum invocation.

Original-grade search uses threshold \(8^N\) in place of one, with sufficient optimum margin \(D_M^*(\mu)<(1-2\eta)8^N\). This remains valid for the bounded class without any rescaling argument.

There is a further optimization interpretation only for certificate families closed under positive rescaling. For \(0<s_0<1\), replace the Schur complement by \(1/2\) and \(d\) by \(d/(2R_0)\), keeping the center:
\[
 1-\Psi_{\mathrm{bal}}=\frac{1-\Psi_Q}{2R_0},
\qquad
 \mathcal D_{\mathrm{bal}}=(4\rho)^N\le\mathcal D,
\quad \rho=R_0/g_d(J).
 \tag{47.43}
\]
Every finite multiplier or SOS certificate rescales with it. Conversely a certified positive-radius affine ball gives this balanced mean matrix. On a nontrivial target image, the infimum determinant equals \((4\inf\rho)^N\), with both center and invariant metric optimized.

The fixed budget (47.21) need not be closed under this rescaling. Thus (47.43) does not automatically identify the optimum of one fixed-budget class with an unrestricted radius optimum. Its direct radius conversion and the sufficient gate (47.42) require no such closure.

### Semistability explains a full-ellipsoid comparison

The current public unary analysis also shows that every occupied success of the first squared-scale test \(\lambda_1(\Lambda)<1\) implies \(g_d(J)>1\). Indeed integral evaluation kills that first term, so it is the saturated kernel line \(J^{-1}(-(Y-z),1)\). The coefficient norm is at least \(|a_1|^2/d\) placewise, making the kernel scale at least \(1/g_d(J)\).

For a whole affine ellipsoid with direction \(A=I\cap U\), any invariant metric \(q'\le q_\alpha\) on \(U\) satisfies
\[
 g_{q'}(J)\le g_{q'}(A)\le g_\alpha(A),\qquad J=RA.
 \tag{47.44}
\]
The first inequality is unary semistability: uniqueness makes the first ordinary canonical term invariant under the irreducible scalar mark, so it is the entire unary space. The second is determinant monotonicity on the ordinary direction.

If \(k\) independent dual rows cut out \(U\) and each has \(g_\alpha(I)\|v_i\|_\#^2\le H\), projection duality gives
\[
 \frac{g_\alpha(A)}{g_\alpha(J)}
       \le H^{k/(N-k)}.
 \tag{47.45}
\]
To see this, let \(S=I^\#\cap U^\perp\). Then
\(\operatorname{covol}(A)=\operatorname{covol}(I)\operatorname{covol}(S)\), and Hadamard bounds \(\operatorname{covol}(S)\) by the product of the supplied dual lengths. The exponents in (47.45) follow by raising to \(2/(N-k)\).

Opposite-point symmetrization of a mean bound on the entire ellipsoid now controls its original radius. This is useful for comparing the terminals, but cannot be applied to a clipped chamber whose corners have been removed. The direct conversion (47.40) remains valid on any protected subset.

## 9. Combining original energy with all carry intervals

The scalar construction has a fixed-rank analogue that produces an original affine section. Suppose
\[
 R^r\subset V\subset K^r,\qquad q=[V:R^r],\qquad
 q_H(x)=\operatorname{av}(x^*Hx).
\]
The full affine-linear coefficient module is \(R\oplus V^\vee\), with
\[
 V^\vee=\{a:a^{\mathsf T}V\subset R\},\qquad
 K_\Lambda=q^2.
 \tag{47.46}
\]
This follows from the normalized unimodular trace pairing and \(R\)-stability, including nonfree \(V\).

For a written positive-width coefficient box centered at \(z_0\), let \(R_{\mathrm{box}}\) be the sum of its squared half-widths. At original energy \(U\), any rational \(t\ge0\) gives
\[
 B_t=H+tI,\quad z_t=tB_t^{-1}z_0,\quad
 C_t=tq_0(z_0)-t^2\operatorname{av}(z_0^*B_t^{-1}z_0),
\]
\[
 q_{B_t}(x-z_t)\le R_t:=U+tR_{\mathrm{box}}-C_t.
 \tag{47.47}
\]
The difference between right and left is exactly the original energy slack plus \(t\) times the sum of lower-clause times upper-clause products for every interval. Thus it is a written quadratic certificate using all coordinates together.

For \(R_t>0\), use the centered feature \((1,x-z_t)\); translating the coefficient module is a determinant-one shear. Use value matrix
\[
 Q_t=\operatorname{diag}\left(
    \frac1{r+1},\frac{rB_t}{(r+1)R_t}\right).
\]
In our standard column convention no extra conjugation is placed in this value block; its coefficient metric still uses (47.15). Its actual ordinary determinant is
\[
 \mathcal D_t=
 \frac{q^2}{\operatorname{Norm}(\det B_t)}
   \left(\frac{(r+1)^{r+1}R_t^r}{r^r}\right)^N.
 \tag{47.48}
\]
Negative residual proves emptiness, and zero residual gives a single exact center to test.

On an occupied protected branch, a strict pass produces a nonconstant affine equation \(a_0+a^{\mathsf T}x=0\). A constant prefix row is rejected as an empty-target trial. Acquire the ideal \(a^{\mathsf T}V\), test attainment of \(-a_0\), and compute its actual fiber by HNF. An occupied fiber has native rank \(r-1\), with the exact induced original objective. For \(r=1\), the preceding scalar-ball terminal can instead use its larger direct gate.

For the fixed-rank singleton bank, the closed containing box has
\[
 \frac1{2(c+1)}\le x_{1,0}\le\frac1{2c},\quad
 |x_{1,i}|\le\frac1{2(c+1)}\ (i>0),\quad
 |x_{j,i}|\le1/M\ (j>1).
\]
Thus
\[
 z_0=\frac{2c+1}{4c(c+1)}e_1,\quad
 R_{\mathrm{box}}=
 \frac1{16c^2(c+1)^2}+
 \frac{N-1}{4(c+1)^2}+\frac{(r-1)N}{M^2}.
 \tag{47.49}
\]
Every quantity is acquired before any first is known. Exact half-open source checks remain at the terminal. A written parameter \(t\) gives a direct sufficient test. Its explicit quadratic certificate also belongs to the bounded mean class at order \(s=1\), once the budget includes its written multipliers and Gram entries. No arbitrary fixed budget is assumed to contain every parameter \(t\).

Under scalar frame enlargement by \(k\), the index gains \(k^{Nr}\), the original weight gains \(k^2\), and all coordinates and widths lose \(k\). The factors cancel in (47.48). Therefore coefficient shrinkage alone is not an improvement of this original gate.

## 10. Conjugate readings give small physical fibers

There is another complete terminal whose feature remains linear in ordinary coordinates. Assume \(N\ge4\), put \(\sigma(\zeta)=\zeta^5\), and let \(E=\mathbb Q(i)\), its fixed field. Use
\[
 T_h(x)=(x,\sigma x,\ldots,\sigma^{h-1}x)^{\mathsf T},
 \qquad h=2,
\]
or \(h=3\) when \(N\ge8\). More generally the public fiber theorem permits \(h\le N/2\).

For an actual additive difference lattice \(A\), acquire
\[
 \Gamma_0=R\,T_h(A)
 \tag{47.50}
\]
by applying \(T_h\) to an ordinary basis of \(A\) and taking all scalar rotations and HNF. If the original additive source rank \(\operatorname{rank}_{\mathbb Z}A\) is at most \(2(h-1)\), direct exact physical CVP/SVP is affordable. Otherwise \(\Gamma_0\) has full native rank \(h\). This threshold concerns the source rank, not the ordinary rank of its scalar closure \(\Gamma_0\).

The algebra behind this statement is useful. A nonzero operator
\[
 D(x)=\sum_{i=0}^{l}d_i\sigma^i x,\qquad d_l\ne0,
\]
has \(E\)-kernel dimension at most \(l\). Divide by a nonzero solution \(y\). The equation on \(x=yz\) becomes an order-\((l-1)\) operator applied to \(\sigma z-z\); its highest coefficient remains nonzero. Induction and \(\ker(\sigma-1)=E\) prove the bound. Equivalently, the first \(j\) conjugate columns of \(j\) \(E\)-independent inputs have nonzero Moore determinant.

Complete the square in an acquired protecting value matrix on \((1,T_h)\). Let \(B\) be its direction metric, \(c\) the center, and \(R_0=1-\operatorname{av}s>0\) the squared residual. Compute the last canonical quotient \(P\Gamma_0\), of native rank \(k\) and squared scale \(\lambda\). The already proved Theorem B(a) lists its actual affine labels if
\[
 R_0\le\lambda/\gamma^2
 \tag{47.51}
\]
for fixed rational \(\gamma>1\); at \(k=1\) the complete unary decoder permits \(R_0\le2\lambda\).

For each label, \(PT_h(x)=y\) is an affine \(E\)-linear system. Its homogeneous dimension is at most \(h-k\): otherwise that many independent Moore columns would exceed \(\dim_K\ker P\). Rational elimination and source intersection give an actual physical affine lattice of ordinary rank at most \(2(h-k)\). Original-metric CVP finds its least word. If the fiber contains zero and the objective is the original norm centered there, use nonzero SVP. For a shifted objective, first solve CVP; if zero is a minimizer, solve CVP on all nonzero cosets modulo \(2L\) of the fiber difference lattice \(L\). A least nonzero word cannot be \(2y\): strict midpoint convexity and \(q(0)\le q(y)\) give \(q(y)<q(2y)\). Thus these \(2^{\operatorname{rank}L}-1\) cosets recover the least nonzero word and all its ties, still at \(2^{O(\operatorname{rank}L)}\) cost. All local minimum ties are obtainable in the declared fixed dimension.

For original minimum search, auxiliary chamber predicates may be dropped at this terminal. A fiber containing an original first cannot contain a cheaper nonzero original word. This does not provide constrained optimization under arbitrary additional inequalities, or a binary-height listing of every point of a large fiber.

### The exact global module on a unary fractional ideal

For \(V\supset R\) a fractional ideal, put \(Q_{\mathrm{fr}}=[V:R]^{1/N}\). The whole-source module has exact indices
\[
 \left[\bigoplus_{i<h}\sigma^iV:\Gamma_h(V)\right]
       =2^{\kappa_h},\qquad \kappa_2=4,\quad\kappa_3=16.
 \tag{47.52}
\]
Here is a proof retaining all fractional ideal factors. For \(V=R\), the first \(h\) columns \(T_h(\zeta^j)\) generate all later columns by the monic polynomial with roots \(\alpha_i=\zeta^{5^i}\). Their determinant is
\[
 \prod_{i<j}(\alpha_j-\alpha_i).
\]
At \(\pi=1-\zeta\), the difference valuations are \(4\) for \(h=2\), and \(4,8,4\) for \(h=3\). The matrices have a unit entry, all two-row minors are divisible by \(\pi^4\), and one has exact valuation four. Their elementary exponents are respectively \((0,4)\) and \((0,4,12)\). Every difference is a dyadic unit away from \(\pi\).

At the unique dyadic prime, choose an actual \(t\in V\) generating \(V_\pi\). Because \(R_\pi=R\otimes\mathbb Z_{(2)}\), its power-basis coefficients are fixed by \(\sigma\). This gives the exact local equivalence
\[
 \Gamma_h(V)_\pi
   =\operatorname{diag}(t,\sigma t,\ldots)\Gamma_h(R)_\pi.
\]
At an odd prime choose \(t\) generating \(V\) simultaneously at its finitely many inverse-\(\sigma\) translates. The unit Vandermonde determinant then generates the entire direct sum there. These local generators prove the identity; the algorithm uses the global ordinary basis and HNF and needs no factorization.

Consequently
\[
 \operatorname{covol}_0\Gamma_h(V)
       =2^{\kappa_h}Q_{\mathrm{fr}}^{-Nh},\qquad
 K_\Lambda=2^{-2\kappa_h}Q_{\mathrm{fr}}^{2Nh}
 \tag{47.53}
\]
for the algebraic coefficient dual of \(R(1,0)+(0,\Gamma_h(V))\).

The bounded optimizer applies to this rational linear feature, with native coefficient rank \(h+1\) and independent SOS order \(s\). It uses this actual module and the physical-fiber terminal, not the holomorphic root terminal.

Unitriangular Schur completion gives
\[
 g_B(\Gamma_h)^h\operatorname{GM}(s)=\mathcal D^{-1/N},
\qquad \lambda\ge g_B(\Gamma_h).
\]
Maximizing \((1-s_0)s_0^{1/h}\) for \(0<s_0<1\) yields the sufficient determinant gate
\[
 \mathcal D\le
 \left(\frac{(h+1)^{h+1}}{\gamma^{2h}h^h}\right)^N.
 \tag{47.54}
\]
It is a rational powered test. Use this threshold in the same robust grade search; the actual last-quotient gate can be weaker. At fixed \(h,\gamma\), all quotient labels and all physical CVP fibers have the declared strict quasipolynomial cost.

## 11. What the actual chamber covariance says

The thin first coefficient of a singleton chamber does not make all conjugate directions thin. This can be quantified on its closed continuous box, without enumerating corners.

For a unary half-integer \(c\ge1/2\), write
\[
 m=\frac{2c+1}{4c(c+1)},\qquad
 a=\frac1{4c(c+1)},\qquad b=\frac1{2(c+1)}.
\]
The constant coefficient has midpoint \(m\) and half-width \(a\); the other \(N-1\) coefficients have half-width \(b\). At every embedding the columns \(p_j=T_h(\zeta^j)\) satisfy
\[
 \sum_{j=0}^{N-1}p_jp_j^*=NI_h,\qquad p_0=\mathbf1.
\]
The off-diagonal geometric sums vanish because the chosen powers of \(\sigma\) are distinct. Signed-corner averaging therefore gives covariance
\[
 L=Nb^2I_h-(b^2-a^2)\mathbf1\mathbf1^*,\qquad
 \det L=(Nb^2)^{h-1}\bigl((N-h)b^2+ha^2\bigr).
 \tag{47.55}
\]
For every direction matrix \(B\) and every center \(d\),
\[
 \mathbb E_{\mathrm{corners}}q_B(T_h(x)-d)
   =q_B(m\mathbf1-d)+\operatorname{av}\operatorname{tr}(BL).
\]
Translate by \(m\mathbf1\), preserving determinant. If a positive value metric bounds the entire box by one, AM–GM on the \(N(h+1)\) local positive eigenvalues gives
\[
 \mathcal D^{1/N}\ge
   2^{-2\kappa_h/N}Q_{\mathrm{fr}}^{2h}(h+1)^{h+1}\det L.
 \tag{47.56}
\]
Thus meeting the sufficient gate (47.54) on that whole box requires
\[
 Q_{\mathrm{fr}}^2Nb^2
 \left(1-\frac hN+\frac hN(a/b)^2\right)^{1/h}
 \le \frac{2^{2\kappa_h/(Nh)}}{\gamma^2h}.
 \tag{47.57}
\]
The formula includes \(c=1/2\). It exhibits exactly the rank-one covariance subtraction due to the thin coordinate and the fixed dyadic module gain.

This comparison bound applies only to a metric valid on the whole continuous box and to the displayed determinant sufficient gate. An original-energy cap can remove its corners. Lattice-valid predicates may fail at those corners even when they protect every actual target. Neither case is covered by this lower bound. No restriction on every possible last-quotient terminal is inferred.

## 12. Optimizing complete scalar weights and their centers

The last-quotient construction can be replaced by a union of unary lists when the direction metric is diagonal in a fixed family of rows. This choice also makes the coverage objective linear. It is the class used for the failed-test theorem below; that theorem is not asserted for an arbitrary old determinant budget.

Continue with the exact ordinary source and packing of Section 1. Write its packed image as \(w_0+A\), and take \(N\ge4\), \(1\le h\le N/2\). If \(d\le2(h-1)\), exact ordinary CVP already has the required cost. Otherwise Section 10 proves that
\[
 \Gamma=R\,T_h(A)
 \tag{47.58}
\]
has full native rank \(h\). Fix an input-computable \(L\in\operatorname{GL}_h(K)\), before the grade search. Its rows \(\ell_i\) give actual nonzero ideals \(J_i=\ell_i\Gamma\). Applying the rows to the attained offset gives the known scalar offsets \(a_i=\ell_iT_h(w_0)\). Every value
\(f_i(y)=\ell_iT_h(Y(y))\) lies in \(a_i+J_i\). A different row bank is a separately charged trial; an advantageous row basis is not supplied by notation.

Use row coordinates for the value metric:
\[
 \widehat Q=
 \begin{pmatrix}A_0&b^*\\ b&\operatorname{diag}(d_1,\ldots,d_h)\end{pmatrix}>0,
 \qquad d_i\in K^+\text{ totally positive}.
 \tag{47.59}
\]
Thus \(Q_{\rm val}=\operatorname{diag}(1,L)^*
\widehat Q\operatorname{diag}(1,L)\). The conversion is exact. Bounds on its rational ordinary matrices convert using explicit operator bounds for \(L\) and \(L^{-1}\); their binary heights are paid.

Let \(S\in K^+\) satisfy \(\widehat Q-\operatorname{diag}(S,0)\succeq0\). Complete the square:
\[
 s_0=A_0-\sum_i|b_i|^2/d_i\ge S,\qquad c_i=-b_i/d_i,
 \qquad
 \Psi_{\widehat Q}=\operatorname{av}s_0+
                  \sum_iq_{d_i}(f_i-c_i).
 \tag{47.60}
\]
Here \(s_0\) is field-valued; its average is a real scalar. This convention follows (47.59), whose lower-left block is \(b\).

Introduce rational variables \(\rho_i\ge0\) with
\[
 \rho_i\le g_i(d_i):=\operatorname{Norm}(J_i)^{2/N}
                            \operatorname{GM}(d_i),
 \qquad \Phi=\operatorname{av}S+2\sum_i\rho_i.
 \tag{47.61}
\]
If a certificate proves \(\Psi_{\widehat Q}\le1\) on the protected set and \(\Phi\ge1\), every protected word satisfies at least one
\[
 q_{d_i}(f_i-c_i)\le2g_i(d_i).
 \tag{47.62}
\]
Indeed failure of all these inequalities would make their sum strictly greater than \(2\sum_i\rho_i\), contradicting (47.60)--(47.61).

Run the complete closed-\(2g\) decoder on each actual \(J_i\), at center \(c_i-a_i\), then add \(a_i\) to each label. This is a union of \(h\) lists, not a Cartesian product. For every label solve the original equation \(f_i(y)=a_i+j\). Its homogeneous physical dimension is at most \(2(h-1)\) by the difference-operator argument in Section 10. Exact original CVP, with the original offset and forbidden-zero rule, finds its minimum. A fiber containing an original first supplies an original minimum even when its minimizing word leaves the auxiliary chamber. This does not promise to list all higher-grade protected words in a positive-dimensional fiber.

At \(h=O(\log^2(2d))\), all such original CVPs have cost \(2^{O(h)}\), and only unary quantum list algorithms are used after metric acquisition. The native rank \(h\) need not be passed to a canonical-filtration computation. All labels, false fibers and completeness probabilities are charged.

### A rational separation oracle for the entire weight

Each \(g_i\) is a positive multiple of a geometric mean, hence concave and homogeneous on its positive cone. Its hypograph is convex. Moreover
\[
 g_i(d_i)^N=\operatorname{Norm}(J_i)^2
                  \operatorname{Norm}_{K/\mathbb Q}(d_i)\in\mathbb Q_{>0}.
 \tag{47.63}
\]
This permits exact separation without isolating radicals in the cutting loop. At a rational field point \(d_0>0\) and rational \(\rho_0\ge0\), compare their \(N\)th powers. If \(\rho_0^N>R_0:=g_i(d_0)^N\), put
\[
 \Delta=\rho_0^N-R_0,\quad
 \epsilon_0=\frac{\Delta}{N\max(1,\rho_0)^{N-1}},
 \quad u_0=\rho_0-\epsilon_0/2.
 \tag{47.64}
\]
The difference-of-powers formula gives
\(\epsilon_0\le\rho_0-g_i(d_0)\), so
\(g_i(d_0)<u_0<\rho_0\). For every positive \(d\), AM--GM gives
\[
 g_i(d)\le g_i(d_0)\operatorname{av}(d/d_0)
             <u_0\operatorname{av}(d/d_0).
 \tag{47.65}
\]
Consequently \(\rho_i\le u_0\operatorname{av}(d_i/d_0)\) is a valid rational separating halfspace. Field inversion and trace compute all its coefficients. Their lengths are polynomial in the query and ideal bit lengths, even for a very small rational violation. Equality in (47.63) is accepted. Nonpositive proposed weights are first separated by their rational matrix floors.

Keep explicit floors and upper budgets on the ordinary compatible matrices:
\[
 \epsilon I\preceq\widehat Q_{\rm ord},S_{\rm ord}\preceq MI,\qquad
 \widehat Q_{\rm ord}-\operatorname{diag}(S_{\rm ord},0)\succeq\epsilon I.
 \tag{47.66}
\]
For \(j_i=\operatorname{Norm}(J_i)^{2/N}\), exact power comparisons acquire
\(0<j_i^-\le j_i\le j_i^+\le2j_i^-\). Add
\(0\le\rho_i\le Mj_i^+\), as well as (47.61). The bounds are written in the row coordinates and include the actual \(L\). The fixed rows, rather than their condition number or an assumed small image index, are the source data of this class.

All these constraints have exact rational cuts and a strict rational baseline constructed in the next section. Maximizing \(\Phi\) is a linear convex optimization problem. For a compact class with known baseline ball, mixing an optimum with the baseline loses at most \(\eta P_{\max}\) and creates an \(\eta\)-multiple of that ball. A further shrink by the norm of the linear objective gives a known ball within any prescribed additive optimum error. The rounded rational algorithm of Section 5 therefore applies with additive objective accuracy and exact returned feasibility.

We now choose the radial budget and SOS treatment more carefully. This is what makes a failed metric test supply normalized positive moments, rather than an arbitrary coefficient functional.

## 13. An automatic bound for the SOS Gram

The determinant class of Sections 4--11 remains valid with its stated budgets. We now construct a different class for the linear scalar-menu objective: keep the non-SOS budgets, but derive the SOS Gram bound from the identity. This change is responsible for the positive dual alternative.

Continue with the actual integer coordinates \(y\in\mathbb Z^d\), the original objective (47.2), and the fixed protected subset from Section 1. Write \(y_{\rm forbid}\) for the known coordinate of an excluded original zero when it lies in this source.

Let \(U_{\max}\ge0\) be a written incumbent. Choose an integer \(D_q\ge1\) clearing every coefficient of the original \(q\) in these actual coordinates and the incumbent. Put
\[
 \delta=D_q^{-1},\qquad U=j\delta,\qquad
 0\le j\le D_qU_{\max}.
 \tag{47.67}
\]
The queried grade itself is on this grid. Thus two different original objective values differ by at least \(\delta\). A possible admissible zero objective is tested directly before positive-grade search, as in the ordinary-affine-source adapter.

Fix physical SOS order \(s\ge1\), the full monomial column \(v_s\), and
\[
 W=\binom{d+s}{s},\quad p=\binom{d+2s}{2s},\quad
 A(q)=(1+q)^s,\quad A_U=(1+U)^s.
 \tag{47.68}
\]
These are ordinary physical polynomial dimensions. They are unrelated to the native module rank of the scalar decoder.

The non-SOS variables \(b\) are those of the scalar-menu class of Section 12: a compatible Hermitian feature matrix, a Schur lower scalar \(S\), scalar shape variables and their geometric-mean hypograph variables, a radial multiplier \(\nu\), and independent predicate multipliers \(\mu_j\). Their rational objective is
\[
 \Phi(b)=\operatorname{av}S+2\sum_i\rho_i.
 \tag{47.69}
\]
The exact rational mean feature polynomial is denoted \(\Psi_b(y)\). The fixed predicates \(h_j(y)\), of degree at most \(2s\), have proved signs on the protected target subset through \(U_{\max}\). First-only exceptions are pooled separately. Their signs on all real points are not required.

Let \(\mathcal B\) retain all structural equalities, positive metric floors, upper metric and shape budgets, geometric-mean hypographs, and independent intervals
\[
 0\le\nu\le B_\nu,\qquad 0\le\mu_j\le B_j.
 \tag{47.70}
\]
It has no SOS variable. It is compact, convex, and supplied with the rational strict baseline and exact separation contracts of Section 12 and the baseline below. All its bounds are fixed before the grade search.

Introduce a symmetric \(W\)-by-\(W\) matrix \(Z\), and impose
\[
 \Psi_b-\nu(A(q)-A_{U_{\max}})
       +\sum_j\mu_jh_j+v_s^tZv_s=1,
 \qquad
 Z_U=Z+\nu(A_{U_{\max}}-A_U)e_0e_0^t\succeq0.
 \tag{47.71}
\]
There is NO independent upper or lower norm budget on \(Z\). In the variables \(b,Z_U\), this is
\[
 E_U(b,Z_U):=\Psi_b+\nu(A_U-A(q))
                  +\sum_j\mu_jh_j+v_s^tZ_Uv_s=1,
 \qquad Z_U\succeq0.
 \tag{47.72}
\]
On every protected word with \(q\le U\), these equations imply \(\Psi_b\le1\). A feasible \(\Phi\ge1\) therefore gives the already proved union of unary scalar lists and exact original fibers. Its coverage proof is Section 12, independently of any dual moments.

### Choosing the structural point and radial budget

The positive radial Gram construction gives a rational matrix
\[
 C\succ0,\qquad v_s^tCv_s=A(q),
 \tag{47.73}
\]
with a rational positive lower eigenvalue bound of polynomial logarithmic height. An affine positive original quadratic causes no difficulty: \(1+q\) has a positive definite homogenized quadratic Gram, and its multinomial expansion gives (47.73).

Construct the baseline before imposing any passing gate, as in Section 4. In row coordinates it has
\[
 \nu_0=\frac1{4A_{U_{\max}}},\quad
 \widehat Q_0=t_0I,\quad S_0=t_0/2,\quad
 \rho_{i,0}=t_0j_i^-/4,
 \tag{47.74}
\]
where \(j_i^-\) is a positive rational lower bound for the actual ideal scale. Explicitly, take a rational \(c_0>0\) with \(C\succeq c_0I\), a coefficient Gram \(H_F\succeq0\) for the identity feature metric with norm bound \(B_F\), and coefficient Grams \(H_j\) for the predicates with norm bounds \(B'_j\). For \(m>0\) predicates one may take
\[
 t_0=\frac{\nu_0c_0}{8(1+B_F)},\qquad
 \mu_{j,0}=\min\left\{\frac{B_j}{4},
                  \frac{\nu_0c_0}{16m(1+B'_j)}\right\}.
\]
Omit zero-budget predicates and the multiplier formula when \(m=0\). Then
\(Z_0=(3/4)e_0e_0^t+\nu_0C-t_0H_F-\sum_j\mu_{j,0}H_j\)
has lower bound \((13\nu_0c_0/16)I+(3/4)e_0e_0^t\). In particular its fixed \(Z_0\) satisfies
\[
 Z_0\succeq\epsilon_0 I,\qquad
 Z_{U,0}\succeq\epsilon_0 I\quad(0\le U\le U_{\max})
 \tag{47.75}
\]
for a written rational \(\epsilon_0>0\). This baseline and \(\nu_0\) do not depend on the later choice of \(B_\nu\). Its objective \(\Phi_0\) is nonnegative.

Choose the other budgets to contain both this baseline strictly and the following fixed structural point:
\[
 \widehat Q_*=tI,\quad S_*=t/2,\quad
 d_{i,*}=t,\quad \rho_{i,*}=tj_i^-/4,\quad t\ge4.
 \tag{47.76}
\]
The positive floors are chosen below the baseline margins. The Schur and hypograph constraints at (47.76) have slack, and
\(\Phi_*:=\Phi(b_*)\ge t/2\ge2\).
This point need not satisfy the polynomial identity. It is used only inside the structural support function.

Let \(H_*\succeq0\) be the rational coefficient Gram for \(\Psi_*\) in \(v_s\). It exists because \(\Psi_*\) is a positive quadratic mean evaluation of actual affine features. Set
\[
 \kappa=2+\operatorname{tr}(C^{-1}H_*)\ge2.
 \tag{47.77}
\]
The largest eigenvalue of \(C^{-1/2}H_*C^{-1/2}\) is at most its trace. Consequently
\[
 \kappa C-H_*\succeq2C,\qquad
 \kappa A(q)-\Psi_*\ \hbox{is SOS of degree at most }2s.
 \tag{47.78}
\]
All data in (47.76)--(47.78) are fixed before the radial budget. Define
\[
 w_{\min}=\frac1{4\kappa A_{U_{\max}}},\qquad
 B_\nu\ge
 \max\left\{\kappa+1,\ \nu_0+\frac8{\delta w_{\min}}\right\}.
 \tag{47.79}
\]
This has polynomial logarithmic height in the expanded original data. Its numerical magnitude is not enumerated. The independence of the interval (47.70) for \(\nu\) is essential below.

### A rational reference that bounds every feasible Gram

An explicit rational positive definite reference moment matrix suffices. Let
\[
 \mathcal N_s=\{\alpha\in\mathbb Z_{\ge0}^d:|\alpha|\le s\}.
 \tag{47.80}
\]
There are \(W\) nodes. The evaluation matrix
\(V_{\alpha,\beta}=\alpha^\beta\), for \(\alpha,\beta\in\mathcal N_s\), is invertible. Indeed the multivariate Newton polynomials
\(\prod_i\binom{y_i}{\beta_i}\), ordered by total degree and a compatible refinement, have triangular evaluation matrix with diagonal one on these nodes. Their change of basis from monomials is invertible over \(\mathbb Q\).

Define the rational reference functional and its moment matrix by
\[
 L_{\rm ref}(f)=W^{-1}\sum_{\alpha\in\mathcal N_s}f(\alpha),
 \qquad M_{\rm ref}=W^{-1}V^tV\succ0.
 \tag{47.81}
\]
Put \(H=\max(1,s)^{2s}\). Every reference moment through degree \(2s\) has absolute value at most \(H\). Since \(V\) is an invertible integer matrix,
\[
 \det M_{\rm ref}\ge W^{-W},\quad
 \operatorname{tr}M_{\rm ref}\le WH,\quad
 \lambda_{\min}(M_{\rm ref})
 \ge\lambda_{\rm ref}:=\frac{W^{-W}}{(WH)^{W-1}}>0.
 \tag{47.82}
\]
The formula also covers \(W=1\). We only use this reference for finite-dimensional conditioning; its nodes need not be actual cap points.

For a feasible identity, put
\[
 R_U=1-\Psi_b+\nu(A(q)-A_U)-\sum_j\mu_jh_j
       =v_s^tZ_Uv_s.
 \tag{47.83}
\]
The bounded variables \(b\), their fixed coefficient maps and \(0\le U\le U_{\max}\) supply a rational uniform bound
\(\|\operatorname{coeff}R_U\|_1\le B_R\).
It has polynomial logarithmic height. Thus
\[
 0\le\operatorname{tr}(Z_UM_{\rm ref})
       =L_{\rm ref}(R_U)\le B_RH,\qquad
 \|Z_U\|_{\rm op}\le\operatorname{tr}Z_U
       \le B_RH/\lambda_{\rm ref}.
 \tag{47.84}
\]
Also \(\|Z\|_{\rm op}\le B_RH/\lambda_{\rm ref}
+B_\nu A_{U_{\max}}\).

For primal numerical optimization one may therefore add the redundant fixed bound
\[
 -M_ZI\preceq Z\preceq M_ZI,\qquad
 M_Z=2\left(1+B_RH/\lambda_{\rm ref}
                         +B_\nu A_{U_{\max}}\right).
 \tag{47.85}
\]
It excludes no feasible identity at any grade and leaves strict upper-budget room. The original compensated variable \(Z\), rather than \(Z_U\), is bounded, so nesting as \(U\) decreases is preserved.

This is a bound for solving the primal. Its artificially bounded dual is NOT the dual used below. Replacing the natural SOS support by a finite matrix budget would destroy the automatic PSD conclusion.

## 14. Acquiring the natural positive dual

For a real functional \(\Lambda\) on polynomials through degree \(2s\), let \(w=\Lambda(1)\) and
\[
 M_s(\Lambda)_{\alpha,\beta}=\Lambda(y^{\alpha+\beta}).
 \tag{47.86}
\]
Dualizing only the coefficient identity (47.72), with \(Z_U\succeq0\) unbounded, gives the natural dual
\[
 D_U(\Lambda)=
 \begin{cases}
 f_U(\Lambda),&M_s(\Lambda)\succeq0,\\
 +\infty,&\text{otherwise},
 \end{cases}
 \tag{47.87}
\]
where the everywhere finite function is
\[
 f_U(\Lambda)=w+\sup_{b\in\mathcal B}
 \left[\Phi(b)-\Lambda(\Psi_b)
       +\nu\{\Lambda A(q)-A_Uw\}
       -\sum_j\mu_j\Lambda h_j\right].
 \tag{47.88}
\]
For PSD \(M_s\), the supremum of \(-\operatorname{tr}(Z_UM_s)\) over \(Z_U\succeq0\) is zero. For a negative quadratic-form direction it is infinite. This proves (47.87) exactly.

The primal feasible set is compact after the redundant bound (47.85), and its strict baseline is in the relative interior before imposing the coefficient identity. More explicitly, every coefficient polynomial \(p\) has a symmetric rational Gram \(G_p\) with
\[
 v_s^tG_pv_s=p,\qquad
 \|G_p\|_F\le\|\operatorname{coeff}p\|_2.
 \tag{47.89}
\]
Choose one monomial split for each coefficient, with half entries off the diagonal; different monomial sums occupy different pairs. Perturbing only \(Z_{U,0}\) by \(G_p\) realizes an entire coefficient ball around \(E_U=1\), without leaving its PSD cone. This is the equality-constraint qualification for finite-dimensional convex strong duality. Equivalently, the concave primal value as a function of the coefficient right side is finite in a neighborhood of 1 and has a supporting hyperplane there. The uniform bound (47.84), also valid for bounded perturbations of that right side, supplies local compactness. It follows that
\[
 \max\{\Phi:E_U=1\}=\min_\Lambda D_U(\Lambda).
 \tag{47.90}
\]

Write \(\rho=\epsilon_0/2\). Choosing the perturbation in (47.89) opposite \(\Lambda\) shows, on the finite cone,
\[
 D_U(\Lambda)\ge\Phi_0+\rho\|\Lambda\|_2.
 \tag{47.91}
\]
Take a rational \(P_{\max}\ge\max_{\mathcal B}\Phi\). Since \(D_U(0)\le P_{\max}\), the minimum is attained, and every minimizer lies in
\[
 \|\Lambda_*\|<R,\qquad
 R=(P_{\max}-\Phi_0+1)/\rho.
 \tag{47.92}
\]
The cone extension \(D_U\) is lower semicontinuous and coercive. It is not claimed to be a finite Lipschitz function outside the PSD cone.

### A paid rational near-minimizer, even at a singular optimum

The non-SOS support function \(f_U\) IS globally Lipschitz. Its affine slopes are the coefficient vectors of
\[
 1-\Psi_b+\nu(A(q)-A_U)-\sum_j\mu_jh_j.
 \tag{47.93}
\]
The fixed budgets give a rational bound \(K\ge1\) for their Euclidean norms, uniformly over all grades. Its logarithmic height is polynomial in the expanded data.

We give the interior needed by the bounded rounded-ellipsoid contract. Regard \(L_{\rm ref}\) in (47.81) as a coefficient vector \(y_{\rm ref}\in\mathbb Q^p\), and put
\[
 \alpha=\frac{R}{8(1+\|y_{\rm ref}\|_1)},\qquad
 \Lambda_G=\alpha L_{\rm ref},\qquad
 b_G=\min\left\{R/8,\frac{\alpha\lambda_{\rm ref}}{2W}\right\}.
 \tag{47.94}
\]
Then \(\|\Lambda_G\|\le R/8\) and \(M_s(\Lambda_G)\succeq
\alpha\lambda_{\rm ref}I\). A perturbation \(\Delta\Lambda\) changes the moment matrix by operator norm at most \(W\|\Delta\Lambda\|_2\). Therefore the ball of radius \(b_G\) around \(\Lambda_G\) is entirely in the PSD cone and in the norm ball of radius \(R/4\).

For a desired level slack \(a>0\), take
\[
 H_0=1+P_{\max}+|\Phi_0|+KR,\quad
 \eta=\min(1/4,a/(8H_0)),\quad
 \Lambda_\eta=(1-\eta)\Lambda_*+\eta\Lambda_G.
 \tag{47.95}
\]
Since \(f_U(\Lambda_G)\le P_{\max}+KR/8\) and the optimum is at least \(\Phi_0\), convexity gives
\(f_U(\Lambda_\eta)\le D_*+a/8\).
Convexity of the PSD cone and the ball in (47.94) give a ball of radius \(\eta b_G\) around \(\Lambda_\eta\) inside that cone. Consequently, for every threshold \(\tau\ge D_*+a\), the exact sublevel inside \(\|\Lambda\|\le2R\) contains a ball of radius
\[
 r_a=\min\{\eta b_G/2,\ a/(8K),\ R/4\}.
 \tag{47.96}
\]
Its logarithmic reciprocal is polynomial in the expanded data and \(\log(1/a)\). No positive eigenvalue of an unknown optimal moment matrix is assumed.

At a rational query, first separate the outer ball and the exact moment PSD constraint. A rational negative LDL witness gives a linear coefficient cut for the latter. At an accepted PSD point \(\Lambda\), maximize the linear expression in (47.88) over \(\mathcal B\) to additive error \(\epsilon\), returning an EXACTLY FEASIBLE rational \(b\). The inherited known-ball optimizer applies: \(\mathcal B\) has the structural strict point, and all objective coefficients have the written query height. Its geometric-mean cone separators are rational, and no exact optimum on a thin boundary is required.

Let \(L\) be the value of (47.88) at this \(b\), and let \(g\) be the coefficient vector (47.93) for this \(b\). Then
\[
 L\le f_U(\Lambda)\le L+\epsilon.
 \tag{47.97}
\]
If \(L>\tau\), the exact cut
\[
 g\cdot(\Lambda'-\Lambda)\le\tau-L<0
 \tag{47.98}
\]
contains every natural-dual point with \(D_U(\Lambda')\le\tau\).
For \(g=0\) the level is empty. Otherwise its weaker central cut suffices. If \(L\le\tau\), return an approximate YES with an exact rational PSD point satisfying \(D_U(\Lambda)\le\tau+\epsilon\).

Using (47.96), a fixed rounded-ellipsoid clock with no YES implies \(D_*>\tau-a\). Run the robust threshold bisection with \(a=\epsilon=\varepsilon/16\), initial bounds \(\Phi_0,P_{\max}\), and stored witness \(\Lambda=0\). A YES replaces the upper bound by \(\min(\mathrm{UB},\tau+\epsilon)\); a timed NO replaces the lower bound by \(\max(\mathrm{LB},\tau-a)\). The interval width is at most half its previous width plus \(\varepsilon/16\). Stopping at width \(\varepsilon/2\) returns an exact rational PSD functional with
\[
 D_U(\Lambda)\le D_*+\varepsilon/2.
 \tag{47.99}
\]
The stored upper bound is a sound certificate of this objective estimate; the support maximum need not be evaluated exactly.

All inner and outer queries, cuts and endpoints are rational. Rounded ellipsoid arithmetic bounds the query heights; the inner objective and accuracy then have polynomial written heights. The complete cost is a fixed polynomial in \(p,W\), the structural dimensions, coefficient and budget bit lengths, and \(\log(1/\varepsilon)\). All false threshold calls use the same finite clocks. This is the bounded-dual acquisition engine applied to the natural PSD cone, with the interior (47.94)--(47.96) supplied explicitly.

## 15. Positive mass and the original energy bound

Suppose the acquired functional has a certified upper bound
\[
 D_U(\Lambda)\le5/4.
 \tag{47.100}
\]
Its moment matrix is exactly PSD, so \(w\ge0\). Test (47.88) at the fixed point (47.76), with \(\nu=\kappa\) and all \(\mu_j=0\). Equations (47.78) and PSD positivity give
\[
 D_U(\Lambda)\ge
 \Phi_*+(1-\kappa A_U)w.
 \tag{47.101}
\]
Since \(\Phi_*\ge2\), \(\kappa\ge2\), and \(A_U\ge1\),
\[
 w\ge\frac{3}{4(\kappa A_U-1)}
       \ge \frac1{4\kappa A_{U_{\max}}}=w_{\min}>0.
 \tag{47.102}
\]
Thus \(\ell=\Lambda/w\) is an exactly normalized positive truncated moment functional. PSD alone would not imply \(w>0\); (47.101) is the needed additional argument.

The full Lagrangian expression at the actual strict primal baseline equals \(\Phi_0\), because \(E_U=1\). Now hold its \(Z_{U,0}\) and all other variables fixed and vary only \(\nu\) upward in its independent interval. This is legal in the unbounded structural support; it does not require the perturbed coefficient identity. It gives
\[
 D_U(\Lambda)\ge
 \Phi_0+(B_\nu-\nu_0)
          [\,\Lambda A(q)-A_Uw\,]_+.
 \tag{47.103}
\]
The fixed \(Z_{U,0}\) contributes a nonpositive term to the full support, which is allowed; equivalently one may use it as a lower test before eliminating the SOS supremum. With (47.100), \(\Phi_0\ge0\), (47.102), and (47.79),
\[
 \ell A(q)\le A_U+
 \frac{5}{4(B_\nu-\nu_0)w_{\min}}
 \le A_U+5\delta/32
 < A_U+\delta/4.
 \tag{47.104}
\]
There is no circular dependence: \(Q_*,\kappa,w_{\min},\nu_0\) are fixed before \(B_\nu\), and the baseline uses the same \(\nu_0\).

### Jensen inside the available truncated degree

The required Jensen inequality follows inside the available truncated degree. Since \(q\) is a globally nonnegative quadratic, it is SOS, and \(\ell(q)\ge0\). Put
\[
 T=1+q,\qquad a=1+\ell(q)\ge1.
 \tag{47.105}
\]
For \(s\ge2\), the exact identity
\[
 T^s-a^s-sa^{s-1}(T-a)
  =(T-a)^2\sum_{j=0}^{s-2}(j+1)a^jT^{s-2-j}
 \tag{47.106}
\]
is SOS of degree at most \(2s\). Indeed \(T\) and every nonnegative integer power of \(T\) are SOS, and all scalar coefficients on the right are nonnegative. Applying \(\ell\), with \(\ell(T-a)=0\), gives
\[
 \ell((1+q)^s)\ge(1+\ell q)^s.
 \tag{47.107}
\]
For \(s=1\) this is equality. No representing measure, moment extension or univariate integral representation is used.

The derivative of \((1+x)^s\) is at least one for \(x\ge0\). Combining (47.104)--(47.107) therefore yields
\[
 \ell(q)\le U+\delta/4.
 \tag{47.108}
\]
The weaker \(\delta/4\) margin is retained for later use. The functional and all its first/second moments are exact rationals.

### The complete passing-menu or positive-moment algorithm

The primal with the redundant bound (47.85) has exactly the natural primal optimum, and the same uniform strict baseline. Its known-ball optimizer returns a feasible rational certificate within any fixed additive accuracy. Take accuracy at most \(1/16\). If its exact \(\Phi\ge1\), run the established scalar-menu readout when that trial is selected for readout.

Otherwise the primal optimum is less than \(1+1/16\). By (47.90), acquiring a natural dual within \(1/16\) produces a certified bound below \(9/8<5/4\). Equations (47.102) and (47.108) then apply. This gives, on every paid trial, either a passing actual menu or an exact rational functional satisfying
\[
 \ell(1)=1,\qquad M_s(\ell)\succeq0,\qquad
 \ell(q)\le U+\delta/4.
 \tag{47.109}
\]
No separate numerical rank reconstruction is part of this assertion. A rational matrix can have full rank even when it is close to a singular matrix.

All source preparation, actual ideals, row data and any prior quantum calls retain their original costs. The two convex optimizations and moment tests added here are deterministic classical. The scalar decoder remains the established unary quantum operation; ordinary small-dimensional fiber CVP has its independently priced cost.

## 16. Small covariance rank gives an original word or a cut

Form the exact covariance
\(\Sigma_{ij}=\ell(y_iy_j)-\ell(y_i)\ell(y_j)\succeq0\).
When its rank is \(k\) within the paid ordinary-CVP dimension limit, the complete low-rank alternative applies with the following grid refinement.

For this terminal the original optimization domain is the full supplied affine lattice, apart from its stated forbidden zero. Auxiliary branch clauses may be dropped when seeking an original competitor. If the original problem itself imposes further constraints, the fiber minimum needs a separately paid constrained solver; an unconstrained but inadmissible fiber word is not accepted as a solution of that original problem.

Acquire the saturated integer row lattice of \(\ker_{\mathbb Q}\Sigma\), with basis \(T_0\), and put \(m=\ell(y)\). If any component \(a\) of \(T_0m\) is nonintegral, its zero-variance reading gives
\[
 \ell((t y-\lfloor a\rfloor)(t y-\lfloor a\rfloor-1))
       =(a-\lfloor a\rfloor)(a-\lfloor a\rfloor-1)<0.
 \tag{47.110}
\]
This is a valid original integer-word cut. Otherwise \(a=T_0m\) is integral. The integer row lattice of the rational kernel is saturated: an integer row with a nonzero multiple in it already belongs to it. Its Smith factors are therefore all one, so \(T_0\mathbb Z^d=\mathbb Z^{d-k}\). Rational elimination and saturation acquire these rows with polynomial written heights. This gives the actual nonempty affine fiber
\[
 C=\{y\in\mathbb Z^d:T_0y=a\}.
 \tag{47.111}
\]
Minimize the ORIGINAL objective on it, excluding \(y_{\rm forbid}\) when necessary, using the exact ordinary rank-\(k\) CVP contract. For an excluded minimizer, nonzero parity-coset CVPs and exact tie checks keep cost \(2^{O(k)}\); homogeneous SVP is used only when the original objective is centered at that point.

If its allowed minimum \(\mu_C\le U\), return the verified original minimizers. If \(\mu_C>U\), (47.67) gives \(\mu_C\ge U+\delta\). The globally valid polynomial
\[
 h_C=q-\mu_C+\max(1,\mu_C)\|T_0y-a\|^2
 \tag{47.112}
\]
then satisfies
\[
 \ell(h_C)=\ell(q)-\mu_C\le-3\delta/4.
 \tag{47.113}
\]
Validity holds inside \(C\) by its exact original minimum, and outside \(C\) because its integer residual has squared norm at least one and \(q\ge0\).

A rank-zero fiber containing only the forbidden original zero instead uses
\(\|T_0y-a\|^2-1\), with expectation \(-1\). All these are actual original-coordinate cuts. Their validity does not presume that (47.111) contains an unknown first. At \(U=\mu\), a returned original word is a first; at a larger grade it is an actual competitor.

The one-step cost is \(2^{O(k)}\) times a fixed polynomial in the written source and moment bits. For \(k=O(\log^2(2d))\), this is strict quasipolynomial. Every false and forbidden-point case is included. On a zero-free sign source \(x=A\sigma/2\), a positive unit-diagonal query \(\Gamma\succeq0\) also gives a section test when its measured grade is at most the cap. Clear the columns \(A\Gamma e_i\) needed to span \(\operatorname{im}(A\Gamma A^{\mathsf T})\) into the original lattice with denominators at most \(D\). Either a scanned difference gives a cap word or ellipsoid packing bounds the section rank by \(2^{53D^2}\). If \(2\Gamma\) is integral, a root factor gives rank at most 15 after testing its rows. A complete section miss separates the original query. [Bounded denominators and original sections](../research-audits/global-unconditional-audit-2026-12-06/LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md)

## 17. All integer gaps and the exact flat-moment terminal

Low covariance rank is not the only checkable structure. A negative polynomially weighted integer gap gives a valid cut without any representation by atoms. When an exact moment matrix is flat, rational multiplication algebra extracts every atom and either verifies an original word or supplies such a cut.

### Separating every adjacent-integer gap

Fix one ORIGINAL coordinate \(x=y_j\), and let \(v\) contain every monomial through degree \(s-1\), with \(m=\binom{d+s-1}{s-1}\) entries. From the available moments form
\[
 A_i=\ell(x^ivv^{\mathsf T})\quad(i=0,1,2),\qquad
 H(a)=A_2-(2a+1)A_1+(a^2+a)A_0.
 \tag{47.114}
\]
The assertion \(H(a)\succeq0\) means
\(\ell(p^2(x-a)(x-a-1))\ge0\) for every polynomial \(p\) in this written space. We can separate these inequalities for ALL integers \(a\), without enumerating a numerical coordinate interval.

Compute the exact bivariate polynomial
\[
 \det(I+uH(T))=\sum_{k=0}^m c_k(T)u^k,\qquad
 r=\max\{k:c_k\not\equiv0\},\qquad f(T)=c_r(T).
 \tag{47.115}
\]
There are \(O(m^2)\) coefficients because \(\deg c_k\le2k\). Fraction-free polynomial arithmetic, or bounded-degree exact interpolation, computes them in polynomial written cost and height.

For every real \(T\), symmetry gives real eigenvalues and
\(\det(I+uH(T))=\prod_i(1+u\lambda_i(T))\). Its degree in \(u\) equals the rank of \(H(T)\): the product of its nonzero eigenvalues cannot vanish. Therefore the rank is at most \(r\) everywhere and equals \(r\) whenever \(f(T)\ne0\).

If \(r=0\), \(H\) is identically zero. Otherwise \(f\ne0\), \(\deg f\le2r\), and the inertia of \(H(T)\) is constant on each open interval between consecutive real roots of \(f\). A change in a nonzero eigenvalue's sign would force a rank decrease. Test one integer in each interval containing an integer, and separately every integer root of \(f\). There are at most \(4r+1\) tests.

Exact real-root isolation and algebraic floor/ceiling tests find these integers, including in unbounded intervals. Root magnitude and separation bounds have polynomial binary height in the coefficients of \(f\). Exact rational LDL at a test point either confirms PSD or returns \(w\in\mathbb Q^m\) with \(w^{\mathsf T}H(a)w<0\). In the latter case
\[
 h(y)=(w^{\mathsf T}v(y))^2(y_j-a)(y_j-a-1)
 \tag{47.116}
\]
is nonnegative on every original integer word, has degree at most \(2s\), and satisfies \(\ell(h)<0\). Its expanded coefficients have polynomial written height.

Run this oracle for each original coordinate. It is exact separation in moment space for infinitely many integer indices and all square multipliers in a finite written space. It does not solve arbitrary thin SDP feasibility, force a low rank, or imply that nonflat moments have an underlying measure. The final subsection below explains its finite-budget insertion.

This also resolves a common integrality pitfall. If \(b+Ty\) is a full-rank integral score map, integer scores alone do not imply \(y\in\mathbb Z^d\): \(T=(2)\), \(y=1/2\) is a counterexample. One must also impose the actual image \(T\mathbb Z^d\), or test original coordinates as above.

### Flatness gives finitely many positive atoms

Suppose the exact rational moments pass
\[
 M_s(\ell)\succeq0,\quad \ell(1)=1,\quad
 R=\operatorname{rank}M_s(\ell)
      =\operatorname{rank}M_{s-1}(\ell).
 \tag{47.117}
\]
The Curto--Fialkow flat-extension theorem gives a unique representing measure for these truncated moments with exactly \(R\) distinct real atoms and positive masses. This is the named moment-theoretic import; flatness is an exact rank test, not a consequence of a true singleton target. The following finite extraction is the multiplication-algebra method developed by Laurent--Rostalski.

Choose \(R\) monomials \(\mathcal B=(b_1,\ldots,b_R)\) of degree at most \(s-1\), including one, whose moment columns are independent. Put
\[
 G=(\ell(b_ib_j))_{i,j}>0,\quad
 H_j=(\ell(b_i y_j b_k))_{i,k},\quad X_j=G^{-1}H_j.
 \tag{47.118}
\]
For the representing measure \(\ell=\sum_\nu w_\nu\delta_{a_\nu}\), the evaluation matrix \(V_{\nu i}=b_i(a_\nu)\) is invertible, and
\[
 G=V^{\mathsf T}\operatorname{diag}(w_\nu)V,\qquad
 X_j=V^{-1}\operatorname{diag}(a_{\nu j})V.
\]
Thus the rational \(X_j\) commute and are self-adjoint for the \(G\)-inner product.

For an integer \(c\ge0\), form
\[
 X(c)=X_1+cX_2+\cdots+c^{d-1}X_d.
 \tag{47.119}
\]
A pair of distinct atoms has equal value here at at most \(d-1\) values of \(c\). Testing \(c=0,\ldots,(d-1)\binom R2\) therefore finds a matrix whose characteristic polynomial \(\chi_c\) is squarefree. For \(d=1\), use \(X_1\). All its roots are real and distinct.

Every \(X_j\) is a unique polynomial \(p_j(X(c))\) of degree less than \(R\), found by rational linear algebra. Isolate each root \(\theta_\nu\) of \(\chi_c\); the complete atom list is
\[
 a_\nu=(p_1(\theta_\nu),\ldots,p_d(\theta_\nu)).
 \tag{47.120}
\]
Each atom is handled in one real algebraic field of degree at most \(R\), without forming a compositum of independent coordinate roots. If \(e\) represents the constant monomial, its mass is
\[
 w_\nu=e^{\mathsf T}G E_\nu e,\qquad
 E_\nu=e_\nu(X(c)),\qquad
 e_\nu(T)=\frac{\chi_c(T)}{(T-\theta_\nu)\chi_c'(\theta_\nu)}.
 \tag{47.121}
\]
The division is polynomial division, not inversion of a singular matrix.

Rational minor bounds control the matrices, characteristic polynomials and \(p_j\) by polynomial bit lengths in \(W,d\) and the written moment/source heights. Exact root isolation and algebraic signs have the same polynomial written cost. They pay close roots, small masses, large coordinate magnitudes and exact integer-boundary cases. No numerical gap or lower atom-mass promise is supplied.

### Original words or rational localizer cuts

For a rational quadratic \(h\) and the basis \(\mathcal B\), its localizer is
\[
 L_h=(\ell(b_i b_jh))_{i,j}
    =V^{\mathsf T}\operatorname{diag}(w_\nu h(a_\nu))V.
 \tag{47.122}
\]
If \(h\) is negative at an atom, this rational matrix is not positive semidefinite. An exact rational negative LDL vector gives \(p\in\operatorname{span}\mathcal B\) with \(\ell(p^2h)<0\). If \(h\ge0\) on the original target, so is \(p^2h\); its degree is at most \(2s\). No approximate interpolation selector or inverse atom weight is needed.

A nonintegral original coordinate \(a_{\nu j}\) is separated by \(h=(y_j-\lfloor a_{\nu j}\rfloor)(y_j-\lfloor a_{\nu j}\rfloor-1)\). If all the integer-gap oracles pass, no positive atom can be nonintegral, by (47.122). The forbidden original zero at \(y_{\rm forbid}\in\mathbb Z^d\) is separated by
\[
 h_0(y)=\|y-y_{\rm forbid}\|^2-1,
 \tag{47.123}
\]
which is nonnegative at every other integer point. This handles shifted objectives as well: a nonzero word of objective zero must not be discarded by an inappropriate \(q-\delta\) predicate.

If neither defect occurs, every positive atom is an allowed original integer word. They cannot all have grade above \(U\), because then every grade would be at least \(U+\delta\), contradicting the acquired mean-energy bound \(U+\delta/4\). Hence at least one actual original word through \(U\) is extracted. This is a complete word-or-cut alternative for the full original affine source with at most the stated zero exclusion. It does not presume that the measure contains the unknown first.

For a constrained original problem, include the actual admissibility tests. A violated proved quadratic gives the same cut. Higher-degree support requires sufficient truncation: for \(\deg h_j\le2a_j\), put \(a_{\max}=\max(1,a_j)\). The exact conditions
\[
 \operatorname{rank}M_s=\operatorname{rank}M_{s-a_{\max}},
 \qquad M_{s-a_j}(h_j\ell)\succeq0
 \tag{47.124}
\]
force every atom to satisfy every \(h_j\), by choosing a full evaluation basis in degree at most \(s-a_{\max}\) in (47.122). Scalar inequalities \(\ell(h_j)\ge0\) alone do not do this. For example the equally weighted atoms \(-1,1/2\) have positive mean \(y(y-1)\), although the second atom violates that gap.

All extracted candidates are checked in the original source and objective. At \(U=\mu\), an admitted nonzero word is a first. At a larger grade it is a competitor. Complete extraction lists the atoms of this measure; it need not list every original minimum tie. A kernel polynomial of a flat moment matrix vanishes on those atoms, not automatically on every retained first.

### The exact price of adding a valid cut

For any returned valid cut \(h\) with \(\Lambda(h)<0\), normalize
\(\widetilde h=h/(-\Lambda h)\). Add an independent multiplier in \([0,2]\). In the NATURAL dual (47.88) its exact contribution is
\[
 2[-\Lambda\widetilde h]_+=2
 \tag{47.125}
\]
at the old functional. Thus that particular witness can no longer certify an objective at most \(5/4\). This prices the removal of one functional; it does not prove that the next optimum has smaller covariance rank or is flat.

Old primal certificates remain feasible at new multiplier zero. A strict baseline persists by choosing a small positive new multiplier and subtracting its coefficient Gram from \(Z_0\). The degree is at most \(2s\), so the physical monomial dimension does not grow. Updated cut heights, automatic \(M_Z\), coercivity margins and optimization clocks are all charged. The fixed comparison point uses zero cut multipliers, so \(\kappa,w_{\min}\) and the chosen radial budget need not depend on the new cuts. The baseline keeps the same \(\nu_0\).

The cuts (47.110), (47.112), (47.116) remain valid on later original caps. On bounded integral atom features, a certified rational row is a positive combination of small integral valid rows, one of which is strict at the same query. Their bit heights depend on the feature dimension and coordinate bounds. Each row retains the validity domain and exceptions of the original cut. All budgets in (47.71) stay fixed during the search. [Compression at a rational query](../MARKED_SVP_HEIGHT_COMPRESSION.md)

For a prescribed portfolio, total cost is the sum of the expanded classical optimization costs and the paid source preparation, scalar lists and original CVP calls. In particular \(s=O(\log d)\), quasipolynomially many written cuts and trials, and the stated polynomial-logarithmic budget heights give quasipolynomial expanded work with a fixed original-bit exponent. A potentially long adaptive sequence has no asserted bound. Confidence is allocated to all inherited randomized or quantum preparation/readout calls; the new rational convex and algebraic operations themselves are deterministic.

## 18. A scalar covariance supplies an affine-ball test

A scalar projection gives a complete affine list and an original fiber test. For the whole marked module of any fixed native rank, the canonical filtration also determines the optimal normalized price of one centered affine list.

Retain the actual affine source coordinates \(y\in\mathbb Z^d\), the original objective \(q\), the queried cap \(U\), and the specified forbidden original word. In this section an output may leave an auxiliary chamber, but must satisfy the original problem. As in Section 16, extra constraints belonging to that original problem require a separately paid constrained fiber solver. The default domain is the whole supplied affine lattice apart from the forbidden word.

Let \(m=\ell(y)\) and \(\Sigma=\ell(yy^{\mathsf T})-mm^{\mathsf T}\succeq0\). Choose a written rational linear map
\[
 L_1:\mathbb Q^d\longrightarrow K,\qquad
 A=L_1\mathbb Z^d,\qquad J=RA,\qquad
 k_0=\dim_{\mathbb Q}\ker L_1.
 \tag{47.126}
\]
The actual additive image \(A\) and its fractional ideal closure \(J\) are different objects. Compute the former from the image columns and the latter from all their scalar rotations by rational HNF. For \(L_1\ne0\), \(J\) is a full nonzero fractional ideal, even when the ordinary rank of \(A\) is less than \(N\). Ideal membership will supply a containing list; only membership in \(A\) gives an original inverse fiber. A known affine offset in the reading can be absorbed into its target.

Put
\[
 c=\ell\bigl(|L_1(y-m)|^2\bigr)
   =\sum_{a,b}\Sigma_{ab}L_1(e_a)\overline{L_1(e_b)}\in K^+,
 \qquad g_0(J)=|\operatorname{Norm}(J)|^{2/N}.
 \tag{47.127}
\]
Rational LDL writes \(c\) as a sum of positive rational multiples of squared absolute values of field elements. Consequently either \(c=0\), or \(c\) is positive at every embedding. No representing probability measure is used.

**Inverse-covariance cap theorem.** If \(c\ne0\) and
\[
 \operatorname{GM}(c)<2g_0(J),\qquad\text{equivalently}\qquad
 \operatorname{Norm}_{K/\mathbb Q}(c)
       <2^N|\operatorname{Norm}(J)|^2,
 \tag{47.128}
\]
a complete unary affine list followed by rank-\(k_0\) original fiber minimization returns either an allowed original word through \(U\), or a rational quadratic nonnegative on that original cap and strictly negative at the supplied \(\ell\). Completeness has the explicitly allocated confidence of the list algorithm. Failure of (47.128) leaves this test unresolved.

Here is the metric and a rational radius with a paid strict margin:
\[
 \omega=c^{-1},\quad
 A_*={2^N|\operatorname{Norm}(J)|^2\over\operatorname{Norm}(c)}>1,
 \quad \eta=\min\left\{\tfrac12,{A_*-1\over N2^N}\right\},
 \quad R_*=1+\eta.
 \tag{47.129}
\]
For \(q_\omega(z)=\operatorname{av}(\omega z\bar z)\), the old expected energy is exactly one. Also
\((1+\eta)^N\le1+N2^{N-1}\eta<A_*\), and hence
\[
 \ell\bigl(q_\omega(L_1(y-m))\bigr)=1,
 \qquad 1<R_*<2g_\omega(J).
 \tag{47.130}
\]
All these quantities are exact field or rational data of polynomial written height. A small strict margin costs its binary precision, without enumeration up to \(1/\eta\).

Use the established complete closed-\(2g\) decoder on \(J\), with center \(L_1m\), metric \(\omega\), and squared radius \(R_*\). For every listed \(z\), decide whether \(z\in A\). If attained, integer normal forms acquire
\(\{y\in\mathbb Z^d:L_1y=z\}\), an actual ordinary rank-\(k_0\) affine lattice. Minimize the original objective on this fiber, retaining the forbidden-point and all-tie conventions of Section 16. A singleton is tested directly. The cost is \(2^{O(k_0)}\) times polynomial written arithmetic per label; no fractional-ideal metric is assigned to this ordinary fiber.

If one fiber has an allowed word through \(U\), return it. If every listed attained fiber has complete NO through \(U\), every original cap word has \(q_\omega(L_1(y-m))>R_*\). Thus
\[
 h(y)=q_\omega(L_1(y-m))-R_*\ge0
       \quad\text{on the original cap},\qquad
 \ell(h)=-\eta<0.
 \tag{47.131}
\]
The negativity is at the query that supplied \(m,\Sigma\), rather than at a substitute covariance. Unattained ideal labels and false original fibers are explicitly included in the cost.

This metric is optimal for the stated fixed-feature test. For any totally positive scalar weight \(e\), arithmetic--geometric mean gives
\[
 {\ell(q_e(L_1(y-m)))\over g_e(J)}
  ={\operatorname{av}(ec)\over g_0(J)\operatorname{GM}(e)}
  \ge {\operatorname{GM}(c)\over g_0(J)}.
 \tag{47.132}
\]
Equality holds at \(e=c^{-1}\) and center \(L_1m\). Thus (47.128) is exact for this scalar test. On the full module average the centered covariance over the mark, retaining the original mean \(m\). When this average is positive, let \(d_i,s_i\) be the ordinary dimensions and squared slopes of its inverse metric in the canonical filtration. The optimal centered price divided by the least squared slope is \(\sum_i d_i/s_i\). Rescaling the graded blocks gives a rational metric within a factor two. At a fixed price budget the complete affine list returns a cap word or a cut violated at this query. For a singular average, first solve the integral affine slice of its range. Even the uniform rotations of a unary first can have optimal price of order \(n\). [Fixed-rank optimum and affine slices](../research-audits/global-unconditional-audit-2026-12-06/INVERSE_COVARIANCE_AFFINE_CAP_ORACLES_AND_SCHUR_RESIDUAL_READOUT.md)

If \(c=0\), take a saturated integer row basis \(T_0\) of the rational row space of \(L_1\). Then \(T_0\Sigma T_0^{\mathsf T}=0\), \(\ker T_0=\ker L_1\), and saturation makes its integer target full. A nonintegral component of \(T_0m\) gives the negative integer gap (47.110). Otherwise the fiber \(T_0y=T_0m\) is attained. Its complete original minimization either returns a word through \(U\), or gives the cap-valid cut
\[
 \|T_0y-T_0m\|^2-1,\qquad
 \ell\bigl(\|T_0y-T_0m\|^2-1\bigr)=-1.
 \tag{47.133}
\]
This includes forbidden singletons and allowed singletons above the cap. For \(L_1=0\), the fiber is the whole original source, so its full dimension is charged. No dimension reduction is claimed in that case.

### An exact source grid extends the radius test

There is an arithmetic strengthening of (47.128), including its closed endpoint. Keep \(c\ne0\), the same metric \(\omega=c^{-1}\), and the unchanged query. In the ACTUAL integral source coordinates write
\[
 \phi(y)=q_\omega(L_1(y-m))
        =b+\lambda^{\mathsf T}y+y^{\mathsf T}Hy,
 \qquad \ell(\phi)=1.
\]
Compute the positive rational gcd
\[
 h=\gcd_{\mathbb Q}\left(
 \{\phi(e_i)-b\}_i,\ \{2H_{ii}\}_i,\
 \{2H_{ij}:i<j\}\right).
\]
The identity
\[
 \phi(y)=b+\sum_i(\phi(e_i)-b)y_i+
       \sum_i2H_{ii}\binom{y_i}{2}+
       \sum_{i<j}2H_{ij}y_iy_j
\]
places every original value in \(b+h\mathbb Z\). Conversely its coefficients are first and second finite differences of actual source values, so this is the exact additive difference grid. Not every grid level need be attained. Here \(h>0\), since a nonzero \(L_1\) and the positive scalar metric give \(H\ne0\).

Set
\[
 R_0=b+h\left\lfloor\frac{1-b}{h}\right\rfloor,
 \qquad R_0\le1<R_0+h.
\]
If \(R_0<0\), nonnegativity of \(\phi\) immediately gives the globally source-valid cut \(\phi-(R_0+h)\), with OLD value \(1-(R_0+h)<0\). If \(R_0\ge0\) and \(R_0\le2g_\omega(J)\), list through squared radius \(R_0\) using the same center, actual-image filtering and original fibers as above. Complete NO implies \(\phi\ge R_0+h\) on the original cap, giving the same strictly negative cut. At \(R_0=0\), only the center label and its one original fiber need be tested.

The radius comparison is exact:
\[
 R_0^N\operatorname{Norm}(c)
     \le2^N|\operatorname{Norm}(J)|^2.
\]
Thus \(\operatorname{GM}(c)\le2g_0(J)\) suffices, including equality, and the source grid may also pass when \(1>2g_\omega(J)\). The continuous optimality statement (47.132) remains valid: the extra separation comes from the next integer-source value, rather than a radius above the OLD mean. A zero-content written quadratic is constant and is handled directly; the \(c=0\) branch above is unchanged.

The grid uses \(O(d^2)\) rational coefficients, gcd and one floor, without a numerical grade or denominator scan. Positive-radius readout has the same cost (47.136), original-height exponent and list-completeness confidence. A NO cut retains the searched cap as its validity ceiling. Filtering cannot certify completeness of a probabilistic list, and a branch-restricted inverse gives only a branch-valid cut.

For a calibrated example, take \(K=\mathbb Q(i)\), source \(\mathbb Z[i]\), identity reading, original squared norm, excluded zero and \(U=3\). The PSD query \(m=(1/2,0)\), \(\Sigma=(17/16)I_2\) has expected original energy \(19/8<3\). Its field covariance is \(c=17/8>2\), so (47.128) fails. Yet
\[
 \phi(y)=\frac8{17}\bigl((y_1-\tfrac12)^2+y_2^2\bigr),
 \quad b=\frac2{17},\quad h=\frac8{17},\quad
 R_0=\frac{10}{17}<\frac{16}{17}=2g_\omega(J),
 \quad R_0+h=\frac{18}{17}>1.
\]
The new list contains the original word \(1\). This separates the two acquired tests on the same easy source and query; it supplies no general passing guarantee. The [standalone value-grid proof](../research-audits/global-unconditional-audit-2026-12-06/ACTUAL_SOURCE_VALUE_GRIDS_AND_INVERSE_COVARIANCE_CAP_TESTS.md) records the full source, boundary and confidence contract.


### A Schur residual with few ordinary inverse coordinates

There is an input-computable family of maps with a small inverse dimension. Suppose the source has a full unary chart \(x=a_0+By\), where \(B\) is an ordinary basis of a fractional ideal and \(y\in\mathbb Z^N\). From a written matrix \(f\) of \(k\) ordinary readings choose covariance-independent rows \(f_0\). Define
\[
 P=f_0\Sigma f_0^{\mathsf T}>0,\quad C=\Sigma f_0^{\mathsf T},
 \quad \Pi=CP^{-1}f_0,\quad
 \Sigma_0=\Sigma-CP^{-1}C^{\mathsf T}.
 \tag{47.134}
\]
An empty independent bank means \(\Pi=0\) and \(\Sigma_0=\Sigma\). Since \(f_0C=P\), direct multiplication gives
\[
 \Pi^2=\Pi,\qquad
 (I-\Pi)\Sigma(I-\Pi)^{\mathsf T}=\Sigma_0\succeq0.
 \tag{47.135}
\]
Use \(L_1=B(I-\Pi)\). Its ordinary kernel is \(\operatorname{im}\Pi\), of dimension \(\operatorname{rank}(f\Sigma f^{\mathsf T})\le k\). The scalar covariance (47.127) is computed from \(\Sigma_0\), so the variance removed by the Schur complement does not enter its test. Recompute the actual image and ideal closure for this map. Its binary denominators and the enlargement from \(A\) to \(J\) affect the measured scale; projection is not assumed to improve (47.128). The map need not be \(K\)-linear, and a proper ordinary source must use its own written map rather than this full-span formula.

For a paid bank of \(M\) maps, let \(k_{\max}\) bound their actual inverse dimensions. Complete affine lists, original fibers, and all failed labels cost
\[
 M\,2^{O(\log^2(2N))}\,2^{O(k_{\max})}
       \operatorname{poly}(N,d,\beta,\log(1/\varepsilon)).
 \tag{47.136}
\]
Here \(\beta\) includes the original source, query and acquired map heights. There is a fixed exponent on that binary height. The new formation is classical; the affine list is the existing unary quantum algorithm. The bound is quasipolynomial for a quasipolynomial bank and \(k_{\max}=O(\log^2(2N))\).

## 19. Integral content supplies a second cap test

**Primitive Hermitian values below twice the minimum.** Let \(L=\bigoplus_i I_i e_i\) be a projective \(R\)-module with positive invariant metric, squared minimum \(\mu\), and \(C=\sum_i(x_i)I_i^{-1}\) for \(0\ne x\in L\). In the ordinary lattice underlying \(L\otimes_R\bar L\), the tensor \(x\otimes\bar x\) is divisible by a rational prime \(p\) exactly when \(C\bar C\subseteq pR\), by its coordinates in the tensor pseudo-basis. Such divisibility gives a nonzero original word of grade at most \(q(x)/2\).

Indeed, at \(2\) the unique prime valuation forces \(x/(1+i)\in L\). For odd \(p\) the entire \(p\)-part of \(C\) descends to an ideal \(D\) of the standard subfield of degree \(d=\min(N,2^{v_2(p-1)-1})\) for \(p\equiv1\bmod4\), or \(d=\min(N,2^{v_2(p+1)})\) otherwise. When \(d<N\), the order of \(p\) modulo \(2N\) is \(N/d\) times its order modulo \(2d\), so each lower place has one unramified extension. Then \(D\bar D\subseteq(p)\) gives \((\operatorname{N}D)^{2/d}\ge p\). The original lattice contains \(D^{-1}x\). Its squared determinant scale is at most \(q(x)/p\), since the normalized trace metric of the lower power basis is the identity and the geometric mean of the induced weights is at most their mean \(q(x)\). The Euclidean ball bound gives \(\gamma_d\le(d+2)/\pi<p/2\) for \(p\ge7\), as \(d\le p+1\). It suffices also for \(p=5\), where \(d\le2\). Over \(3\), divide by an occurring \(1\pm\sqrt{-2}\), of constant squared modulus three, or by \(3\) in degree two. [Subfield cofactor descent](../SMALL_FIELD_COFACTOR_CUTS.md) · [Odd prime descent](../research-audits/dyadic-single-row/NO_ODD_PRIME_OF_RESIDUE_DEGREE_AT_LEAST_ONE_EIGHTH_ON_NEAR_FIRST_WORDS.md)

Thus every \(q(x)<2\mu\) has primitive Hermitian tensor. The endpoint is sharp at \((1+i)x\) for a first \(x\). In unary coordinates \(q(x)=\operatorname{av}(\alpha x\bar x)\), a specified totally positive rational ray contains at most one such value \(\alpha x\bar x\). Take its primitive positive generator in the fractional ideal \(\alpha I\bar I\) by HNF. Finding a word representing that value is a separate norm equation. [Earlier first-shell result on canonical ideal classes](../research-audits/dyadic-single-row/FLAT_PROFILE_GRADE_AND_SPREAD.md#primitive-hermitian-profiles-on-the-first-shell) · [Profile-ray search](../research-audits/dyadic-single-row/GLOBAL_PROFILE_RAY_SEARCH.md)

For an arbitrary cap, an integral statistic from uncentered moments gives a complete list below expectation eleven and a deterministic variant below two.

This section has a more specific source hypothesis than Section 18. Supply a full homogeneous \(R\)-module
\[
 \mathcal L=B\mathbb Z^{Nr}\subset K^r
 \tag{47.137}
\]
with its actual ordinary basis and positive native Hermitian original objective. The module can be nonfree over \(R\). Original zero is excluded. This hypothesis must be checked in the current original chart: a general affine source or a packed additive source is not silently substituted for (47.137). The order-one restriction of the acquired \(\ell\) suffices; no higher moments or true first-shell distribution are needed.

Form \(H=\ell(xx^*)\), including the contribution of the mean. It is PSD at every embedding. Acquire its field image \(W\), a basis \(E:K^k\to W\), a left inverse \(F\), and a \(K\)-linear annihilator \(P\) of \(W\). Then \(k=\operatorname{rank}_K H\) and \(FHF^*\) is positive definite at every embedding when \(k>0\). Rational elimination and HNF acquire the actual section \(\mathcal L_W=\mathcal L\cap W\) and its coordinate ideals
\[
 I_j=F_j(\mathcal L_W),\qquad h_j=(FHF^*)_{jj}\gg0.
 \tag{47.138}
\]
Each \(I_j\) is a full fractional ideal. It is obtained from the actual section, not from the formal field support alone.

On an ordinary integral basis \(b_{j,1},\ldots,b_{j,N}\) of \(I_j\), compute
\[
 (G_j)_{ab}=\operatorname{av}(b_{j,a}\overline{b_{j,b}}/h_j).
 \tag{47.139}
\]
Let \(a_j>0\) generate the rational subgroup spanned by ALL entries of \(G_j\). A common denominator and one integer gcd compute this bilinear content. The Gram \(G_j/a_j\) is integral and primitive. Consequently
\[
 q_j(z)=\operatorname{av}(|z|^2/(a_jh_j)),\quad
 T(x)=\sum_{j=1}^k q_j(F_jx),\quad
 \rho=\ell(T)=\sum_{j=1}^k a_j^{-1}
 \tag{47.140}
\]
are acquired exactly. On \(\mathcal L_W\), \(T\) is integer-valued and positive on nonzero words. It is nonnegative on the whole vector space. Changing the ordinary basis of an ideal leaves its content unchanged; multiplying a coordinate by a nonzero field scalar gives an isometric actual Gram and also leaves the content unchanged. Scaling a reading alone cannot improve \(\rho\).

To cover cap words outside \(W\), choose an ordinary integer \(c>0\) with \(cP(\mathcal L)\subset R^{r-k}\), and put
\[
 B_W(x)=\sum_{i=1}^{r-k}\operatorname{av}|c(Px)_i|^2.
 \tag{47.141}
\]
The dyadic power basis is orthonormal, so \(B_W\) is zero on \(W\) and a positive integer on every source word outside it. Also \(\ell(B_W)=0\), because \(PHP^*=0\). Denominator clearing has polynomial binary cost. For \(W=K^r\), use \(B_W=0\). For \(H=0\), take \(P=I\); then \(B_W-1\) already is a globally valid nonzero-word cut with expectation \(-1\).

**Content cap theorem.** If \(k>0\) and \(\rho<11\), the algorithm below returns an actual nonzero original word through \(U\), or a native Hermitian quadratic plus a constant that is nonnegative on the entire original energy cap and negative at this same \(\ell\). Every complete-list error is charged. The statistic and the test are always acquired; the inequality \(\rho<11\) is a conditional gate.

For each actual integral unary lattice \((I_j,q_j)\), invoke the public complete ball theorem through squared grade ten. It supplies every \(z_j\) with \(q_j(z_j)\le10\), including zero and all ties, in unary quantum cost \(2^{O(\log^2(2N))}\operatorname{poly}(\beta,\log(1/\varepsilon_j))\). No unimodularity or principal ideal hypothesis is imposed. Form only tuples satisfying \(\sum_jq_j(z_j)\le10\), and reconstruct \(x=Ez\). Check \(x\in\mathcal L\), \(x\ne0\), and its ORIGINAL energy \(q(x)\le U\). The product of coordinate ideals can strictly contain \(F(\mathcal L_W)\); the original membership test is essential.

The shared grade bound keeps tuple processing polynomial even in written \(k\). In an integral lattice of ordinary dimension \(D\), a shell of integer squared grade \(s>0\) has at most \(\binom{D+2s}{2s}\) points. For each shell vector \(v\), the polynomial
\(\prod_{a=-s}^{s-1}(\langle v,X\rangle-a)\)
vanishes on every other shell vector and not on \(v\). These polynomials are linearly independent in degree at most \(2s\), proving the bound. Applied to successive direct sums, the number of partial tuples through grade ten is at most
\[
 1+\sum_{s=1}^{10}\binom{jN+2s}{2s}
 \tag{47.142}
\]
after \(j\) coordinates. Extending these lists under the common budget therefore costs \((Nk)^{O(10)}\) polynomial-bit operations, rather than a full Cartesian product of \(k\) lists.

If no tuple gives an allowed original cap word, completeness and integrality force \(T\ge11\) on the nonzero original cap inside \(W\). Outside \(W\), use \(B_W\ge1\). Thus
\[
 h_{10}(x)=T(x)-11+11B_W(x)\ge0
       \quad\text{on that original cap},\qquad
 \ell(h_{10})=\rho-11<0.
 \tag{47.143}
\]
All terms are native Hermitian plus a constant. In particular their expectation is determined by the uncentered \(H\). The proof did not assume that all cap words lie in its image, or that \(H\) came from actual words.

### The deterministic grade-one option

Set \(w_j=a_jh_j\). Integrality of every bilinear pairing and its scalar rotations gives
\(w_j^{-1}I_j\bar I_j\subset R\): its power-basis coefficients are precisely these pairings. If \(q_j(z)=1\), the totally positive algebraic integer \(z\bar z/w_j\) has average one. Its positive integer norm and AM--GM force it to equal one. Hence
\[
 w_jR=(z\bar z)R\subset I_j\bar I_j\subset w_jR,
 \qquad I_j=zR.
 \tag{47.144}
\]
The last equality follows also by taking norms of the two fractional ideals \(zR\subset I_j\).

First test \(I_j\bar I_j=w_jR\). If it fails, the nonzero grade-one list is empty. If it holds, the established prescribed-generator algorithm decides whether there is \(z\) with \(I_j=zR\) and \(z\bar z=w_j\), and constructs one on YES. Its exact input hypothesis is now met. Multiplication by the \(2N\) roots of unity gives every grade-one word: the quotient of any two is a unit of absolute square one, hence a root of unity. Include zero and test the single-coordinate unit tuples in the original source and energy. If \(\rho<2\), a complete NO gives the cut
\[
 \rho<2,\qquad h_1=T-2+2B_W,
 \qquad \ell(h_1)=\rho-2<0.
 \tag{47.145}
\]
This variant is deterministic classical. It makes no arbitrary prescribed-norm call and enumerates no unknown cofactor.

The full grade-ten cost is
\[
 k\,2^{O(\log^2(2N))}
   \operatorname{poly}(N,r,\beta,\log(k/\varepsilon))
   +(Nk)^{O(10)}\operatorname{poly}(N,r,\beta).
 \tag{47.146}
\]
Only the complete unary lists are new calls to a previously developed quantum algorithm. Ideal formation, contents, support penalties and tuple processing are classical. All written coordinate choices and their heights are charged. A source-computed bank of alternative field bases is processed at its full size; no favorable orientation is assumed.

### Cap validity, confidence, and the original query

The data from (47.109) have \(\ell(q)\le U+\delta/4\), but these readers test actual words against the exact original cap \(q\le U\). They neither round the mean energy down nor assume that the query is supported in that cap. Both sections obtain a cut from a COMPLETE NO of an original inverse. Exact output checks certify every returned word, but do not certify that a quantum list omitted none. For a bounded portfolio, allocate the total error over every unary list and every outer call before accepting NO-based cuts. A recognized failure returns a miss. A summable schedule such as \(\varepsilon/[j(j+1)]\) is also valid, with its logarithmic amplification cost, but supplies no bound on the number of calls.

The cuts (47.131), (47.133), (47.143), and (47.145) are valid through their queried cap and every smaller cap, rather than automatically at all larger energies. They may be inserted into the bounded processor after fixing that validity ceiling as \(U_{\max}\), or into a later search entirely below it. One must not add them to a larger fixed-grade family without a new validity proof. On the joint list-completeness event, their validity holds on every original word in the stated domain, and hence on any retained first subset there.

Each cut has degree two in original coordinates. Its negative expectation is evaluated at the original \(\ell\); with \(\Lambda=w\ell\), the independent multiplier normalization (47.125) therefore applies to that same dual witness. The physical SOS order does not increase, although new coefficient heights and baseline bounds are charged. A word through \(U\) is a first only when \(U\) is the original first grade or an independent original-grade certificate proves optimality. Neither gate is asserted to pass uniformly, and repeated cap cuts have no asserted termination bound.

## 19A. One homogeneous tag and a controlled first projector cut

The next two results add a complete inverse for small affine tag planes and a way to retain one deliberately chosen projector statistic during covariance replacement. The replacement does not make the unchanged original query have small rank.

### A bounded integral tag with a complete original inverse

Here the all-input score construction concerns the original homogeneous marked-lattice shortest-vector problem, of native rank \(r\), field degree \(N\) and ordinary dimension \(d=rN\). Thus \(q(y)=y^{\mathsf T}Gy\) in the actual integer coordinates; this original norm and its ties are retained. The paid [orbit-score construction](../TIGHT_ORBIT_READINGS.md) acquires a square integral nonsingular matrix \(S\), with its rows grouped into \(r\) signed root orbits, and an actual nonzero incumbent of grade \(U_0\). It supplies an explicit integer score bound \(Q=O_r(d^4)\) at fixed native rank. Check the orbit identities, the incumbent and, for every row \(s_i\),
\[
 U_0s_iG^{-1}s_i^{\mathsf T}\le Q^2.
 \tag{47.147}
\]
Cauchy--Schwarz then certifies \(|s_i y|\le Q\) for EVERY original word with \(q(y)\le U_0\). Accepted cap coverage is exact; the source preparation retains its proved quantum clock and confidence. No recognition of the incumbent's approximation ratio to the unknown minimum is needed for this check. Use this construction only at queried grades \(U\le U_0\).

Let \(e\) be the least dyadic integer at least \(r\), and put \(M=eN\), \(K'=\mathbb Q(\eta)\), \(R'=\mathbb Z[\eta]\), where \(\eta=\zeta_{2M}\) and \(\eta^e=\zeta_{2N}\). With \(\zeta=\zeta_{2N}\), put \(z_i(y)=\sum_{j<N}(Sy)_{ij}\zeta^j\), ordering each score orbit so that \(z_i(\zeta y)=\zeta z_i(y)\), and define
\[
 w(y)=\sum_{i<r}\eta^i z_i(y),\qquad
 \sigma(\eta)=\eta^{-3},\qquad F(y)=w(y)^3\sigma(w(y)).
 \tag{47.148}
\]
The score coefficients occupy distinct powers \(\eta^{i+ej}\); hence packing is injective, with ordinary coefficient extraction and \(S^{-1}\) as inverse. Unused power coordinates and actual integral source membership are checked. The packed source is additive and need not be an \(R'\)-ideal. The tag is integral, homogeneous of degree four and constant on every original signed root orbit.

Signed convolution bounds every tag coefficient on the cap by \(H=M^3Q^4\). Choose
\[
 q_{\rm tag}=2^m>2H\text{ minimally},\qquad q_{\rm tag}\le4H.
 \tag{47.149}
\]
A tag residue modulo \(q_{\rm tag}R'\) therefore specifies at most one possible exact bounded tag, obtained by centering the coefficients. The [complete quartic inverse](../research-audits/dyadic-single-row/ONE_QUARTIC_INTEGER_READING_FOR_ORIGINAL_SHORTEST_ORBIT_FIBERS.md) lists every bounded \(w\) for that exact tag in deterministic polynomial written time, including false tags. It keeps the automorphism unit in its ramified normalization; it assumes neither a supplied valuation nor a unit tag. Exact unpacking, original membership, nonzeroness and the ORIGINAL norm filter the list. An exact tag has at most \(2M\) roots, possibly several original rotation orbits; all are checked.

A written ordinary-rank-\(b\) affine plane \(\mathcal P\subset K'\) has either no integral point or an attained rank-\(b\) affine lattice \(\mathcal P\cap R'\). Reduce each integer basis coefficient modulo \(q_{\rm tag}\), giving at most \(q_{\rm tag}^b\) trials. Center each residue, test its EXACT tag against \(\mathcal P\), and run the preceding inverse. This reads every original cap word mapping to the plane, in
\[
 (MQ)^{O(b+1)}\operatorname{poly}(d,\beta)
   =N^{O_r(b+1)}\operatorname{poly}(\beta)
   \quad\text{at fixed }r,
 \tag{47.150}
\]
after score preparation. The polynomial exponent on original binary height \(\beta\) is fixed. Binary-tall offsets do not create a numerical-height scan. Thus \(b=O(\log N)\) gives strict quasipolynomial readout; fixed \(b\) gives polynomial post-preparation time.

Supply an exact rational normalized positive order-one TAG query, with mean \(v\) and covariance \(\Sigma_F\). It may be a separate block, or be computed from physical moments through degree eight with sufficient moment positivity; ordinary physical order-one data alone do not determine it. Take a saturated integer basis \(T\) of \(\ker\Sigma_F\). A nonintegral coordinate of \(Tv\) gives the adjacent-integer cut of Section 16. Otherwise \(Tv=a\) is attained over the integral tag coordinates. The plane \(Tz=a\) has dimension \(b=\operatorname{rank}\Sigma_F\), so (47.150) either returns an original cap word or proves the cap-valid OLD-query separator
\[
 h(z)=\|Tz-a\|^2-1\ge0,
 \qquad \ell(h)=-1.
 \tag{47.151}
\]
This is a complete original inverse, not an assumption of an occupied tag center. The pulled-back cut has physical degree at most eight, so using it in the physical certificate requires the corresponding order, at least \(s=4\). Its validity ceiling is the queried original cap. A true query on one original rotation orbit has tag covariance zero, but no algorithm supplying that true query is inferred.

### Retaining one first projector price at rank eight

There is a further operation for ANY supplied scalar tag query over a dyadic field. Write \(F^+=(K')^+\), choose a written totally positive \(\alpha\in F^+\), use \(\operatorname{av}_{K'}=M^{-1}\operatorname{Tr}_{K'/\mathbb Q}\), and put
\[
 c=\ell((F-v)\overline{(F-v)}),\qquad
 E=\operatorname{av}_{K'}(\alpha c),\qquad
 c=b_1^2+\cdots+b_4^2,\quad b_j\in F^+.
 \tag{47.152}
\]
If \(c=0\), positivity implies \(\Sigma_F=0\), and the point inverse applies directly. Otherwise \(c\) is totally positive. The already proved [real-dyadic four-square compiler](../research-audits/original-target-2026-12-05/continuation/FOUR_SQUARE_COMPILER_AUDIT.md) acquires the four \(b_j\) in classical Las Vegas expected polynomial bit time, with recognized bounded-clock amplification.

Let \(V=\operatorname{span}_{\mathbb Q}\{b_1,\ldots,b_4\}\) and let \(\Sigma_R\) be their ordinary column-square covariance. Keep the same mean \(v\). Its range has dimension at most four and its native covariance is \(c\). Multiplication by \(i\) gives a second covariance \(\Sigma_I\) with range \(iV\) and the same native covariance. Since \(\alpha\) and the \(b_j\) are real at the CM involution, \(V\) and \(iV\) are orthogonal for \(q_\alpha(z)=\operatorname{av}_{K'}(\alpha z\bar z)\).

Write \(G_\alpha\) for the ordinary power-basis Gram of \(q_\alpha\). Compute the rational \(q_\alpha\)-orthogonal projection \(P\) onto \(V\), its complementary quadratic matrix \(Q_\perp=(I-P)^{\mathsf T}G_\alpha(I-P)\), and the OLD price
\[
 \tau=\operatorname{tr}(Q_\perp\Sigma_F),\quad
 0\le\tau\le E,\qquad
 \widehat\Sigma=(1-\tau/E)\Sigma_R+(\tau/E)\Sigma_I.
 \tag{47.153}
\]
The two endpoints have projector prices zero and \(E\). Hence this exact rational mixture has rank at most eight and preserves the OLD mean, native covariance and this ONE projector price. All supplied \(\alpha\), source-chart and coset heights are included in the polynomial bit cost. It does not preserve arbitrary other tag quadratics or mixed physical/tag moments. Separate physical moment blocks can be left unchanged; an unchanged cross block in a joint covariance requires a separate proof of positivity.

The first plane \(v+V\) has ordinary dimension at most four. For the integral tag \(F\), its complete inverse is (47.150). If that inverse returns NO, set \(\psi(z)=(z-v)^{\mathsf T}Q_\perp(z-v)\). Its values on \(R'\), or a tighter known actual tag coset, lie in a computed rational grid \(b_0+h\mathbb Z\). The finite-difference formula of Section 18 gives \(h\), without enumerating grid levels. Its least strictly positive grid value is
\[
 \eta_{\rm grid}=b_0+h\left(\left\lfloor-b_0/h\right\rfloor+1\right)>0,
 \qquad \psi-\eta_{\rm grid}\ge0\text{ on the original cap}.
 \tag{47.154}
\]
A zero-content constant restriction is handled directly. The cut's OLD expectation is \(\tau-\eta_{\rm grid}\). If negative, it already separates the unchanged query. Otherwise (47.153) retains that same, nonnegative old value at rank at most eight. The new covariance plane can again be read completely, now at dimension at most eight. Any new cut is negative at the replacement to which its plane belongs; it must be evaluated on the unchanged OLD tag moments before being called an old-query separator.

Thus the first-plane and new-plane readouts are both paid polynomial post-preparation operations at fixed original native rank. There is no automatic two-step guarantee of an original word or an old-query cut. For a nontrivial mixture the new range is \(V+iV\), already invariant under \(i\), so the same rotation no longer gives opposite projector endpoints. No uniform rank bound, pin bound or number of later refinements follows. One scalar field tag makes these individual readouts affordable; it does not remove the original selection problem.

## 19B. Smaller primitive tags and covariance chosen for an objective

The preceding tag reads the whole original cap. A second tag improves the residue modulus on a smaller domain that still contains every original first. Separately, a supplied quadratic objective can guide the covariance replacement. These operations retain different information, so their composition must keep the original query and the protected domain explicit.

### A linear score modulus on the primitive domain

Keep the homogeneous marked source, incumbent \(U_0\), and certified score matrix \(S\) of (47.147). Independently acquire integral \(R\)-linear rows \(W_i:L\to R\), \(0\le i<r\), whose reductions form a dual basis modulo \(\pi=1-\zeta\). They are obtained by ordinary normal forms on \(\operatorname{Hom}_R(L,R)\) and binary elimination. Projectivity of \(L\) over \(R\) makes the reduced dual pairing perfect. Consequently the ordinary square matrix \(A_W\) of \(W=(W_i)\) has odd determinant, which is checked exactly. Its coefficients may be numerically large; their binary heights are polynomial in the source.

Use the same relative field \(K'\), degree \(M=eN\), and basis as in Section 19A, but pack these local readings:
\[
 w_{\rm loc}(x)=\sum_{i<r}\eta^iW_i x,\qquad
 L_{\rm prim}=L\setminus(1+\mathrm i)L,\qquad
 0\le v_{\pi'}(w_{\rm loc}(x))<M/2\quad(x\in L_{\rm prim}),
 \quad\pi'=1-\eta .
 \tag{47.155}
\]
Here \(\mathrm i=\zeta^{N/2}=\eta^{M/2}\). To prove the valuation assertion, the exact relative basis gives
\(w_{\rm loc}(x)\in(1+\mathrm i)R'\) if and only if every \(W_i x\) lies in \((1+\mathrm i)R\). The cokernel \(R^r/W(L)\) has odd order. Multiplication by \(1+\mathrm i\) is invertible on it, since its square is \(2\mathrm i\). Thus the displayed divisibility is equivalent to \(x\in(1+\mathrm i)L\). Finally \(q((1+\mathrm i)y)=2q(y)\) in the original invariant metric, so every nonzero original first belongs to \(L_{\rm prim}\). This proof includes possible cancellations among packed lanes.

Define a new tag, distinct from the bounded-score tag \(F\):
\[
 F_{\rm prim}(x)=w_{\rm loc}(x)^3\sigma(w_{\rm loc}(x)),\qquad
 \sigma(\eta)=\eta^{-3},\qquad
 a=\min\{j\ge1:2^j>2Q\},\quad q_{\rm prim}=2^{a+4}\le64Q .
 \tag{47.156}
\]
It remains integral, homogeneous and constant on original signed root orbits. The field values themselves need not have small numerical coefficients.

**Primitive residue theorem.** Every proposed residue of \(F_{\rm prim}\) modulo \(q_{\rm prim}R'\) has a complete deterministic polynomial-bit inverse on \(L_{\rm prim}\cap\{q\le U\}\), for every \(0\le U\le U_0\). There are at most \((2M)^3\) candidates per residue before exact filtering.

Indeed a true primitive word has \(h=v_{\pi'}w_{\rm loc}<M/2\), and the proposed tag residue has visible valuation \(4h<2M\). Reject zero, a valuation not divisible by four, or \(h\ge M/2\). In every other case divide by the known factor
\[
 \alpha_h=(\pi')^{3h}\sigma(\pi')^h,\qquad
 (a+4)M-4h\ge(a+2)M+4 .
 \tag{47.157}
\]
The normalized target is a unit known beyond \(a+2\) binary digits. The published finite-unit algorithm lists every solution of \(u^3\sigma(u)\) at that precision, with at most \((2M)^3\) survivors at every uniformizer depth. Its clock is polynomial, including false labels. The automorphism unit in \(\alpha_h\) cannot be discarded.

Multiplication by \((\pi')^h\) gives every possible \(w_{\rm loc}\bmod2^aR'\). Unpack the relative lanes and reject nonzero unused lanes. Invert the odd matrix \(A_W\) modulo \(2^a\), giving \(x\bmod2^aL\). Evaluate \(Sx\) modulo \(2^a\). Its coefficients center uniquely into \([-Q,Q]\) by (47.147), and rational \(S^{-1}\) then gives the only possible original word for that score vector. Check actual integral membership, nonzeroness, primitivity, the original cap and the proposed tag residue exactly. Thus the local readings need no archimedean bound, and the short scores need no odd determinant.

For a written ordinary-dimension-\(b\) affine tag plane, enumerate the residues of its actual integral affine lattice, retaining its offset, and test each reconstructed EXACT tag against the plane. The complete cost after score preparation is
\[
 q_{\rm prim}^{\,b}\operatorname{poly}(M,d,\beta,\log Q)
       =(2Q)^{O(b)}\operatorname{poly}(M,d,\beta).
 \tag{47.158}
\]
All cap ties and false branches are included. A low-rank positive query in these tag coordinates therefore has the same kernel-plane terminal as (47.151), but its NO-based cut is valid only on the primitive queried cap. This is enough for the retained-first formulation of Section 2, because every first is primitive. It is not a whole-cap infeasibility certificate. The tag data still require physical degrees four and eight, and the strict quasipolynomial plane regime remains \(b=O(\log N)\) at fixed \(r\). Source preparation retains its original quantum clock; the residue inverse is classical and deterministic.

### Optimizing a written covariance objective

Let \(z\) be any scalar field coordinate in a dyadic field of degree \(M\), with rational mean \(v\) and native covariance \(c=\ell((z-v)\overline{(z-v)})\). A normalized positive semidefinite rational query has either \(c=0\), in which case its covariance is zero, or \(c\) totally positive. In the latter case write \(\mathcal T\) for the rational native-moment map and \(M_c\) for multiplication by \(c\) in the ordinary power basis. The full real completion class has an exact rational center:
\[
 \mathcal N_c=\{\Sigma\succeq0:\mathcal T(\Sigma)=c\},
 \qquad \Sigma_0=M_c/M\succ0,\qquad
 \mathcal T(\Sigma_0)=c,\qquad
 \operatorname{tr}\Sigma=\operatorname{av}(c).
 \tag{47.159}
\]
The power basis is orthonormal for \(\operatorname{av}(x\bar x)\), so \(M_c\) is symmetric. Its eigenvalues are the positive conjugates of \(c\). The identity follows by summing \((c\eta^j)\bar\eta^j/M\). It also gives a rational right inverse of \(\mathcal T\), hence its full equality space. The fixed trace bounds every feasible covariance.

For a rational symmetric objective \(A\) of rank \(a>0\) and rational error \(\epsilon>0\), put \(f(\Sigma)=\operatorname{tr}(A\Sigma)\). The acquired outputs satisfy
\[
 \begin{array}{c|c|c}
 \text{objective}&\text{additive guarantee}&\text{ordinary output rank}\\ \hline
 \max\operatorname{tr}(A\Sigma),\ A\succeq0&
       f(\widehat\Sigma)\ge\max_{\mathcal N_c}f-\epsilon&
       \max(2,a)\\
 \max\operatorname{tr}(A\Sigma),\ A=A^{\mathsf T}&
       f(\widehat\Sigma)\ge\max_{\mathcal N_c}f-\epsilon&9a\\
 \min\operatorname{tr}(A\Sigma),\ A=A^{\mathsf T}&
       f(\widehat\Sigma)\le\min_{\mathcal N_c}f+\epsilon&9a .
 \end{array}
 \tag{47.160}
\]
All outputs are rational PSD, retain \(v\) and \(c\) exactly, and have classical Las Vegas expected polynomial bit cost in the full input and \(\log(2+1/\epsilon)\). An objective \(A=0\) needs only the two-complex-norm completion. The first row is a sharper PSD-maximization theorem; it is not being asserted for minimization or arbitrary signs.

Here is its operative factor identity. Factor \(A=C_0DC_0^{\mathsf T}\) rationally, with \(D>0\) diagonal. Let \(\mathcal E:K'\otimes_{\mathbb Q}\mathbb R\to\bigoplus_{j=1}^{M/2}\mathbb R^2\) be the real embedding map, choosing one place from each conjugate pair and writing \(c_j=\sigma_j(c)\). In these coordinates let \(C=\mathcal E^{-\mathsf T}C_0\), and let \(C_j\) be its two rows at complex place \(j\). Frobenius duality gives
\[
 \sqrt{\max_{\mathcal N_c}\operatorname{tr}(A\Sigma)}
   =\max_{\substack{H\succeq0\\\operatorname{tr}(D^{-1}H)=1}}
       \sum_j\sqrt{c_j\,\operatorname{tr}(C_j^{\mathsf T}C_jH)}.
 \tag{47.161}
\]
For \(H=ZZ^{\mathsf T}\), choose the place factor
\(B_j=\sqrt{c_j}\,C_jZ/\|C_jZ\|_F\), using any factor of the required norm if the denominator is zero. This produces a real factor of rank at most \(a\) attaining the dual lower bound. Introduce nonnegative variables \(t_j\) with
\(t_j^2\le c_j\operatorname{tr}(C_j^{\mathsf T}C_jH)\); this is a conditioned convex hypograph, not an arbitrary nonconvex maximization. The full proof supplies rational cuts in one ordered real field and explicit near-optimal interior radii.

The remaining issue is exact common-field output. The real-dyadic four-square compiler supplies a rational-field point on each required norm sphere. Simultaneous approximation followed by exact field Householder reflections approaches the target place factors while preserving their field norm identically. Pairing real components gives at most \(\max(2,a)\) ordinary rational factors. The objective error is bounded by
\(\|A\|_{\rm op}\|B-\widetilde B\|_F(\|B\|_F+\|\widetilde B\|_F)\), with the coordinate-map norms included. The proof prices the approximation using logarithmic accuracy and a separated reflection direction; it does not adjoin independently chosen algebraic optimizers.

For signed objectives there is a simpler full-space optimizer. Eliminate the equality in (47.159) over \(\mathbb Q\). Bounds on that rational basis and its left inverse give an outer coordinate ball; rational inversion of \(\Sigma_0\) gives a positive lower eigenvalue bound. If \(\Sigma_*\) is a real maximizer, its mixture with the center obeys
\[
 \Sigma_\tau=(1-\tau)\Sigma_*+\tau\Sigma_0,\qquad
 \lambda_{\min}(\Sigma_\tau)\ge\tau\lambda_{\min}(\Sigma_0),
 \qquad f(\Sigma_\tau)\ge\max f-2B_0\tau,
 \tag{47.162}
\]
where \(B_0> \max_{\mathcal N_c}|f|\) is a written rational bound. Choosing \(\tau\) proportional to \(\min(\epsilon,1)/B_0\) gives every threshold at least \(\epsilon/2\) below the optimum a full relative ball of explicitly bounded logarithmic radius. Rational PSD elimination and the objective give exact separating cuts. The rounded ellipsoid contract of Chapter 46 and its one-sided gray-zone bisection therefore return an exactly feasible rational optimizer to error \(\epsilon\). Applying this to \(-A\) gives minimization, without deciding whether an optimum is exactly zero.

Finally let \(F_A\) be a rational row basis of \(A\), and write \(A=F_A^{\mathsf T}DF_A\) with symmetric \(D\), whose signs are unrestricted. The covariance-column theorem applied to this acquired optimizer \(\widetilde\Sigma\) gives
\[
 \widehat\Sigma F_A^{\mathsf T}=\widetilde\Sigma F_A^{\mathsf T},\qquad
 \operatorname{rank}\widehat\Sigma\le a+8\max(a,1)=9a,\qquad
 \operatorname{tr}(A\widehat\Sigma)=\operatorname{tr}(A\widetilde\Sigma).
 \tag{47.163}
\]
Its exact Schur peel handles singular reading variance. This proves the last two rows of (47.160), including their arithmetic cost.

These constructions concern a full scalar field coordinate. A full rational chart is pulled back at its written height; preservation of a proper ordinary source subspace or an unchanged physical/tag cross block is not automatic. In particular, objective preservation in (47.163) is at the newly acquired optimizer, not generally at the OLD query. A supplied projection objective can guide a replacement, but it supplies no original hit and no guaranteed negative old-query cut. After either quartic plane inverse, the cap-valid separator is evaluated on the unchanged old tag moments. For \(a=O(\log N)\), both rank bounds make the individual plane readouts strictly quasipolynomial; a bank or repeated sequence has its own charged count.

## 19C. Small numerical conjugate labels give small linear fibers

There is a separate complete reader for an acquired linear equation with small positive automorphism labels. Let \(K=\mathbb Q(\zeta_{2N})\), \(N\ge4\) dyadic, and let
\[
 \mathcal L(x)=\sum_{\substack{a\in\mathcal A\\a\text{ positive odd},\,a\le D}}
       c_a\sigma_a(x),\qquad
 \sigma_a(\zeta)=\zeta^a,\quad c_a\in K,\qquad
             \dim_{\mathbb Q}\ker\mathcal L<2D .
 \tag{47.164}
\]
The bound assumes a nonzero row after combining repeated automorphisms and cancelling zero coefficients. Take \(D\) to be the largest remaining positive label; replacing a supplied upper bound by this odd integer can only strengthen the conclusion. If the row is zero, an inconsistent right side rejects and a zero right side gives no dimension reduction. The coefficients in (47.164) can lie in the full field and have arbitrary charged binary height. “Small” refers to the positive odd integer labels \(a\), not to arbitrary cyclic exponents or their discrete logarithms.

We give the mechanism of the bound; the linked proof supplies its complete formal lifting. Over \(K_2=\mathbb Q_2(\zeta_{2N})\), put \(\delta=\sigma_5-1\). It raises uniformizer valuation by at least three. The bounded skew-series ring \(O[[T;\sigma_5,\delta]]\) therefore acts by \(T=\delta\), with reduction \(\mathbb F_2[[T]]\). Normalize the coefficients so that at least one is a dyadic unit. Write each signed positive label as \(a=(-1)^{\epsilon_a}5^{b_a}\) in the two-adic units. For the least dyadic \(J>D/2\), the residues \(b_a\bmod J\) are distinct when \(2D<N\). The parity matrix of \(\binom{b_a}{j}\), \(j<J\), then shows that the combined reduced series has order \(s<J\).

Couple the part without conjugation and the conjugated part into two rows. The reduced two-row determinant is the square of that series, so its order is \(2s\). Exact complete lifting gives a free quotient of rank \(2s\) over \(O\). Horizontal solutions have dimension at most \(2s\) over \(\operatorname{Fix}(\sigma_5)=\mathbb Q_2(i)\). Conjugation descent gives
\[
                  \dim_{\mathbb Q_2}\ker\mathcal L\le2s<2J\le2D.
 \tag{47.165}
\]
For \(N<2D\), the dimension bound is immediate; the remaining endpoint is excluded by the dyadic degree and largest active odd label. Extension of scalars preserves the rank of the global rational matrix, proving (47.164).

The algorithm computes no infinite series. Form the ordinary rational matrix of \(\mathcal L\), solve \(\mathcal L(x)=b\), and intersect with the actual original source by HNF/SNF. Every nonempty attained fiber has ordinary rank at most \(2D-1\). Its exact original minimum and all minimizing ties are read in
\[
                              2^{O(D)}\operatorname{poly}(N,\beta).
 \tag{47.166}
\]
Use the nonzero-aware affine CVP convention of Section 10; a singleton is tested directly. Degree two is a separate bounded-dimensional case. Thus an acquired equation containing an original first has complete first readout at this cost, and \(D=O(\log^2N)\) is a strict quasipolynomial regime. The theorem does not acquire that first-bearing equation, enumerate a binary-large cap, or invert a nonlinear equation from its Jacobian rank.

## 19D. Complete affine balls at every fixed determinant multiple

The small affine lists used above have a further extension. Its radius is measured against the determinant of the actual ideal and its original metric. The constant in that comparison is fixed before the field degree varies.

Let \(K=\mathbb Q(\zeta_{2N})\), with \(N\ge2\) dyadic, and let \(I\ne0\) be a fractional ideal of \(R\). For a written totally positive \(\alpha\in K^+\), put
\[
 q_\alpha(x)=\operatorname{av}_K(\alpha x\bar x),\qquad
 g_\alpha(I)=\operatorname{covol}_{q_\alpha}(I)^{2/N}
          =(NI)^{2/N}\operatorname{GM}(\alpha).
 \tag{47.167}
\]
Thus \(g_\alpha(I)\) is a squared length scale. The absolute norm \(NI\) is a positive rational number for a fractional ideal.

**Fixed-radius theorem.** Fix a positive rational \(C\). For every such \(I,\alpha\), every rational target \(t\in K\), and every supplied cap \(0\le B\le Cg_\alpha(I)\), the complete closed list
\[
 \{x\in I:q_\alpha(x-t)\le B\}
 \quad\text{is obtained in}\quad
 2^{O_C(\log^2(2N))}\operatorname{poly}(\beta)
 \tag{47.168}
\]
expected quantum time with zero error, including ties and certified empty lists, by the filtration argument in Section 19H. Here \(\beta\) includes the ideal, metric, target and cap. The ideal need not be principal, and the weight and target may be uneven across embeddings. A given affine source \(a+I\) is handled by replacing \(t\) with \(t-a\), then restoring the offset.

There is also a homogeneous native-rank-two theorem. Let \(P\) be a projective \(R\)-module of rank two, with any positive invariant metric, and let \(s_1(P)\) be its least squared canonical slope. For every fixed \(C\), the complete ball
\[
                  \{x\in P:q(x)\le C s_1(P)\}
 \tag{47.169}
\]
has the same form of quasipolynomial cost. Zero is included or excluded according to the original task. No free module basis is assumed. A nonempty list of nonzero words gives a global minimum by comparison in the original metric; the theorem does not assert that this list is nonempty.

### Forming a common equation without a supplied word

Choose a finite set \(\mathcal P\) of primes congruent to one modulo four. Use \(s=2^{|\mathcal P|}\) slots with positive odd labels \(u_A=\prod_{p\in A}p\), one for each subset \(A\subseteq\mathcal P\). The slot at \(A\) evaluates at \(\sigma_{u_A}x\). The multiprime construction chooses \(\mathcal P\) so that
\[
 G_{\mathcal P}=\prod_{p\in\mathcal P}p^{\,1/(2p)-1/(6p^2)},
 \qquad C<\frac{\sqrt{\mathrm e}}2G_{\mathcal P}^2 .
 \tag{47.170}
\]
The divergent sum of \((\log p)/p\) in this fixed progression makes such a finite choice possible. For fixed \(C\), the number of slots, the numerical labels and the degree \(k\) below are constants. Label collisions occur only in a fixed finite set of degrees, treated by fixed-dimensional complete lattice listing.

For one slot use the actual integral-valued coefficient module
\[
 M_1=\bigoplus_{j=0}^k I^{-j}Z^j,\qquad
 g(M_1)=
 \left(\prod_{j=0}^k j!\right)^{1/(k+1)}
                \left(\frac{\rho}{g_\alpha(I)}\right)^{k/2}.
 \tag{47.171}
\]
The metric makes the shifted monomials \((Z-t)^j\) orthogonal, with squared lengths \(j!(\rho/\alpha)^j\) at each embedding. The module remains in the original, unshifted coefficient coordinates; the binomial change of basis computes its exact rational Gram. Evaluation at a word in the ball has geometric-mean squared operator norm at most \(\exp(B/\rho)\). This trace estimate uses the original cap, without replacing it by separate large embedding bounds.

Tensor the \(s\) conjugated copies. At each \(p\), pair the slots differing by \(p\), normalize by local generators of their actual ideals, and insert divided Frobenius factors \((X^p-Y)/p\). These have integral values on every original word. The triangular local basis changes are glued by HNF in a finite quotient. This works at every prime above \(p\), including for fractional input ideals; the target is used only in the archimedean metric.

With \(\rho=2B/k\), the strict inequality (47.170) and a sufficiently large fixed \(k\) give
\[
 g(M)\operatorname{GM}_\sigma
       \|\operatorname{ev}_{(\sigma_{u_A}x)_A}\|_\sigma^2<1,
 \qquad \operatorname{rank}_R M=(k+1)^s.
 \tag{47.172}
\]
The complete determinant calculation is the multiprime interpolation theorem. Its first canonical term is acquired using Chapter 31. If evaluation were nonzero on that term, its rank-one quotient would map to a nonzero integral ideal of squared scale at least one, contradicting (47.172). Thus every form in the same term vanishes at every protected tuple. Choose a nonzero form \(F\). A nonzero constant certifies emptiness; otherwise this is a nonconstant equation obtained from the input. At \(B=0\), test \(t\in I\) directly.

### Singular residue reading and the exact original lift

The required local reader is stronger than ordinary nonsingular Hensel lifting. For fixed total degree \(d\), number of slots \(s\), and maximum positive label \(U_*\), it accepts a formally nonconstant mixed-conjugate polynomial, normalized so that some nonconstant coefficient is a dyadic unit. At target precision \(Na\), it returns a residue list containing every exact integral local root, with all false branches charged, in
\[
 2^{O_{d,s,U_*}((a+\log(2Na))\log(2N))}
           \operatorname{poly}(\text{written bits},N,a).
 \tag{47.173}
\]
It imposes no unit-partial condition. It also covers roots known at normalized precision \(dNa+N\). It does not list every root of the congruence at precision \(Na\) itself; those can be exponentially numerous.

Here is a proof of the bound. Write \(\pi=1-\zeta_{2N}\), \(O=\mathbb Z_2[\zeta_{2N}]\), \(v(\pi)=1\), \(v(2)=N\), and \(B_h=O/\pi^hO\).

**Linear congruences at block precision.** For \(1\le h\le N\) and a row \(A=\sum c_u\sigma_u\) with integral coefficients, at least one a unit, each nonempty fiber of \(A\) on \(B_h\) has size at most \(2^{O(U_*\log(2N))}\). Smith normal form computes the fiber and enumerates it with polynomial bit cost per entry. The distinction between a field kernel and a congruence kernel matters here.

For \(N\le2U_*\) count the whole ring. Otherwise put \(m=N/2\), \(\sigma=\sigma_5\), \(\iota=\sigma_{-1}\), and write \(u=(-1)^{\epsilon_u}5^{b_u}\bmod 2N\), \(0\le b_u<m\). Work in the finite free \(O\)-algebra with basis \(1,S,\ldots,S^{m-1}\), \(S^m=1\), \(Sc=\sigma(c)S\). Its action on \(B_h\) sends \(S\) to \(\sigma\). Set \(A_i=\sum_{\epsilon_u=i}c_uS^{b_u}\). If \(Ax=0\), the two equations for \(x,\iota x\) have matrix
\[
 F=\begin{pmatrix} A_0&A_1\\ \iota(A_1)&\iota(A_0)\end{pmatrix},
\]
where \(\iota\) acts on coefficients. Modulo \(\pi\), the algebra is \(\mathbb F_2[T]/(T^m)\), \(T=S-1\). Before truncation the determinant of the reduced matrix is \(f(T)^2\), where \(f=\sum\bar c_u(1+T)^{b_u}\). Let \(J\) be the least power of two greater than \(U_*/2\). The \(b_u\bmod J\) are distinct: their signed labels lie in an interval of diameter less than \(4J\), and \(v_2(5^t-1)=2+v_2(t)\) for \(t>0\). Modulo \(T^J\), \((1+T)^b\) depends only on \(b\bmod J\) and these \(J\) polynomials are linearly independent by their leading degrees. Thus \(\operatorname{ord}_T f<J\). Smith form over \(\mathbb F_2[[T]]\) bounds the dimension of the reduced row cokernel by \(2\operatorname{ord}_T f\), also after truncation. Nakayama's lemma gives at most \(2J\) generators over \(O\) for the original row quotient by the two relations.

Evaluation on \((x,\iota x)\) gives a module map from that quotient to \(B_h\), determined by its values \(y\) on the generators. Expressing their \(S\)-translates in those generators gives a system \(\sigma y=D y\). In a \(k\)-coordinate system of this kind, divide all solutions by the largest common power of \(\pi\), reducing the precision and multiplying \(D\) by a unit. If there is a nonzero solution, one reduced solution is primitive. Use it as the first basis vector. Its equation makes the first column of the transformed matrix the first unit vector. Each fiber over the last \(k-1\) coordinates then has size at most \(\max_{j\le h}|B_j^\sigma|\), by subtraction. Induct on \(k\). Each \(B_j\) is an equivariant quotient of \(O/2O\). For an endomorphism of a finite abelian group the kernel and cokernel have the same size, and the cokernel of \(\sigma-1\) surjects onto that for the quotient. Modulo \(2\), \(\sigma\) permutes the power basis by multiplication by \(5\) on the exponents modulo \(N\). Each nontrivial additive order has at most two cycles, since \(5\) has order \(2^{s-2}\bmod 2^s\) for \(s\ge2\). There are at most \(2\log_2 N\) cycles altogether. With \(k\le2J\), this proves the stated kernel bound.

**From a polynomial to linear congruences.** Let \(H=Na\) and write \(s_u=\sigma_u\). For the proof, expand the normalized polynomial at a protected root \(y\):
\[
 F((s_u y)_u+Z)=\sum_\gamma A_\gamma Z^\gamma .
\]
Integral translation in either direction preserves the ideal generated by the nonconstant coefficients. Thus some \(A_\gamma\) of positive degree is a unit. Guess the minimum valuation \(v_i\) in each positive degree \(i\le d\), rounding values greater than \(dH+N\) to infinity. There are at most \((dH+N+2)^d\) guesses. Fix a guess with a zero. At prefix depth \(j\), let \(m(j)=\min_i(v_i+ij)\). Include \(0,H\) with the intersection depths of the finite lines. Put \(L=\binom{s+d}{d}\), \(K=(L+3)d\). Within distance \(2K\) of a breakpoint take both one-digit extensions. Else advance by \(b\), the minimum of \(\lfloor N/K\rfloor\), \(\lfloor\operatorname{dist}(j,\text{breakpoints})/K\rfloor\), and \(H-j\). For bounded \(N<2K\) ordinary enumeration already suffices. On a longer step, the minimizing degree \(q\) is unique and the others exceed it in valuation by at least \(Kb\). There are \(O_{s,d}(a+\log(2H))\) steps: at most \(O_K(a)\) have size \(\lfloor N/K\rfloor\), and on each side of the midpoint between consecutive breakpoints the remaining distances change geometrically until they are bounded.

At prefix \(r\bmod\pi^j\) compute
\[
 Q_r(Z)=\pi^{-m(j)}F\big((s_u r+(s_u\pi)^j Z_u)_u\big).
\]
Reject nonintegral coefficients. At a correct prefix \(y=r+\pi^j z\), the corresponding \(Q_y\) has a unit coefficient in degree \(q\), while every other degree, including the constant, vanishes modulo \(\pi^{Kb}\). The same assertion holds for an input root known to precision \(dH+N\), since \(m(j)\le dj\). Also \(Q_r(Z)=Q_y(Z-(s_u z)_u)\).

Order the valuations of the nonzero degree-\(q\) coefficients of \(Q_y\). Keep the segment from zero up to its first gap of size at least \(db\), or all the coefficients when there is no gap. Its valuations are at most \(Ldb\). Among the retained terms choose an exponent vector \(\gamma\) with the largest total number of binary ones. Remove one set bit \(2^e\) to obtain \(\alpha\). In the Hasse derivative \(D^{[\alpha]}\) a term \(Z^\lambda\) contributes the factor \(\binom{\lambda}{\alpha}\), which is odd precisely when each bit of \(\alpha\) occurs at the same coordinate of \(\lambda\). Every retained term with odd factor therefore leaves just one bit of weight \(2^e\), so it gives a pure power \(Z_u^{2^e}\). The chosen term survives. Even factors gain valuation at least \(N\). Excluded terms and other degrees have valuation at least \(db\) above the valuation of the chosen term. After removing the common nonconstant power of \(\pi\), the derivative of \(Q_y\) is a sum of pure powers with a unit coefficient modulo \(\pi^{2^e b}\). Translation commutes with Hasse differentiation. Since \(2^e b\le N\), the quotient has characteristic two, and translation gives an affine sum of the same powers for \(Q_r\).

The algorithm tries every permitted \(e,\alpha\), normalizes the computed derivative, and checks the affine pure-power condition and its unit coefficient. Solve its linear congruence for \(w=z^{2^e}\) using the preceding lemma. In \(B_{2^e b}=\mathbb F_2[\pi]/(\pi^{2^e b})\), a power \(z^{2^e}\) has digits only at multiples of \(2^e\), determining \(z\bmod\pi^b\) uniquely. Keep every such extension. A correct extension occurs in at least one trial, and the linear bound limits the cost of false trials as well. Multiplying the per-step bound over the common schedule and summing over all guesses proves (47.173). For fixed \(s,d,U_*\), powers of the uniformizer through \(dH+O(N)\), their conjugates and all the Smith systems have polynomial bit length in the input, \(N\) and \(a\).

Choose an element \(c\) of an ordinary basis of \(I\) with least dyadic valuation. Then \(IO=cO\) and \(cR\subset I\). Substitute \(X_A=\sigma_{u_A}(c)Y_A\) into \(F\), clear denominators, and divide its common nonconstant dyadic content. A nonintegral remaining constant excludes every integral local root. Otherwise any remaining odd denominators can be cleared by a dyadic unit. Formal nonconstancy is preserved.

Choose \(a\ge1\), depending only on \(C\), with \(4^a>9C\). The singular reader lists the necessary residues of \(x/c\) modulo \(2^aO\). Multiplication by \(c\) induces an isomorphism modulo \(2^a\): the finite quotient \(I/cR\) has odd order. Thus each returned representative \(y\in R\) gives an actual attained coset
\[
 cy+2^aI,\qquad
 g_\alpha(2^aI)=4^a g_\alpha(I),\qquad
 \frac{B}{g_\alpha(2^aI)}<\frac19.
 \tag{47.174}
\]
Keep the original weight, and change the target to \(t-cy\). Degree-one Gaussian interpolation on \(2^aI\), with \(\rho=2B\), has
\[
 g(M_{\mathrm{lin}})
    \operatorname{GM}_\sigma\|\operatorname{ev}\|_\sigma^2
       \le \sqrt{\frac{2\mathrm e B}{g_\alpha(2^aI)}}<1.
 \tag{47.175}
\]
Its acquired first term therefore gives a nonzero linear polynomial vanishing at every true point of this coset. A constant rejects the coset; a nonconstant polynomial gives one field candidate. Test it in the actual coset, the original ideal and the closed original ball. This includes every tie and rejects every false leaf. No score bound on \(x/c\), supplied label or generator of the global ideal is needed.

### The two projective charts and higher-rank scope

For rank two the preceding multiprime construction instead uses multihomogeneous forms with the complex Bombieri metric. Choosing \(G_{\mathcal P}>C/\sqrt{\mathrm e}\) and a sufficiently large fixed degree makes the first canonical term vanish on every saturated line \(S\subset P\) with \(g(S)\le Cg(P)\). The evaluation ideal includes the point's actual algebraic content, so nonfree modules are included.

Choose two global elements whose reductions form a basis of \(P/\pi P\); they form a basis of \(PO\). Use their conjugates at the other slots. In each of the two charts set one coordinate to one in every slot. Dehomogenization on a fixed multidegree is injective, and every primitive local vector has a unit coordinate in one chart. The same singular reader therefore covers all matching line residues.

For \(2^a>C\), a returned chart residue defines a free line in \(P/2^aP\). Its inverse image \(P_v\) satisfies
\[
 [P:P_v]=2^{aN},\qquad g(P_v)=2^a g(P).
 \tag{47.176}
\]
A matching saturated line stays in \(P_v\) in full and has scale strictly below \(g(P_v)\). The first canonical term is therefore a line of no greater scale. It is the matching line: two distinct contained lines of these scales would have product below \(g(P_v)^2\), contrary to exterior volume and integral index. Saturate in \(P\), check the original scale, and remove duplicates.

Every nonzero word through \(Cs_1(P)\) spans such a line, with \(s_1(P)\le g(S)\le q(x)\). Apply the unary theorem on each retained line at the original cap. All projective false branches and all subsequent affine lists have the same fixed-\(C\) quasipolynomial budget.

A supplied saturated unary flag gives the complete affine ball through \(C\) times its least quotient scale, by descending its actual orthogonal quotients and subtracting the exact perpendicular cost at each lift. In rank three, a supplied nonzero incumbent \(w\) with \(B=q(w)\le Cs_1(L)\), \(C\ge1\), also suffices. For \(S=L\cap Kw\) and \(T=L/S\), determinant multiplicativity gives
\[
 s_1(T)\ge s_1(L)/C,\qquad
 B\le C^2s_1(T),\qquad B\le Cg(S).
 \tag{47.177}
\]
Use the binary theorem on \(T\), then the affine unary theorem on each original residual fiber. These are conditional flag or incumbent extensions; no general higher-rank low-scale flag or incumbent is acquired here.

### Parameters, confidence and the actual limitation

All constants can be selected by finite certified tests. For example take successive primes \(p\equiv1\bmod4\) until \(G_{\mathcal P}>2(1+C)\), then increase \(k\) until the Gaussian and projective determinant tests both pass. Their relevant limiting roots are
\[
 \frac{\sqrt{6C}\,\mathrm e^{-3/4}}{G_{\mathcal P}}<1,
 \qquad
 \frac{C}{\sqrt{\mathrm e}\,G_{\mathcal P}}<1.
 \tag{47.178}
\]
The factor \(6C\) uses the rational upper bound \(\mathrm e<3\). Clearing rational exponents makes the finite tests exact. The full tensor rank, numerical labels and derivative trials are charged, even when the returned form happens to be sparse.

At fixed \(C\), (47.173) supplies a quasipolynomial ceiling on leaves and failed nodes. Each physical lift uses a fixed-rank canonical call, and each unary leaf supplies at most one point. The two charts and any fixed-depth flag multiply only fixed-\(C\) quasipolynomial bounds. Certified filtration output or recognized failure permits bounded retries and amplification over that entire work ceiling. Rational outer approximations with fixed slack suffice in formation, followed by exact comparisons at the original cap. All written heights enter polynomially, including arbitrary fractional ideals and large target denominators.

These are asymptotic algorithms, with no practical efficiency claim. The displayed conservative common schedule is already enormous: for \(C\ge1\), it requires at least nine primes, hence at least \(512\) slots and auxiliary rank at least \(2^{512}\). Indeed \(G_{\mathcal P}\le5^{|\mathcal P|/10}\), while eight primes give at most \(5^{4/5}<4\). This concerns that schedule only; earlier small-radius constructions are much smaller.

More generally, writing the tensor already costs at least \(2^{2^{|\mathcal P|}}\). A strict quasipolynomial budget for this explicit representation allows only \(O(\log\log N)\) primes. Its displayed sufficient threshold therefore does not reach \(C\) of order \(N\). This is a limit of the construction and its representation, not a lower bound for other algorithms.

The theorem gives a complete original terminal whenever the relevant normalized radius is bounded by a fixed constant. It does not bound the normalized minimum of every unary ideal, force a moment query onto such a radius, or make an arbitrary replacement cut negative at the old query. Those distinctions remain necessary in the workflow below.


## 19E. A quantitative growing radius and all-input unary approximation

The fixed-\(C\) conclusion has a quantitative extension on every unary ideal, using a different coefficient bank. Fix a rational \(\varepsilon>0\), retain the original \(I,\alpha\) and squared scale \(g=g_\alpha(I)\) from Section 19D, and let \(v\in K\) be a written rational target. There is a computable nondecreasing rational cutoff with
\[
 R_\varepsilon(N)=\Theta_\varepsilon\!\left(
       \sqrt{\log\log N}\,(\log\log\log N)^2\right),
 \qquad
 \mathcal T_\varepsilon(N,\beta)
   =2^{O_\varepsilon((\log(2N))^{2+\varepsilon})}\operatorname{poly}(\beta),
 \tag{47.179}
\]
such that the complete closed affine ball through \(R_\varepsilon(N)g\) is obtained in time \(\mathcal T_\varepsilon\). The asymptotic radius describes large \(N\); the following finite definition governs every algorithmic test. The exponent on the separate original height \(\beta\) is absolute. This is not a strict \(2^{O(\log^2N)}\) clock.

For an integer \(1\le D<2N\), give \(X_u\) weight \(u\) for positive odd \(u\le D\), and use
\[
 \mathcal A_D=\{\gamma\in\mathbb Z_{\ge0}^{\{u\ {\rm odd}\le D\}}:
                 \textstyle\sum_u u\gamma_u\le D\},
 \qquad \nu=|\mathcal A_D|.
 \tag{47.180}
\]
The shared odd-Witt construction acquires an actual projective coefficient module on precisely this bank and a rational Gaussian metric. Set \(A=\nu^{-1}\sum_{\gamma\in\mathcal A_D}|\gamma|\), \(t=D/(D+A)\), \(S_D(t)=\sum_{u\ {\rm odd}\le D}t^u\), \(P_0=\prod_{\gamma,u}u^{\gamma_u}\), and \(J_0=\prod_{\gamma,u}\gamma_u!\). Its exact rational cutoff is
\[
 H_0=(P_0^2t^{D\nu}/J_0)^{1/(\nu A)},\qquad
 h_0=\max\{2^j:j\in\mathbb Z,\ 2^j\le H_0\},\qquad
 c_D=\frac{A h_0}{4S_D(t)}.
 \tag{47.181}
\]
Positive rational power comparisons compute \(h_0\) and \(c_D\) in time polynomial in \(\nu,D\). The predecessor proves \(c_D=\Theta(D^{1/4}(\log D)^2)\), and \(\nu\le e^{3m}\) when \(D=m^2\). At \(0<B\le c_Dg\), its squared determinant scale times the geometric mean of every protected squared evaluation norm is at most \((\mathrm e/4)^A<1\). Thus one acquired first-term equation vanishes throughout the original ball, with fixed strict slack. The target and uneven weight remain in the original Gaussian metric; no finite-shell value module is assumed.

Here is the finite schedule. Put \(L=\lceil\log_2(2N)\rceil\), \(\ell=\lfloor\log_2L\rfloor\), and \(\varepsilon_0=\min(\varepsilon,1)\). Define
\[
 m=\max(1,\lfloor\varepsilon_0\ell/60\rfloor),\qquad
 R_\varepsilon(N)=
 \max\bigl(1,\{c_{j^2}:1\le j\le m,\ j^2<2N\}\bigr).
 \tag{47.182}
\]
Every entry is a deterministic rational number. The candidate sets are nested as \(N\) grows, so the cutoff is nondecreasing. A maximum equal to one uses Section 19D's fixed-radius-one theorem; otherwise use a degree attaining the maximum. The asymptotic order in (47.179) follows from the stated \(c_D\) estimate and \(m=\Theta_\varepsilon(\log L)\).

The growing bank must also be charged in the reader. It is downward closed, so translations, scalings and Hasse derivatives preserve its support. The successful Hasse index in Section 19D is obtained by removing one binary bit from an existing exponent and remains in this bank. The coefficient-band count is therefore \(\nu\), not the size of a dense total-degree simplex. With \(a=O(\log(2D))\), the uniform logarithmic costs are
\[
 \log\mathcal T_{\rm formation}
    =O((\nu+1)^4L^2+(\nu+1)^8),\qquad
 \log\mathcal T_{\rm residue}
    =O((\nu+3)(D+1)^4L^2),
 \tag{47.183}
\]
apart from polynomial written-height factors. The residue bound counts all degree-valuation profiles, derivative trials and false branches. Reusing the original equation at each prefix keeps the exponent on \(\beta\) fixed. Since \(\nu\le e^{3m}=O(L^{\varepsilon_0/10})\) and \(D\le m^2\), both costs fit (47.179); the growing native coefficient rank has not been treated as constant.

Choose the actual local generator \(c\in I\) as in Section 19D, substitute \(x=cy\), and normalize the nonconstant dyadic content. The bank is unchanged. Taking the least \(a\ge1\) with \(4^a>8c_D\), the singular reader covers all protected residues of \(y\) modulo \(2^a\). Each gives the attained coset \(cy_0+2^aI\), whose original residual cap is below one eighth of its squared determinant scale. The complete small-radius reader and exact original filters recover all points, including ties. Empty and false cosets are charged; no original score bound or occupied label is supplied.

For a possibly irrational endpoint, acquire a common denominator \(D_0\) for the entire affine quadratic \(q_\alpha(x-v)\) on an actual ordinary basis of \(I\), including its constant. Use
\[
 B_0=\frac{\lfloor D_0R_\varepsilon(N)g\rfloor}{D_0}.
 \tag{47.184}
\]
Because \(g^N\) is rational, exact power comparisons compute this floor with polynomial written-bit cost. Every actual energy lies on that grid, so the closed list is unchanged. A negative cap is empty, and a zero cap is the exact membership test \(v\in I\).

There is a separate consequence on **every** unary input, including an empty cutoff ball. Write \(\lambda_1=\min_{0\ne x\in I}\sqrt{q_\alpha(x)}\) and \(d(v,I)=\min_{x\in I}\sqrt{q_\alpha(x-v)}\). The primary independent-vector and approximate-CVP algorithms have the length constants
\[
 \Phi_N=\frac{(\sqrt N+7)^2}{2\pi},\qquad
 \Psi_N=\sqrt{\tfrac14+\Phi_N^2}.
 \tag{47.185}
\]
A marked unary lattice is canonically semistable: uniqueness makes each canonical term invariant under multiplication by \(\zeta_{2N}\), whereas a nonzero proper term would span a nonzero proper \(K\)-subspace of \(K\). Consequently all its successive normalized determinants equal \(\sqrt g\). The primary algorithms therefore return a nonzero original \(y_{\rm S}\) of length at most \(\Phi_N\sqrt g\), or an original \(y_{\rm C}\) at distance at most \(\Psi_N\sqrt g\) from any rational target. Their fixed-native-rank-two, correct-or-reported-failure clocks are \(2^{O(\log^2(2N))}\operatorname{poly}(\beta)\).

For SVP, list the homogeneous cutoff ball and discard zero. If any word remains, its least-energy words are all global firsts. If the complete list contains only zero, then \(\lambda_1>\sqrt{R_\varepsilon(N)g}\); return \(y_{\rm S}\). For CVP, first return \(v\) if \(v\in I\). Otherwise a nonempty cutoff list contains every global closest point; minimize its original distance. On an empty complete list, \(d(v,I)>\sqrt{R_\varepsilon(N)g}\); return \(y_{\rm C}\). These two algorithms have length factors
\[
 \max\!\left(1,\frac{\Phi_N}{\sqrt{R_\varepsilon(N)}}\right)
 \quad\hbox{and}\quad
 \max\!\left(1,\frac{\Psi_N}{\sqrt{R_\varepsilon(N)}}\right),
 \tag{47.186}
\]
respectively, in the same time (47.179). Zero is allowed in CVP; only SVP excludes it. If a displayed quotient is below one, the corresponding empty branch is impossible on success. For large \(N\), both factors are \(O_\varepsilon(N/((\log\log N)^{1/4}\log\log\log N))=o(N)\). Squared-energy factors are the squares of (47.186).

For written \(0<\eta<1\) and overall confidence \(1-\eta\), allocate at most \(\eta/2\) to list completeness, over its explicit finite work bound, and at most \(\eta/2\) to the fallback's bounded repetitions. Exhausting a reported-failure budget remains failure, not an empty-ball certificate. Exact filtering certifies membership and energy but cannot certify that an apparently empty list omitted nothing. The exact branches and approximation bounds have the declared joint confidence; amplification costs polynomially in \(\log(1/\eta)\).

The approximation statement is unconditional on unary ideal shape, original weight and rational target. Exact recovery remains the nonempty cutoff branch; the fallback is not an exact-minimum claim. No higher-native-rank extension, practical moderate-degree performance or unrestricted exact SVP/CVP theorem follows from this composition.


## 19F. A uniform growing homogeneous ball in rank two

The fixed-multiple binary theorem also has a uniform growing version. Its cutoff comes from a finite parameter menu, rather than the sharper weighted unary estimate in Section 19E. There is a computable nondecreasing integer \(C_2(N)\to\infty\) such that every marked projective module \(P\) of native rank two, with its original positive invariant metric, has the complete homogeneous list
\[
 \{w\in P:q(w)\le B\},\quad 0\le B\le C_2(N)s_1(P),
 \qquad
 2^{O(L^2\log(2+L))}\operatorname{poly}(\beta),
 \quad L=\lceil\log_2(2N)\rceil .
 \tag{47.187}
\]
Here \(s_1(P)\) is the first squared canonical slope. The clock is bounded-error quantum time, includes every false candidate and boundary tie, and has an absolute exponent on the original height \(\beta\). The same cutoff is available for affine unary lists. No global free basis of \(P\) is needed.

### One menu pays for both the line equation and its unary reader

Take \(T\ge1\) largest with \(2^{T^4}\le2+L\), or one if necessary. For integers \(1\le C,k\le T\), try prefixes \(\mathcal P\) of the primes congruent to one modulo four, beginning at five. With \(U_*=\prod_{p\in\mathcal P}p\), require
\[
 \begin{gathered}
 U_*\le T,\quad U_*<2N,\quad
 s=2^{|\mathcal P|},\quad m=(k+1)^s,\quad d=sk,\\
 A_*=\left(\binom{s+d}{d}+3\right)d,\qquad
 m,d,A_*\le T,\qquad N\ge2A_* .
 \end{gathered}
 \tag{47.188}
\]
Put \(A_{p,k}=(k+1)^{-2}\sum_{i,j=0}^k\min(\lfloor i/p\rfloor,k-j)\), \(J_k=(\prod_{i=0}^k\binom{k}{i})^{1/(k+1)}\), and use \(G_{\mathcal P}\) from (47.170). Require
\[
 \begin{gathered}
 G_{\mathcal P}>2(1+C),\\
 \left(\prod_{j=0}^k j!\right)^{1/(k+1)}
       (6C/k)^{k/2}\prod_p p^{-A_{p,k}}<1,\qquad
 C^kJ_k^{-1}\prod_p p^{-A_{p,k}}<1 .
 \end{gathered}
 \tag{47.189}
\]
The two last inequalities are respectively the unary Gaussian and binary projective tests. They must hold at the SAME \(C\). Also require \(a\le T\), where \(a\ge1\) is least with \(2^a>2(1+C)\) and \(4^a>8C\). Rational powers decide all tests exactly; counts exceeding \(T\) can be stopped, while factorial tests have polynomial written bit length in \(T\).

Choose the largest passing \(C\), with the established fixed-multiple-one algorithms as fallback. Once parameters pass they remain available at larger \(N\). For each fixed integer \(C\), a finite prime prefix and sufficiently large \(k\) pass (47.189), by the strict limiting inequalities (47.178). Thus this finite menu defines an unbounded \(C_2(N)\). It need not become appreciable at practical degrees.

### Full-source acquisition preserves the content ideal

For slots \(u_A=\prod_{p\in A}p\), let \(V\) consist of forms homogeneous of degree \(k\) in each conjugate pair of coordinates on \(KP\simeq K^2\). Its native dimension is \(m\) and its total physical degree is \(d\). Acquire the FULL actual value lattice
\[
 \Lambda_P=\{F\in V:
     F((\sigma_{u_A}w)_A)\in R\text{ for all }w\in P\}.
 \tag{47.190}
\]
In an ordinary basis \(b_1,\ldots,b_{2N}\) of \(P\), it is enough to impose the integral power-basis output conditions on \(w=\sum z_jb_j\), where \(z_j\ge0\) and \(\sum z_j\le d\). Forward differences and the multivariate binomial expansion prove sufficiency at every integer tuple, including negative coordinates. There are at most \((2N+d+1)^d\) such nodes.

Artin independence makes the \(2s\) conjugate coordinate forms independent after scalar extension, separately on the two tracks. Substitution is therefore injective on \(V\), so the evaluation matrix has full ordinary rank \(Nm\). Rational HNF acquires a full lattice; coefficient multiplication by \(R\) preserves it, giving an actual projective \(R\)-module of rank \(m\).

The enlargement to all integer-valued forms needs one extra argument. For \(0\ne w\in P\), let \(\mathfrak a=P^\vee(w)\subset R\) be its content ideal. Every acquired form satisfies
\[
 F((\sigma_{u_A}w)_A)\in\prod_A\sigma_{u_A}(\mathfrak a)^k.
 \tag{47.191}
\]
To prove this, fix a rational prime \(p\), and choose \(\lambda\in K^\times\) with \(v_{\mathfrak q}(\lambda)=-v_{\mathfrak q}(\mathfrak a)\) simultaneously at all \(\mathfrak q\mid p\), by ideal CRT after clearing a denominator. Then \(\lambda w\) is in the completed module at every such place. Global \(P\) is dense in their product; continuity and closedness of integral outputs extend (47.190) to \(\lambda w\). Multihomogeneity gives
\(F((\sigma_{u_A}(\lambda w))_A)=\prod_A\sigma_{u_A}(\lambda)^k F((\sigma_{u_A}w)_A)\).
Taking valuations proves (47.191) at all places over \(p\), and varying \(p\) proves it globally. Simultaneous scaling is essential because conjugations permute those places. This is a proof of integral evaluation, not an algorithm requiring a content generator of an unknown word.

Use the same tensor Bombieri metric as Section 19D. The earlier multiprime coefficient module lies inside \(\Lambda_P\), so its determinant bound is still an upper bound. For \(S=P\cap Kw=\mathfrak a^{-1}w\), content-normalized evaluation gives
\[
 \frac{g(\Lambda_P)\operatorname{GM}\|\operatorname{ev}_w\|^2}
      {\bigl(\operatorname{N}(\prod_A\sigma_{u_A}(\mathfrak a)^k)\bigr)^{2/N}}
 \le
 \left(\frac{(g(S)/g(P))^k}{J_k}\right)^s
                     \prod_p p^{-sA_{p,k}} .
 \tag{47.192}
\]
The symbol \(N\mathfrak b\) in the denominator denotes the absolute ideal norm, as in (47.167). Thus (47.189) makes the first canonical term vanish on every saturated line with \(g(S)\le Cg(P)\). A nonzero equation is acquired from the input. The Bombieri Gram is computed rationally from symmetric powers of the inverse original Hermitian matrix and normalized trace; no algebraic orthonormal chart is acquired.

### Complete projective lifts, original words and a fixed height exponent

Choose two global elements giving an \(O\)-basis of \(PO\), by reduction modulo \(\pi\), and use their conjugates at the slots. Setting one coordinate to one in every pair gives two injective dehomogenizations on the fixed multidegree. Nonzero constants reject a chart. Otherwise the normalized singular reader covers every integral ratio of a protected line through precision \(Na\), including singular roots.

Each returned ratio defines the actual free line in \(P/2^aP\), with preimage \(P_v\) as in (47.176). Since \(2^a>C\), its first canonical term recovers the matching line by the same exterior-volume argument. Saturate in the ORIGINAL \(P\), verify the scale, and deduplicate. Every nonzero word through the requested cap has
\[
          s_1(P)\le g(S)\le q(w)\le B\le C s_1(P),
                   \qquad B\le Cg(S).
 \tag{47.193}
\]
The last inequality holds for every retained line, including extra candidates. The unary half of the shared menu therefore lists its entire original ball at the same cap. Test original membership and energy, then add zero once. No supplied line, short word or finite-shell value module is used.

Newton formation and its output length cost \(2^{O(TL)}\operatorname{poly}(\beta)\): all monomials have degree at most \(d\), and HNF and rational Gram arithmetic have fixed polynomial dependence on written dimensions and heights. The two larger costs satisfy
\[
 \log T_{\rm filtration}=O((m^2L+m^4)^2)=O(T^4L^2),
 \qquad
 \log T_{\rm residue}=O(T^4L^2).
 \tag{47.194}
\]
For the latter, the capped degree-valuation profiles number at most \((dNa+N+2)^d\); each schedule has \(O(T^3L)\) starts and branching at most \(2^{O(TL)}\). Every failed derivative and affine solve is counted. Reusing the original equation at each prefix keeps the original-height exponent fixed. The two projective charts, their fixed-native-rank filtrations and the subsequent unary trees are a fixed number of algorithmic layers; their output heights and all false lines compose by fixed powers. With \(T^4=O(\log(2+L))\), this proves (47.187).

Compute \(s_1(P)\) by the original canonical filtration. If its first term has native rank \(r_1\), then \(s_1(P)^{Nr_1}\) is a rational Gram determinant. Clearing an original grade denominator \(D_0\) and using \(\lfloor D_0C_2(N)s_1(P)\rfloor/D_0\) realizes the exact endpoint, including all ties, by rational power comparisons. The zero cap returns only zero. Allocate completeness confidence over the known total number of quantum calls, with bounded retries; positive membership checks do not certify that an empty list omitted nothing.

Finally primary B(b) returns a nonzero vector of length at most \(\Phi_{2N}\sqrt{s_1(P)}\). This uses the first canonical slope and does not require \(P\) to be semistable. If the complete cutoff list contains a nonzero word, the least original grade is exact. Otherwise its nonzero minimum length exceeds \(\sqrt{C_2(N)s_1(P)}\), so the fallback gives the all-input LENGTH factor
\[
                   \max\!\left(1,\frac{\Phi_{2N}}{\sqrt{C_2(N)}}\right)
                           =o(N)
 \tag{47.195}
\]
at the same clock, with its own bounded reported-failure budget. The empty-list inference is conditional on the charged completeness event.

This is a homogeneous rank-two theorem and approximation corollary. An arbitrary affine rank-two target is not covered: its translate does not preserve the content-normalized line condition. No practical efficiency, unrestricted exact minimum, or higher-native-rank guarantee follows. The full proof is [Uniform growing homogeneous balls in native rank two](../research-audits/global-unconditional-audit-2026-12-06/UNIFORM_GROWING_RANK_TWO_BALLS_AND_MULTIHOMOGENEOUS_VALUE_LATTICES.md). Its full-source content lemma and uniform Newton acquisition extend the peer's finite-menu unary theorem; the fixed-multiple projective construction and original line recovery are those of Section 19D.



## 19G. Mixed bracket curves and complete affine section balls

There is also an unconditional improvement at fixed radius in every fixed native rank. Let \(K=\mathbb Q(\zeta_{2N})\), with \(N\) dyadic, and let \(P\) be a marked, possibly nonfree, \(R=O_K\)-lattice of native rank \(r\), in its original rational positive invariant metric. Write \(g(P)=\operatorname{covol}(P)^{2/(Nr)}\) and let \(s_1(P)\) be its least squared canonical slope. A \(K\)-line \(\ell\) has height \(g(P\cap\ell)\), using its saturated original lattice. For every fixed rational \(c>0\) in the indicated range, the complete closed homogeneous ball satisfies
\[
 \{x\in P:q(x)\le B\}\quad\text{is computable whenever}\quad
 \begin{cases}
 B\le c\,s_1(P),\quad c<\exp(5/6),&r=3,\\
 B\le c\,s_1(P),\quad c<\exp(3/4),&r\text{ any fixed rank}.
 \end{cases}
 \tag{47.196}
\]
The cost is bounded-error quantum \(2^{O_{r,c}(\log^2(2N))}\operatorname{poly}(\beta)\), with an absolute exponent on the original written height \(\beta\). No seed, curve, incumbent or unary flag is supplied. Section 19D already admits every fixed multiple of \(g(P)\) in rank one and every fixed multiple of \(s_1(P)\) in rank two. The present argument supplies the higher-rank constants in (47.196).

The new ingredient first solves a different, supplied-curve problem. If a geometrically integral curve \(Y\subset\mathbb P(KP)\) spans the ambient space, then for every fixed \(C>0\) all its \(K\)-lines of height at most \(B\le Cg(P)\) can be listed in \(2^{O_{r,C,\deg Y}(\log^2(2N))}\operatorname{poly}(\beta)\). Its equations and the original Gram may have arbitrary binary height; its degree is fixed. On those lines the complete physical ball through \(B\le C s_1(P)\) follows from the unary lists. The distinction between the determinant bound for lines and the least-slope bound for words is essential.

To construct the binary form used in the proof, choose fixed primes \(p\equiv1\bmod4\). Index \(s=2^{|\mathcal P|}\) slots by their subsets, with conjugate label \(u_A=\prod_{p\in A}p\). In each slot use binary forms of degree \(k\), so the rational coefficient space has dimension \(m=(k+1)^s\). At a chosen \(p\), pair each slot \(A\) omitting \(p\) with \(A\cup\{p\}\). Call their variable pairs \((X,Y)\) and \((U,V)\). On the conjugates of any integral input pair, \(U\equiv X^p\) and \(V\equiv Y^p\bmod pR\), since \(\sigma_p\) acts by Frobenius modulo \(p\). Thus \(D=(X^p V-Y^p U)/p\) takes integral values at every prime over \(p\).

Replace each two-slot monomial \(X^iY^{k-i}U^jV^{k-j}\) by
\[
 X^{i-pv}Y^{k-i}U^jV^{k-j-v}D^v,\qquad
 v=\min(\lfloor i/p\rfloor,k-j).
\]
Its leading term in \(X\) is the original monomial divided by \(p^v\). This is a triangular change of basis. Tensor it over the \(s/2\) disjoint pairs. The average of \(v\) on one pair is \(A_{p,k}\) below, so the squared covolume to the power \(1/m\) is multiplied by \(p^{-sA_{p,k}}\). Impose each of these finitely many local lattices at its prime and the ordinary integral monomial lattice elsewhere. Their intersection is acquired by clearing denominators and solving the resulting integer congruences. Its forms are integral-valued on every original conjugate tuple.

In the binary Bombieri norm the squared norm of the \(i\)-th monomial is \(1/\binom{k}{i}\). Hence the initial squared determinant scale is \(J_k^{-s}\). Minkowski's theorem gives a nonzero vector of squared length at most \(m\) times the final scale (use a cube inside the Euclidean ball). Exact shortest-vector search in this fixed rational coefficient lattice therefore supplies a form \(E\) with
\[
 \|E\|^2\le (k+1)^sJ_k^{-s}\prod_{p\in\mathcal P}p^{-sA_{p,k}},\qquad
 J_k=\left(\prod_{i=0}^k\binom{k}{i}\right)^{1/(k+1)},\quad
 A_{p,k}=\frac{\sum_{i,j=0}^k\min(\lfloor i/p\rfloor,k-j)}{(k+1)^2}.
 \tag{47.197}
\]
One rational form works at every embedding. Stirling's formula gives \(\lim k^{-1}\log J_k=\int_0^1[-x\log x-(1-x)\log(1-x)]\,dx=1/2\). Similarly \(A_{p,k}/k\) tends to \(\int_0^1\int_0^1\min(x/p,1-y)\,dy\,dx=1/(2p)-1/(6p^2)\). Thus \(\prod_p p^{A_{p,k}/k}\to G_{\mathcal P}\) from (47.170), which can exceed any fixed constant.

Put \(Z=\prod_A\sigma_A Y\). In multidegree \(j\) per slot, acquire the full module \(\mathcal I_j\) of forms integral-valued on \((\sigma_A w)_A\) for every \(w\in P\), and then its image \(M_j\) on \(Z\), with the quotient Bombieri metric. This is an actual whole-source module. Independence of the distinct field automorphisms makes the ambient slot-coordinate linear forms independent over \(K\); a Newton simplex through ordinary degree \(sj\) on an actual integral basis of \(P\) acquires the evaluation span and its dual by HNF. At most \(\binom{rN+sj}{sj}\) nodes are needed. Taking the image modulo the vanishing ideal and projecting its rational Gram are fixed-degree linear algebra. In particular \(\operatorname{rank}_R M_j\le b_j^s\), where \(b_j=\binom{r-1+j}{r-1}\).

The evaluation ideal is also retained. For \(w\ne0\), let \(\mathfrak a=P^\vee(w)\) be its algebraic content. At any finite place, choose a scalar in \(\mathfrak a^{-1}\) attaining the minimal valuation simultaneously at all inverse-image places under the chosen conjugates. CRT supplies this local normalization, and the rescaled word lies in \(P\). Undoing the separate homogeneities proves that every evaluation from \(\mathcal I_j\) belongs to \(\prod_A(\sigma_A\mathfrak a)^j\). Restriction to \(Z\) preserves this conclusion; no coefficient module of an unknown finite shell is used.

Use \(r+2\) independently varying points of \(Y\), with \(r-2\) common anchors \(T\), and put \(F=[T,1,2][T,3,4]\), \(G=[T,1,3][T,2,4]\). Their degrees \(b(i)\) in a point are two on anchors and one on the remaining four, with \(\sum_i b(i)=2r\). Independent anchors project the spanning curve nonconstantly to \(\mathbb P^1\); the remaining cross-ratio \(F/G\) is dominant. Thus substitution into \(E\) stays nonzero on \(Z^{r+2}\) and gives an integral map
\[
 \mathcal D=\bigotimes_A(\det\sigma_A P)^{-2k}
       \longrightarrow\bigotimes_{i=1}^{r+2}M_{b(i)k},
 \qquad g(\mathcal D)=g(P)^{-2rsk}.
 \tag{47.198}
\]
Integrality here is tested on independent tuples of actual source words. Their evaluation spans tensor, so duality over the Dedekind domain gives the tensor product of the individual integral-valued modules. Simultaneous local normalization of the determinant ideal supplies precisely the source line in (47.198). It does not assert independent integrality at unrelated conjugate slots of one word.

On unit inputs \(|F|,|G|\le1\), so the squared supremum is at most \(2^{sk}\|E\|^2\). Integrating the squared absolute value of a homogeneous form over the unit sphere gives its squared Bombieri norm divided by the dimension of the form space. Applying this in each slot and input bounds the squared coefficient norm by a further factor \(\prod_i b_{b(i)k}^{s}\). For the Hermitian tensor product we use Bost and Chen's arithmetic slope inequality. In squared determinant scales it bounds the product of the least slopes of the factors by the least slope of their tensor product times the product of their ranks. Indeed their maximal logarithmic slope is \(-\tfrac12\log s_1\) in the coefficient normalization. Their Theorem A adds at most \(\tfrac12\log\min(\operatorname{rk}E_1,\operatorname{rk}E_2)\) in each two-factor product. Iterate and use \(\operatorname{rk}_R M_{b(i)k}\le b_{b(i)k}^{s}\). [Bost and Chen, *Concerning the semistability of tensor products in Arakelov geometry*, Theorem A](https://webusers.imj-prg.fr/~huayi.chen/Recherche/bost_chen.pdf#page=17)

Consequently
\[
 \prod_i\bigl[s_1(M_{b(i)k})B^{s b(i)k}\bigr]
 \le \left(\prod_i b_{b(i)k}^{2s}\right)
       \|E\|^2\,2^{sk}\,(B/g(P))^{2rsk}.
 \tag{47.199}
\]
Choose the fixed primes so \(\sqrt{\mathrm e}\,G_{\mathcal P}>2C^{2r}\), then a fixed \(k\) making the right side strictly less than one. Integer-power comparisons select these parameters. At degree \(j=k\) or \(2k\), a nonzero first canonical term has \(s_1(M_j)B^{sj}<1\). The content-normalized geometric mean of squared evaluation norms on every protected line is at most \(B^{sj}\); a nonzero integral evaluation would contradict semistability of that term. A returned vector therefore lifts to a polynomial \(\Phi\) nonzero on \(Z\) and zero on every protected conjugate tuple.

This equation is converted to an original subspace only because the source is a curve. Acquire global vectors giving a basis of \(P\) at two, with coordinate rows \(l_1,\ldots,l_r\). Try each denominator \(l_i\) and any different numerator \(l_j\). A primitive local generator of each line has a unit denominator in some chart. There \(y=l_j/l_i\) is integral at two. The open graph of the \(s\) conjugate ratios inside \(\Phi=0\) has dimension at most \(s-1\); elimination with the denominators inverted produces a nonzero scalar relation \(H((\sigma_A y)_A)=0\). A nonzero constant means the chart is empty. The singular mixed-conjugate reader of Section 19D returns all protected residues modulo \(2^a\), at a fixed precision chosen so that
\[
 2^{2a/r}>C,\qquad
 P_b=\{w\in P:l_j(w)-b\,l_i(w)\equiv0\pmod{2^aO}\},\qquad
 [P:P_b]=2^{aN},\quad g(P_b)=2^{2a/r}g(P)>B.
 \tag{47.200}
\]
Here \(O=\mathbb Z_2[\zeta_{2N}]\). Every matching saturated line remains in full. The last canonical block of \(P_b\) has squared slope greater than \(B\); orthogonal contraction and semistability therefore put every protected line into the preceding proper prefix. Uniqueness makes that prefix marked. A proper linear subspace meets the original spanning curve in finitely many points. Zero-dimensional elimination and number-field factorization recover its \(K\)-points, after which saturation, exact height and original membership tests remove false candidates. Unary lists through \(B\le Cs_1(P)\) recover all physical words on the retained lines.

All slots, auxiliary degrees and elimination dimensions depend only on \(r,C,\deg Y\). Newton acquisition has polynomial original-height cost; fixed-degree factorization, saturation and rational metric projection do also. All dyadic residue branches, including wrong and empty ones, are charged within the stated quasipolynomial clock. The finitely many field degrees with conjugate-label collisions instead use all primitive projective residues at the same fixed precision in bounded ordinary dimension. A mixed equation on a product of higher-dimensional varieties need not have a proper one-ratio image; this curve argument does not establish arbitrary-fixed-\(C\) coverage on full projective space.

To supply the curve at rank three, use the ordinary homogeneous module \(\operatorname{Sym}^k(P^\vee)\). Its original Bombieri metric gives
\[
 g(\operatorname{Sym}^k(P^\vee))=g(P)^{-k}/J_{3,k},\qquad
 J_{3,k}=\left(\prod_{\alpha_1+\alpha_2+\alpha_3=k}
       \binom{k}{\alpha_1,\alpha_2,\alpha_3}\right)^{1/\binom{k+2}{2}},
 \qquad \lim_{k\to\infty}\frac{\log J_{3,k}}{k}=\frac56.
 \tag{47.201}
\]
The determinant character proves the formula also for nonfree modules. Stirling's uniform error \(O(\log(2k)/k)\) reduces the limit to the simplex entropy integral \(-6\int_0^1x(1-x)\log x\,dx=5/6\). For fixed \(c<e^{5/6}\), choose fixed \(k\) with \(c^k<J_{3,k}\). The first-term evaluation test then gives one ordinary equation cutting the projective plane to a curve whenever \(B\le cg(P)\). Each nonlinear geometrically integral component spans the plane and uses the curve theorem. A line component is an actual saturated binary module; under \(B\le c s_1(P)\) its complete word list is priced by Section 19D. A \(K\)-irreducible but geometrically reducible plane component has all its \(K\)-points in the finite intersection of its conjugate components, hence in its singular locus, and is read there directly. These cases prove the ternary part of (47.196). The earlier determinant-product recursion cuts each higher-rank spanning component at every fixed ratio below \(e^{1-1/t}\) in rank \(t\). Every saturated span has squared scale at least the original \(s_1(P)\), so the same original cap remains covered. Stop at rank three with this stronger terminal and at ranks one and two with Section 19D. The least higher-rank threshold is \(e^{3/4}\), proving the remaining assertion. Restrictions to retained components and exact original filters persist at every stage.

Arbitrary rational targets admit a separate affine conclusion. Let \(L\) have native rank \(r\), original metric \(q\), and \(s=s_1(L)\). For every written \(z\in KL\), the complete closed list \(\{x\in L:q(x-z)\le B\}\) is obtained in \(2^{O_{r,c}(\log^2(2N))}\operatorname{poly}(\beta)\) at
\[
 B\le cs,\qquad
 \begin{cases}
 0<c<2e^{5/4}/(3\sqrt3),&r=2,\\
 0<c<3e/4^{4/3},&r\ge3.
 \end{cases}
 \quad\text{In particular, }c=1.34\text{ and }c=1.28\text{ respectively.}
 \tag{47.202}
\]
For \(B>0\), form the actual tagged module and keep its metric fixed throughout the recursion:
\[
 V=L\oplus R,\qquad
 \widetilde q(x,f)=q(x-fz)+\lambda\operatorname{av}_K(f\bar f),\qquad
 \lambda=B/2\ (r=2),\quad \lambda=B/3\ (r\ge3).
 \tag{47.203}
\]
Every sought word gives \([x:1]\), whose saturated line has height at most \(B+\lambda\). In any reached saturated span \(P\) of native rank \(t\ge2\) with nonzero tag, the kernel \(P_0\subset L\) has squared scale at least \(s\), and the actual tag image is an integral ideal of \(R\) with quotient metric at least \(\lambda q_0\). Covolume multiplicativity therefore gives
\[
 g(P)^t\ge s^{t-1}\lambda,\qquad
 \frac{B+\lambda}{g(P)}\le
       \frac{B+\lambda}{s^{1-1/t}\lambda^{1/t}}.
 \tag{47.204}
\]
For original rank two, the only projective cut has \(t=3\), and the right side is \((3/2)2^{1/3}(B/s)^{2/3}<e^{5/6}\) under (47.202). For higher ranks it is \((4/3)3^{1/t}(B/s)^{1-1/t}\); among \(t\ge4\) it is largest at four because \(B/s<3\), and there is less than \(e^{3/4}\). At \(t=3\), even the limiting constant in (47.202) gives \(4^{1/9}e^{2/3}<e^{5/6}\). Thus ordinary higher-rank cuts and the new ternary curve terminal apply in every reached span with uniform strict slack.

On a line component or rank-two span, impose the original tag \(f=1\) by HNF before any metric search. If attained, this is an affine unary lattice with difference lattice \(P_0\) in the original metric and \(g(P_0)\ge s\). Choose an integral lift, project the residual target onto its span and subtract the perpendicular squared cost. The remaining cap is at most \(B\le c g(P_0)\), so Section 19D's complete arbitrary-center unary list applies. This avoids enumerating irrelevant projective points with other tags on a low-determinant line. A rank-one span gives one projective point; a nonzero tag fixes its unique rational representative of tag one. Test original membership, all retained component equations and the original cost, then deduplicate. For a target outside a supplied section, the same initial orthogonal projection and subtraction apply. A negative residual cap is empty; at zero, exact target membership suffices.

The fixed-rank component depth and all degrees depend only on the strict constant \(c\). Every attained affine source, rational target, quotient metric and original filter has polynomial original bit height. All false components, local residues and unary calls are included in the clock. For written \(0<\eta<1\), amplify over this explicit finite work bound with an additional factor polynomial in \(\log(1/\eta)\); reported failures are not empty-list certificates, and exact filtering alone does not certify completeness. The resulting lists include all boundary ties with confidence \(1-\eta\). The thresholds above supply complete original balls, not an unrestricted exact-minimum algorithm or a practical moderate-degree performance estimate.

This section uses the [mixed-bracket curve and unseeded ternary theorem](../research-audits/dyadic-single-row/MIXED_BRACKET_READINGS_ON_PROJECTIVE_CURVES_AND_THE_UNSEEDED_TERNARY_BALL.md) and its [affine tag-one extension](../research-audits/dyadic-single-row/AFFINE_SECTION_BALLS_FROM_TERNARY_PROJECTIVE_CURVE_CUTS.md), together with the ordinary bracket, tensor-slope and fixed-radius readers cited there.

## 19H. Complete affine balls in every fixed native rank

The preceding curve argument leaves a higher-dimensional obstruction: one equation need not give a proper scalar projection. A source-derived geometric dichotomy now removes that obstruction at every fixed radius multiple and every fixed native rank.

Let \(K=\mathbb Q(\zeta_{2N})\), with \(N\) dyadic, and let \(P\) be a possibly nonfree marked \(R=O_K\)-lattice of native rank \(r\), with its original positive rational invariant metric \(q\). Write \(g(P)=\operatorname{covol}(P)^{2/(Nr)}\) and let \(s_1(P)\) be its least squared canonical slope.

**Complete fixed-rank theorem.** Fix \(r\) and a positive rational \(C\) before the input. For every rational \(z\in KP\) and rational squared cap \(0\le B\le Cs_1(P)\), the entire closed list satisfies
\[
 \{x\in P:q(x-z)\le B\}
 \quad\text{is computable in}\quad
 2^{O_{r,C}(\log^2(2N))}\beta^{O_{r,C}(1)}.
 \tag{47.205}
\]
The quantum bound is expected time with zero error. A run with a fixed time limit of the same order returns the full list, including boundary ties, or reports failure with probability at most \(1/2\). An empty list certifies that the closed ball contains no lattice point. The input length \(\beta\) includes the source, Gram, target and cap. An affine source \(a+P\) shifts the target by \(a\). At \(B=0\), test exact target membership.

The same lists give a cover by proper original field subspaces at larger homogeneous caps when \(r\ge2\). Write \(a\) for the last squared slope. If its block has native rank at least two and \(B\le Ca\), list that quotient through \(B\). Pull back each nonzero label's field line and take the kernel for zero. If the last block is a line, let \(b\) be the preceding slope. At \(B\le a+Cb\) list the last quotient through \((1+C)a\). Each nonzero label costs at least \(a\) and leaves at most \(Cb\) for an affine list in the preceding block. In the quotient by the prefix below those two blocks, pull back the field line of each resulting pair. This covers all nonzero words through \(B\), with the same expected clock for constructing the cover. Solving its proper sections carries a separate cost. The full-value-ideal comparison explains when this cover already supplies the rank reduction certified by a homogeneous form on the whole continuous ball. [Value-ideal comparison](../research-audits/global-unconditional-audit-2026-12-06/BINARY_HOMOGENEOUS_POLYNOMIAL_VALUE_DIVISORS.md#certificate-and-readout-scope)

### A dichotomy on the acquired joint image

First consider the homogeneous ball and include zero separately. A nonzero word through \(B\) spans a saturated original line of height at most \(B\), by AM–GM on its local squared lengths. Every original saturated submodule has least slope at least \(s_1(P)\).

Use Section 19G's fixed positive odd conjugate labels. A branch carries a geometrically integral original variety \(Y\) and a joint variety \(Z\subseteq\prod_u\sigma_uY\), retaining the tuples of the same original words. Proper slot images, transported back by \(\sigma_u^{-1}\), give a smaller original \(Y\). A proper linear span gives a smaller native source by original saturation. Zero-dimensional original varieties give finitely many field points and unary sections. Reduced \(K\)-components that are geometrically reducible send all their \(K\)-points into their proper \(K\)-defined singular locus. These operations preserve actual words without choosing geometric anchors.

Suppose \(Y\) spans the current rank-\(r\) space, has dimension \(t\ge1\), and every slot projection dominates its conjugate. For nonempty label sets \(T\), acquire
\[
 D_T=\dim\overline{\operatorname{pr}_T Z}.
 \quad\text{Either}\quad
 D_T\ge |T|+t-1\ \text{for every }T,
 \quad\text{or}\quad D_T\le |T|+t-2\ \text{for some }T.
 \tag{47.206}
\]

In the first case the ordered bracket ratios are algebraically independent. Freeze \(r-1-t\) generic common anchors. Their projection maps each slot generically finitely and separably to \(\mathbb P^t\), preserving the joint dimensions \(D_T\). At a generic smooth point let \(V\) be the cotangent space and \(W_u\subset V\) the pullback from slot \(u\). Each \(W_u\) has dimension \(t\), and \(\dim\sum_{u\in T}W_u=D_T\).

Fix a slot \(i\). Request one vector from each \(W_u\) and another \(t-1\) from \(W_i\). Every subcollection spans a space of dimension at least the number requested, by the first-case inequalities. These vectors can be chosen independently. Indeed, induct on their number. If a proper nonempty subcollection spans exactly the number requested, choose its vectors first and apply induction modulo their span. The dimension condition in the quotient follows by adjoining the chosen subcollection to each remaining one. Otherwise each proper nonempty subcollection has one dimension to spare, so we may choose any nonzero vector from the first space and pass to its quotient. The single-space case starts the induction.

For each \(i\), extendibility by its \(t-1\) extra vectors is a nonempty open condition on the original representatives. Choose the representatives in the intersection of these finitely many opens, and let \(L\) be their span. Each \(W_i\cap L\) is exactly its representative line. A generic map from \(V/L\) to a space of dimension \(t-1\) is invertible on each image of \(W_i\). Pulling its kernel back to \(V\) gives a subspace meeting the \(W_i\) in independent lines.

Use a basis of its annihilator as the tangents of \(t-1\) formal arcs of common anchors. In each slot the pencil differential is a determinant in the anchor positions, the base point and its differential. Subtract the base point from each moving anchor. The first nonzero coefficient, in degree \(t-1\) of the arc parameter, spans the representative line. The minor formed from these coefficients is nonzero, so independence holds for generic anchor positions. Three further generic points turn each pencil coordinate into a cross-ratio by an invertible fractional-linear map. This proves dominance. The algorithm only uses the conclusion and need not find the anchors.

Consequently (47.197)–(47.199) apply on this joint \(Z\), not only on a product of curves. Acquire the whole-source integer-valued module by its ordinary Newton simplex, then its actual image \(M_j\) modulo the reduced ideal of \(Z\), with the quotient metric. Independent word inputs still tensor before restriction; within each input the slots remain its conjugates. The content ideal and determinant-valued tensor therefore survive. Choose fixed primes and degree \(k\) with the strict inequality in (47.199). At \(j=k\) or \(2k\),
\[
                       s_1(M_j)B^{sj}<1.
 \tag{47.207}
\]
The entire first canonical term vanishes on every protected original tuple. A nonzero lifted vector is nonzero on \(Z\), so its zero set gives a proper joint-image cut.

### A deficient image becomes a complete original residue reading

In the second case put \(a=|T|\), \(c=\min T\), \(b=\max T\). Here \(a\ge2\). Take \(t\) transported copies of \(Z_T\), using
\[
 e_j=c^{\,t-1-j}b^j,\qquad 0\le j<t.
 \tag{47.208}
\]
Their label blocks \(e_jT\) meet only at adjacent endpoints. Identifying those endpoints forms a written incidence variety with \(L=t(a-1)+1\) distinct slots. Every protected original tuple extends to it by conjugating the same word.

On each component, a proper shared-endpoint image gives another smaller original \(Y\). Otherwise every shared endpoint has transcendence degree \(t\). Successively adjoining block-coordinate fields costs at most \(D_T-t\) after the first block, even when full-block projections are proper. Hence
\[
 \dim(\text{component})\le tD_T-(t-1)t
                   \le t(a-1)<L.
 \tag{47.209}
\]
For \(t=1\) there is one block and no endpoint gluing.

Choose one actual original dyadic chart from a local basis of \(P\), with rows \(l_i\), and carry it through every conjugate slot. Try every denominator \(l_i\) and any distinct numerator \(l_j\). Elimination on the denominator-open graph of \(y=l_j/l_i\) gives a nonzero scalar relation in its \(L\) conjugates. Empty charts are discarded. A protected saturated line has a unit denominator in some chart. Section 19D's complete singular reader therefore covers its integral ratio modulo \(2^h\), where \(h\ge1\) is fixed with \(2^{2h/r}>\max(1,C)\), so that
\[
 P_w=\{x\in P:l_j(x)-w\,l_i(x)\in2^hO\},\qquad
 [P:P_w]=2^{hN},\qquad
 g(P_w)=2^{2h/r}g(P)>B.
 \tag{47.210}
\]
Here \(O=\mathbb Z_2[\zeta_{2N}]\). The index in (47.210) is exact. The rows \(l_i,l_j\) belong to the dual of a local basis, so \(l_j-wl_i\) maps onto \(O/2^h O\), of size \(2^{hN}\). Every integral point on a line with the matching ratio satisfies this congruence. The largest canonical squared slope of \(P_w\) is at least \(g(P_w)>B\), since the geometric mean of all its slopes, with multiplicities, is \(g(P_w)\). Any original word in \(P_w\) of squared length at most \(B\) projects to a word of at most the same squared length in the last block. A nonzero word there would span a rank-one sublattice of squared slope at most \(B\), contrary to semistability of the block. Hence the word belongs to the preceding prefix. Uniqueness of the filtration makes the prefix invariant under the mark. Intersect its field span with the original \(P\), solve the resulting lower-rank problem in its original metric, and test the answers against the branch and the closed ball. Taking the union over charts and residues and removing duplicates retains all ties.

The recursion decreases native rank in this last case, original-variety dimension when a projection ceases to be dominant, and joint-variety dimension when a bracket polynomial cuts \(Z\). In this lexicographic order the depth is bounded in terms of \(r,C\). Once the rank is fixed, each degree is fixed at a given recursive stage, so fixed-degree elimination bounds the numbers of components and slots at the next stage. Newton interpolation uses at most \(\binom{rN+sj}{sj}\) original evaluations. To see why repeatedly taking a prefix preserves polynomial bit length, write \(G_0\) for its parent Gram in an integral basis and \(\lambda_-,\lambda_+\) for its extreme eigenvalues. A canonical prefix of ordinary dimension \(d\) has squared determinant scale at most its parent scale, hence at most \(\lambda_+\). If its basis columns are \(U\), then \(\det(U^{\mathsf T}U)\le(\lambda_+/\lambda_-)^d\). By Cauchy–Binet this bounds the square of every maximal minor of \(U\). The minors have polynomial bit length for a rational input Gram, and saturation and Hermite normal form give a basis of polynomial bit length at the next stage. The singular residue search exhausts its prescribed schedules, including false branches. For the finitely many field degrees below the construction's threshold, take an integer \(m>2\sqrt C\). Two distinct words through squared distance \(B\le Cs_1(P)\) in the same coset of \(mP\) would have difference of squared length at most \(4B\), by the triangle inequality. Their difference is a nonzero multiple of \(m\) in \(P\) and therefore has squared length at least \(m^2\mu(P)\ge m^2s_1(P)>4B\). Thus each coset contains at most one eligible point. In each of the \(m^{rN}\) cosets, translate the center, solve one exact closest-vector problem in \(mP\), and check the original squared distance against \(B\). This also certifies an empty list. On this branch \(N\) is bounded in terms of \(r,C\), so ordinary fixed-dimensional closest-vector search has polynomial cost in the input bit length.

**The quantum input and the certificate.** We use the certified canonical-filtration theorem of Anthropic, *Galactic quasi-polynomial quantum algorithms for integral and module lattices* (2026). Its input is a marked module over \(\mathbb Z[X]/(X^N+1)\) with positive rational invariant Gram. Theorem A gives a classical verifier that accepts a certificate only for its exact canonical filtration. Corollary 9.9 returns that filtration and its certificate, or a recognizable failure of probability at most \(1/2\). At fixed native rank its bounded running time is \(2^{O(\log^2(2N))}\operatorname{poly}(\beta)\). The Gaussian sampler assumed in Corollary 9.9 is supplied by Corollary 1.5. Chapters 19–31 develop the filtration construction. [Theorem A, Definition 9.8 and Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=45)

Theorem B(a) of the same paper takes a rational center in a marked lattice \(\Lambda\) and a rational \(\gamma>1\). On success it returns a radius \(\rho\) with rational square \(\rho^2\ge s_1(\Lambda)/\gamma^2\) and every point at distance at most \(\rho\). Corollary 11.17 reduces this list computation deterministically to certified filtrations. At a unary leaf of local squared cap \(B'\le C'g(I)\), take the fixed residue precision \(a\) large enough that \(4^a>9C'\). A unary ideal is semistable because its unique first canonical term is invariant under the mark and hence has full native rank. Scaling by \(2^a\) multiplies its squared slope by \(4^a\). Thus \(B'<s_1(2^aI)/9\). Apply the theorem with \(\gamma=3\) to each candidate coset of \(2^aI\), translating the center by its representative. Its returned ball covers the entire requested coset ball. Test each listed word against \(B'\) in the original rational metric. [Theorem B(a) and proof of completeness](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=69)

Let \(Q\ge1\) bound all filtration queries in the recursion, including the unary reductions. The branch and bit bounds above put \(Q\) and each query cost within (47.205). Try a query independently up to \(\lceil\log_2(2Q)\rceil\) times and report failure if all attempts fail. The conditional failure probability is at most \(1/(2Q)\), so the whole run succeeds with probability at least \(1/2\). On success, checking the certificates and replaying every deterministic branch verifies the entire output, including an empty list. Repeating failed runs takes at most two runs in expectation. [Corollary 9.11, classical replay](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=47)

### Arbitrary centers and a single tensor section

For \(B>0\), form the homogeneous marked module
\[
 V=P\oplus R,\qquad q'(x,f)=q(x-fz)+Bq_0(f),\qquad
 s_1(V,q')\ge\min(s_1(P),B).
 \tag{47.211}
\]
Here \(q_0(f)=N^{-1}\operatorname{Tr}_{K/\mathbb Q}(f\bar f)\), so \(q_0(1)=1\). The slope bound follows from each submodule's tag kernel and actual tag ideal: their scales are at least \(s_1(P)\) and \(B\), respectively. The homogeneous theorem at rank \(r+1\) applies through \(2B\), at fixed multiple \(2\max(1,C)\). Keeping exactly \(f=1\) and checking the original cost proves (47.205). The same affine theorem at the leaves of a quadratic tower lists all integral \(E\)-linear maps between two fixed-native-rank modules around any written rational center, through a fixed multiple of the least squared determinant slope of their map lattice in its physical Hilbert–Schmidt metric. The tower proof pays for each compatible integral lift. [Affine balls of integral subfield maps](../research-audits/dyadic-single-row/SPARSE_GALOIS_ENDOMORPHISMS_AND_RANK_ONE_READOUT.md#affine-balls-of-integral-subfield-maps)

The compact cubic-section construction also realizes \(P\) as the full integral points of one field hyperplane in \(R^{r+1}\), with exact inverse \(J^{-1}\). Constant relative accuracy already suffices:
\[
 \tfrac34D^2q(v)\le q_S(Jv)\le\tfrac54D^2q(v).
 \tag{47.212}
\]
Every original through-cap word maps into the section ball about \(Jz\) of squared radius \(B'=\tfrac54D^2B\), while \(s_1(S)\ge\tfrac34D^2s_1(P)\). Thus \(B'\le\tfrac53C s_1(S)\). List that entire ball, invert, and filter in the original metric; all original ties survive. For the squared minima,
\[
 \tfrac35\,\frac{\mu(P)}{s_1(P)}
 \le\frac{\mu(S)}{s_1(S)}
 \le\tfrac53\,\frac{\mu(P)}{s_1(P)}.
 \tag{47.213}
\]

If the homogeneous ball (47.205) contains a nonzero word, discarding zero and minimizing the original grade returns every global shortest word. In a nonempty affine ball the points of least original distance are all the global closest points. The certified first slope gives a rational outer cap between \(Cs_1(P)\) and \(2Cs_1(P)\), after which exact comparison handles the algebraic endpoint. This proves exact shortest-word search when \(\mu(P)\le Cs_1(P)\). On high-minimum inputs the first word can lie above that cap. Section 19I separately treats a widening window by height reduction.

A parallel derivation of the fixed-radius theorem appears in [Complete affine balls in every fixed cyclotomic module rank](../research-audits/dyadic-single-row/COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md); the section representation is [Every marked input as a section of a cubic cyclotomic tensor](../research-audits/dyadic-single-row/UNIVERSAL_CYCLOTOMIC_CUBE_SECTIONS_AND_THE_COST_OF_SHORTEST_WORD_SEARCH.md).


Two applications illustrate the choice of metric in (47.205). First consider a marked unary lattice with generating Gram matrix \(G=A I-B(J+J^{\mathsf T})\), where \(J\) is the signed shift in degree \(N\ge4\), \(B>0\), and \(2B\cos(\pi/N)<A<2B\). Write \(K=B/(A-2B\cos(\pi/N))\). For \(K\le e^{CN}\) with fixed \(C\), the determinant estimate \(g(G)\ge B(N/(2K))^{2/N}\) gives \(2B/g(G)\le 2e^{2C}\). A unary lattice has \(s_1=g(G)\). Thus the certified list through \(2B\) takes expected quasipolynomial quantum time and contains the whole shortest shell, since a generator has squared length \(A\). For hidden generating coordinates, the bounded ratio \(A/g(G)\) permits recovery and verification of a chart. Its value of \(B\) specifies the ball. This includes \(B=2^N\) when the spectral gap stays between two fixed positive constants. [Determinant estimate and chart recovery](../research-audits/original-target-2026-12-05/continuation/CRITICAL_BAND_INTERVAL_AUDIT.md#full-shell-and-hidden-chart)

Second, consider a coefficient lattice on \(s\) degree-\(N\) tracks defined by one public parity equation at a quadratic place over a prime \(p\equiv-1\pmod{2N}\). Suppose a projective lift of the row to a standard dyadic subfield of degree \(d\ge2\) gives a rank-one image of squared determinant scale \(g_I\) in the quotient metric. If \(\mu\le c g_I\) for fixed rational \(c>1\), listing through \(\lfloor c g_I\rfloor\) covers the images of all shortest words. In a fiber with nonzero image, a block with tied closest lifts contributes at least \(\mu/4\) to the residual squared norm because the difference of the lifts is a nonzero lattice word. The image consumes at least \(g_I\), so at most three blocks can tie at the minimum. Exact closest-vector searches in dimension \((s-1)d\) recover all lifts at that minimum. When \(d\le N/4\) and \(p>(c^2d)^{d/2}\), a shortest-vector search recovers the projective row from the public equation. The other branches solve the public lattice directly. Together these give zero-error expected quasipolynomial time for fixed \(s\) and polylogarithmic \(d\). [Row recovery, zero image and complete time bound](../research-audits/original-target-2026-12-05/continuation/ONE_PLACE_SUBFIELD_AUDIT.md#affine-extension)

**A hidden short frame suffices for the complete first shell.** Put \(\Delta=(\det G)^{1/(rn)}\). Suppose \(r\) independent integral native vectors have Gram--Schmidt projections of squared norm at most \(A\Delta\), for fixed \(A\). Their successive saturated spans in \(P\) have unary quotients with squared determinant scales \(d_i\). Each quotient is semistable since its unique first canonical term is native. Thus \(d_i\) is at most the norm squared of the projected frame word. The saturated determinant identity \(\prod_i d_i=\Delta^r\) gives \(d_i\ge\Delta/A^{r-1}\) for every \(i\). Intersect any sublattice with this flag and project its successive pieces. Projection into each flag quotient contracts volume, so determinant multiplicativity gives \(s_1(P)\ge\min_i d_i\). The first frame word gives \(\mu(P)\le A\Delta\). A rational cap between \(A\Delta\) and \(2A\Delta\) therefore returns the complete first shell at fixed multiplier \(2A^r\), with zero error in expected quasipolynomial time. The frame can have arbitrary index and need not be supplied.

For example, the dyadic ModFalcon lattice has \(\Delta=q^{2/r}\). A completed basis meeting its exact Gram--Schmidt acceptance threshold \(s q^{1/r}\) supplies this frame with \(A=s^2\) at fixed rank and slack. [ModFalcon, Lemma 2.2 and Section 3.1](https://tprest.github.io/pdf/pub/modfalcon.pdf)

**A primitive pair suffices in a rank-two graph lattice.** Give \(L_h=\{(x,y)\in R^2:y\equiv hx\bmod qR\}\) its coefficient metric, with \(h\in R/qR\) and integer \(q\ge2\). Suppose \(L_h\) contains \(v=(f,g)\) with \(Rf+Rg=R\). Write \(H=f\bar f+g\bar g\), \(a=\operatorname{av}(H)\), and \(d=\operatorname{GM}(H)\), using the arithmetic and geometric means over the \(N\) embeddings. For fixed positive rational \(A,B\), assume
\[
                     a\le Aq,\qquad a\,\operatorname{av}(1/H)\le B .
\]
Then the public graph determines its complete shortest shell in zero-error expected quantum time \(2^{O_{A,B}(\log^2(2N))}\operatorname{poly}_{A,B}(\beta)\).

Primitivity gives \(L_h\cap Kv=Rv\), whose squared determinant scale is \(d\) by the trace metric with weight \(H\). The graph has index \(q^N\) in \(R^2\), so the orthogonal quotient by \(Rv\) has squared scale \(q^2/d\). The preceding semistable flag argument gives \(s_1(L_h)\ge\min(d,q^2/d)\). The mean inequalities give \(a/d\le a\,\operatorname{av}(1/H)\) and \(ad/q^2\le a^2/q^2\). Hence \(\mu(L_h)\le a\le C s_1(L_h)\) for \(C=\max(B,A^2)\). The certified slope supplies a rational cap between \(Cs_1(L_h)\) and \(2Cs_1(L_h)\). Minimizing over the nonzero words in (47.205) at this cap gives all ties using only \(h,q\).

For the exact Falcon acceptance tests, \(a\) and \(q^2\operatorname{av}(1/H)\) are both at most \((117/100)^2q\), giving \(C=(117/100)^4<2\). Invertibility of \(f\) modulo \(qR\) gives \(Rf+Rq=R\), and the NTRU equation gives \(q\in Rf+Rg\), proving the required primitivity. [Falcon specification, Equation 3.28 and Algorithms 4–5](https://falcon-sign.info/falcon.pdf#page=34)

## 19I. Uniform approximation through canonical quotients and height reduction

An affine list contains a closest vector whenever the search radius reaches it. At a smaller radius we can still obtain an approximation. The idea is to find a quotient whose search ball contains the image of a closest vector, then use a Gaussian sample to control the error in lifting back to the original lattice. Trying each canonical quotient handles lattices whose directions have very different scales.

Keep \(K=\mathbb Q(\zeta_{2N})\), fixed native rank \(r\), and the original metric. Write \(\lambda_k(P)\) for the ordinary length successive minima. Given a complete affine-list clock through \(Cs_1\), \(C\ge1\), one obtains CVP approximation at every rational target and one ordinary independent frame satisfying
\[
 \|v_k\|\le F_r(N,C)\lambda_k(P),\qquad
 F_r(N,C)=O_r\!\left(1+\sqrt{N/C}\log(2N)+N/C\right).
 \tag{47.214}
\]
For CVP the returned distance is at most this factor times the true closest distance; distance zero is attained exactly. For \(C\le N/\log^2(2N)\), it is \(O_r(N/C)\), in **length**, not squared length. The frame has \(rN\) vectors in nondecreasing length; it need not be an integral basis. At fixed \(C\), Section 19H supplies the lists and the strict quasipolynomial clock. No ratio bound between canonical slopes is assumed.

### Gaussian sampling on an unstable prefix

Let \(E\) be a nonzero native lattice of ordinary dimension \(d\le rN\), with largest squared canonical slope \(t\). Its ordinary metric dual \(\Lambda=E^\#\) has least slope \(1/t\), by dualizing orthogonal kernel–quotient pairs. Choose a dyadic rational \(d_0\) with \(1/(2t)<d_0\le1/t\). For accuracy \(0<\epsilon\le1/2\), set
\[
 \begin{split}
 \ell&=\lceil\log_2(1/\epsilon)\rceil,\qquad
 \tau=10(\lceil\log_2(2d)\rceil+2),\\
 u&=\max\{4,\tau^2+8(\ell+r+8),\,8(d+\ell+r+8)/C\},\\
 s^2&=u/d_0,\qquad R^2=Cd_0 .
 \end{split}
 \tag{47.215}
\]
Use the finite Fourier circuit of Chapter 6, §§1–3, with the original inner product multiplied by \(s^2\). Its fine grid is \(L=h^{-1}\Lambda\) for a power of two \(h\). Given \(a+\Lambda\) in that grid, list \(\lambda\in\Lambda\) within distance \(R\) of \(-a\) in the original norm. This is an admissible query because \(R^2\le C s_1(\Lambda)\). Return a shortest \(a+\lambda\) from the filtered list, breaking ties in a fixed order, or return a failure symbol for an empty list. Independent repetitions and union of the filtered lists bring the chance of incompleteness at each input below \(\epsilon^2/512\). The circuit defers measurements and keeps the work registers for reversal.

The circuit needs to recover the particular \(z\in L\) drawn with weight \(e^{-4\pi s^2\|z\|^2}\) from its coset. A draw outside radius \(R\) has probability at most \(2^{d/2}e^{-2\pi s^2 R^2}\). Indeed, take \(e^{-2\pi s^2 R^2}\) out of the tail sum. Poisson summation bounds the ratio of the remaining Gaussian mass to the original mass by \(2^{d/2}\). Inside the ball a competitor \(z-v\), \(0\ne v\in\Lambda\), can win only if \(\|z-v\|\le\|z\|\). On this event completing the square gives
\[
 e^{-4\pi s^2\|z\|^2}\le
 e^{-\pi s^2\|v\|^2}e^{-4\pi s^2\|z-v/2\|^2}.
\]
By Poisson summation the shifted grid mass is at most the centered one. Summing over \(v\) therefore bounds the chance of any competitor, ties included, by \(\delta_\Lambda=\sum_{0\ne v\in\Lambda}e^{-\pi s^2\|v\|^2}\).

To estimate this sum, rescale \(\Lambda\) by \(1/\sqrt{d_0}\). Its semistable graded blocks have squared slopes at least one. The reverse Minkowski theorem bounds the total mass of each block at exponent \(-\pi\tau^2\|\cdot\|^2\) by \(3/2\). In each quotient fiber the shifted kernel contributes at most its centered mass, so the product of at most \(r\) such bounds controls the rescaled lattice. Every nonzero point there has squared length at least one. [Regev and Stephens-Davidowitz, *A reverse Minkowski theorem*](https://annals.math.princeton.edu/2024/199-1/p01)

Removing the additional exponent pointwise now gives
\[
 \delta_\Lambda\le(3/2)^r e^{-\pi(u-\tau^2)}
       \le\epsilon^2/512,\qquad
 2^{d/2}e^{-2\pi uC}\le\epsilon^2/512.
 \tag{47.216}
\]
Let \(\delta_{\rm dec}\) be the probability that the decoder misses \(z\) under this residual law. The three failure bounds give \(\delta_{\rm dec}\le3\epsilon^2/512\). Chapter 6, Theorem 1 bounds the full state error, including the work registers, by \(\sqrt{2\delta_{\rm dec}+3\delta_\Lambda}+\epsilon/2\le\epsilon\). The dual of \(\Lambda\) in the scaled inner product is \(s^{-2}E\). Use circuit center \(s^{-2}c\) and multiply the output labels by \(s^2\). The ideal output distribution on \(E\) is then \(D_{E,s,c}\), with probabilities proportional to \(e^{-\pi\|x-c\|^2/s^2}\).

Fix \(\epsilon=1/64\). In the Poisson formula for the total mass on \(E-c\), the zero dual term is \(s^d/\operatorname{covol}(E)\) and the other terms together have absolute value at most \(\delta_\Lambda\) times this term, uniformly in \(c\). Splitting off half the exponent outside \(2s\sqrt d\) bounds the ideal Gaussian tail by \(2^{d/2}e^{-2\pi d}(1+\delta_\Lambda)/(1-\delta_\Lambda)\). Measurement adds at most \(\epsilon\) to this failure probability. Each draw therefore has a constant chance of passing the exact membership and distance checks. Repetition improves confidence at the same width. On the canonical prefix \(P_i\), use \(A_i=2s\sqrt d\) with \(t=s_i\) in (47.215). This gives
\[
 A_i^2=O_r\!\left((N\log^2(2N)+N^2/C)s_i\right),
 \qquad A_0=0.
 \tag{47.217}
\]

### Pool every quotient cut, then build an ordinary frame

Write the native canonical filtration as \(0=P_0\subset\cdots\subset P_m=P\), with \(m\le r\) and block slopes \(s_1<\cdots<s_m\). For every \(0\le i<m\), list the affine ball about the projected target \(\bar z\) of squared radius \(Cs_{i+1}\) in the orthogonal quotient \(Q_i=P/P_i\). At \(i=m\), use the single label of the zero quotient. For a returned \(y\), integer normal forms give one lift \(v\in P\). All other lifts are \(v+x\) for \(x\in P_i\). Choose \(x\) within \(A_i\) of the orthogonal projection of \(z-v\) onto the real span of \(P_i\). Every lift has the same perpendicular error \(y-\bar z\), so Pythagoras gives
\[
 q(v+x-z)\le q_{Q_i}(y-\bar z)+A_i^2 .
 \tag{47.218}
\]
All these are original words; no principal ideal generator or guessed closest vector enters the lifts.

For true closest distance \(\Delta\), choose only in the proof the largest \(i\) with \(Cs_i<\Delta^2\), or \(i=0\) if none exists. A closest word's projected label lies in that cut's list, including the upper endpoint. At \(i=0\) the list is exact. Otherwise \(s_i<\Delta^2/C\), and (47.217)–(47.218) imply (47.214). The algorithm tried every cut without knowing \(\Delta\), and distance zero is covered.

For all successive minima, run these lists and lifts at center zero. Also construct a full ordinary frame in every nonzero \(P_i\). Whenever its current span is proper, choose a rational orthogonal normal and scale it dyadically to a target at distance in \((2A_i,4A_i]\). A verified \(A_i\)-approximation lies outside that span and has length at most \(5A_i\). At most \(rN\) steps per prefix suffice.

Fix an ordinary index \(k\) and make the same proof-only cut using \(\lambda_k(P)^2\). The images of \(k\) independent shortest-enough words span at least \(k-\dim P_i\) quotient dimensions and all occur in the list. Their selected lifts, together with the kernel frame, give rank at least \(k\) at length
\[
 \max\left\{5A_i,\sqrt{\lambda_k(P)^2+A_i^2}\right\}.
 \tag{47.219}
\]
Pool and sort all original vectors, retaining those that increase rank. This proves (47.214) simultaneously for every \(k\). Within the original exact cutoff, the relevant minima and closest points are attained exactly.

Rational projections, quotient sections and targets have polynomial written height. Recompute each normal from bounded original columns, rather than recursively propagating old coordinates. Algebraic slope endpoints are floored to the actual rational grade grid after clearing both quotient Gram and target denominators. Every list output and false trial is charged. The Gaussian sampling uses the full pointwise coherent decoder cost, not an assumed free sampling oracle.

### The explicit unary cutoff gives a quantitative factor

For a unary ideal, Section 19E supplies the explicit rational cutoff \(R_\varepsilon(N)=\Theta_\varepsilon(\sqrt{\log\log N}(\log\log\log N)^2)\). It is \(o(N/\log^2(2N))\). Substituting \(C=R_\varepsilon(N)\) in (47.214) gives the length factor
\[
 O_\varepsilon\!\left(\frac{N}{R_\varepsilon(N)}\right)
 =O_\varepsilon\!\left(\frac{N}{\sqrt{\log\log N}(\log\log\log N)^2}\right)
\]
for SVP, CVP at every rational target, and all ordinary successive minima simultaneously. Indeed \(\sqrt{N/C}\log(2N)\le N/C\) in this range. The primal and dual lists are unary and use the same cutoff, so fixed-depth composition, output processing and amplification retain Section 19E's \(2^{O_\varepsilon((\log(2N))^{2+\varepsilon})}\operatorname{poly}(\beta)\) clock and fixed original-height exponent. Finite degrees use the general factor or fixed-parameter fallback; CVP at distance zero is exact. This improves the earlier factors (47.186) without using the all-rank height portfolio below. Exact original minimizer selection still requires the appropriate nonempty complete list, with zero discarded for SVP.

### Remove original height before increasing the multiplier

Fixed-\(C\) theorems alone do not supply a uniform growing clock. For an integer trial multiplier \(j\), the following reduction makes the original-height exponent independent of \(j\).

Given \(B\le js_1(P)\), peel a largest canonical block whenever its slope \(t>4B\). Its through-\(B\) affine list uses only the fixed-multiple-one algorithm and contains at most one point: two would differ by length greater than \(2\sqrt B\). An empty complete list ends the branch. Otherwise lift its unique label, subtract the exact perpendicular squared cost and continue on the prefix. There are at most \(r\) peels. Handle zero residual or zero rank directly.

The remaining slopes lie between \(B/j\) and \(4B\). In an ordinary LLL basis of dimension \(D\le rN\), reduced with parameter \(3/4\), the Gram-Schmidt squared lengths obey \(d_1\ge B/j\), \(d_i\ge2^{-(i-1)}d_1\), and \(\prod_i d_i\le(4B)^D\). Each \(d_i/B\) is consequently between \(2^{-D}/j\) and \(4^D(2^Dj)^{D-1}\). To pass from these numbers to the full Gram matrix, write \(G=U^t\operatorname{diag}(d_i)U\). Size reduction bounds the entries above the unit diagonal of \(U\) by \(1/2\) in absolute value. Triangular substitution gives \(\|U\|,\|U^{-1}\|\le 2^{2D}\). These estimates give
\[
 H=16(D+1)^2(1+\lceil\log_2(2j)\rceil),\qquad
 2^{-H}I\preceq G/B\preceq2^HI .
 \tag{47.220}
\]
Since every power of the mark preserves \(G\), (47.220) also bounds its matrix entries by \(2^H\). The bound depends only on \(D,j\).

Round \(G/B\) on a dyadic grid of step at most \(2^{-H}/(8D)\), symmetrically, then average over the marked rotations. This produces an invariant rational \(G'\) with relative bounds \(7/8\) and \(9/8\). Translate the target by its nearest integer coordinate vector and retain that vector exactly. Round the reduced target to \(z'\) with error at most \(1/8\) in the normalized original norm. Then
\[
 q(x-z)\le B\ \Longrightarrow\ \|x_{\rm red}-z'\|_{G'}^2<2,
 \qquad s_1(G')\ge7/(8j),\qquad 2\le3j s_1(G').
 \tag{47.221}
\]
The compressed instance has only \(\operatorname{poly}_r(N,\log(2j))\) bits. Apply Section 19H at multiplier \(3j\), undo the exact transformations, and filter in the original metric. Rounding may add points but cannot lose a boundary tie.

All work depending on \(j\), including geometric elimination and its polynomial exponents, now sees only compressed data. The original preprocessing uses fixed-rank filtration, LLL and fixed-multiple-one calls. Enforce the compressed-size bound before every parameter-dependent call, even on erroneous paths; reject malformed bases or ranks, excess peeling steps and multiple verified labels in a supposedly unique quotient. Cap outputs and check reduced-basis certificates. Consequently one uniform program has clock
\[
                 2^{a_{r,j}L^2}(2+\beta)^{p_r},
 \qquad L=\lceil\log_2(2N)\rceil ,
 \tag{47.222}
\]
where \(p_r\) is independent of \(j\). The finite parameter searches themselves are part of that program and its clock.

### A reported widening cutoff and all-input sublinear approximation

Supply any efficiently computable integer schedule \(1\le w(N)\le L\) tending to infinity. For each \(1\le j\le w(N)\), give the uniform program a budget \(F(N)\operatorname{poly}_r(\beta)\), where \(F(N)=2^{L^2w(N)}\). For standalone exact lists, round \(js_1(P)\) down to the original target's grade grid and report the searched cap. Finish all prescribed amplification or discard the attempt. Timeout says nothing about emptiness. An incorrect completed claim is an error of the unmodified computation on that same path, even when completion and error are correlated.

Every fixed \(j\) eventually fits uniformly over all original heights and centers, because \(w(N)\to\infty\). Thus the largest completed multiplier has a uniformly diverging worst-case lower bound, with the declared confidence. This is an input-reported cutoff; it is not an assertion that \(w(N)\) itself is affordable, nor an explicit rate of cutoff growth.

The grade-grid convention preserves the exact statement: all original squared distances lie in the grid, so flooring \(js_1(P)\) changes no member of its closed ball. Clear the target's constant and linear coefficients as well as its Gram coefficients. The output record includes the rational searched endpoint; if a smaller requested cap was imposed, retain that restriction. A completed parameter search is not by itself a complete-list result.

For the approximation portfolio, the list calls inside Fourier sampling use a reversible simulation padded to a common clock over the whole allowed target range. Retain time, halt, deferred-measurement and failure registers until reversal; a timed-out decoder path returns a designated failure symbol. This is an actual output distribution to which the Fourier error theorem applies. Every fixed affordable \(j\) has uniformly small pointwise decoder error. No fidelity claim is made for unaffordable \(j\); its verified original candidates can only improve the pool. Cap outer tasks as well, so nested calls cost \(F(N)^{O_r(1)}\operatorname{poly}_r(\beta)\).

This common target range has a written bit bound from the finite Fourier compiler. Actual quotient labels lie within their specified radius, so reciprocal Gram bounds control their coordinates; fixed quotient sections control their lifts. Verified kernel-frame vectors satisfy the additive bounds above. Recomputing normals from these columns prevents height accumulation through the \(rN\) frame steps. Size checks and work caps remain active on failed paths, including discarded circuit construction. Thus neither an exponentially large coordinate magnitude nor an unverified intermediate output enters as an uncharged numeric loop.

Always include the unmodified fixed-\(j=1\) approximation procedure, using its general factor at small degrees, and retain its verified candidates. Also retain the original basis and an actual lattice point as fallback candidates. For CVP choose the cheapest pooled word. For successive minima use the pooled greedy frame. Every fixed \(J\) is eventually affordable and supplies factor at most \(K_rN/J\), with \(K_r\) independent of \(J\) in the simplified range. Hence one algorithm achieves
\[
 \text{CVP and every ordinary successive minimum: }o_r(N)
 \text{ in length},\qquad
 \text{time }2^{O_r(L^2w(N))}\operatorname{poly}_r(\beta).
 \tag{47.223}
\]
A summable allocation of list and trial error gives a joint bounded-error guarantee. Confidence amplification costs polynomially in \(\log(1/\delta)\); verified Gaussian repetitions leave the width unchanged. The exponent on the original height remains independent of every trial multiplier.

There is also a stronger SVP conclusion on high-minimum sources. Put \(\gamma(P)=\lambda_1(P)^2/s_1(P)\). The first nonzero canonical prefix already supplies a nonzero frame word of length \(O_r(N\sqrt{s_1(P)/j})\) when \(j\le N/\log^2(2N)\), giving
\[
 \frac{\|v\|}{\lambda_1(P)}
       =O_r\!\left(\frac{N}{\sqrt{j\gamma(P)}}\right).
 \tag{47.224}
\]
This does not require the primal exact list to contain a nonzero word. Uniform eventual affordability of every fixed \(j\) yields, for each fixed \(b>0\),
\[
                  \gamma(P)\ge bN
       \quad\Longrightarrow\quad o_{r,b}(\sqrt N)
       \text{ length approximation for SVP}.
 \tag{47.225}
\]

The exact and approximate conclusions remain distinct. A complete homogeneous ball containing a nonzero point permits exact SVP minimizer selection; a nonempty complete affine ball permits exact CVP minimizer selection; an empty complete ball may leave only the approximation. A failed or timed-out trial does not certify emptiness. Neither the reported widening window nor the improved high-minimum factor proves unrestricted exact recovery. The parameters are analytical and may be impractically large.

The three stages were developed in [Gaussian sampling from affine ideal lists](../research-audits/dyadic-single-row/GAUSSIAN_SAMPLING_AND_LINEAR_RADIUS_GAIN_FROM_AFFINE_IDEAL_LISTS.md), [Gaussian lifts on canonical quotients](../research-audits/dyadic-single-row/QUOTIENT_GAUSSIANS_AND_ALL_SUCCESSIVE_MINIMA_AT_FIXED_CYCLOTOMIC_RANK.md), and [Height reduction and uniform sublinear approximation](../research-audits/dyadic-single-row/HEIGHT_REDUCTION_FOR_CYCLOTOMIC_BALLS_AND_UNIFORM_SUBLINEAR_APPROXIMATION.md).


## 19J. Tensor search with a checkable original-metric certificate

Chapter 34 answers the representation question for every marked input. It constructs a section in \(r+1\) cyclotomic tracks and an inverse taking each section minimizer to an original minimizer. Finding such a minimizer is a second computation. We give an exact search that can exploit a dense tensor and a check on the original Gram that can certify its answer. The search takes its readings directly on the original lattice and needs no proposed factorization of the unknown word. [Primitive cubic sections](PRIMITIVE_CUBIC_SECTIONS_AND_A_SINGLE_CYCLOTOMIC_EQUATION.md)

Let \(G\) be the original rational Gram in an integral basis, \(D=rn\) its ordinary dimension and \(\beta\) the original input length. Form \(D\) independent integral linear readings, the rows of a matrix \(S\), together with a nonzero lattice incumbent of squared length \(U\). The fixed-native-rank short-vector procedure on the source and its dual, with transference, gives such data with \(Q=D^{O_r(1)}\). Verify the incumbent and the exact inequalities \(U sG^{-1}s^t\le Q^2\) for every row \(s\). Every word through \(U\) then has integral readings in \([-Q,Q]\). Alternatively a given square chart can be used after these checks. [Short integral readings](../TIGHT_ORBIT_READINGS.md)

Pad these readings with zeros to a dyadic length \(M<2D\) for \(D>0\). Blocks of \(f\) readings, where \(f\mid M\) is dyadic, are the power coefficients of entries in a dyadic cyclotomic field of degree \(f\); \(f=1\) gives ordinary rational entries. Index the \(M/f=2^t\) entries by \(t\) bits. Every split of the bits forms a matrix, with entries indexed by its row bits and column bits. The tensor search uses the resulting matrices on the injective chart of the original lattice. Integrality and length at the end of the search are always tested on that lattice.

**Rank-two search.** Fix \(f=O(\log(2D))\). If one original shortest word in an actually acquired chart has matrix rank at most two across every split, an original shortest word can be found in \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\). The implicit constant also depends on the bound on \(f/\log(2D)\). Chart acquisition may be bounded-error quantum; the subsequent search is deterministic. A promise on a randomized chart must hold on its returned charts with the claimed probability. An example with dense entries is \(Z_b=1+\sum_{j:b_j=1}a_j\). On any split its entries are a row contribution plus a column contribution. [All-split search and proof](../research-audits/dyadic-single-row/OPTIMIZING_ON_ALL_TWO_DIMENSIONAL_FLATTENINGS_OF_AN_ORIGINAL_WORD.md)

Here is the reason the search fits the budget. Over an algebraic closure, vanishing of the three-by-three minors on every split puts the tensor on a line through two products or in a tangent space to the product variety, with the pure products included. A slot is active when its two endpoint directions differ or its tangent direction is transverse to the base. When at least three slots are active, contract one slot with \((X,Y)\) and put another active slot on each side of a matrix flattening. A nonzero two-by-two minor is a scalar multiple of the product of the two linear factors at the contracted slot. At a tangent the same calculation gives a repeated factor. An annihilator of one factor leaves a pure product across all remaining slots. Write \(H_0=\sqrt D\,Q\), an upper bound on the height of the whole array. Since heights multiply on pure products, the contractions bound the product of all endpoint heights by \(256H_0^6\) and the product of the tangent base heights by \(16H_0^3\). The two directions can be conjugate over one quadratic extension of the entry field. With at most two active slots one keeps their whole four-dimensional block. [Geometric classification](https://arxiv.org/abs/1011.5867) · [Secants and tangent spaces](https://arxiv.org/abs/1111.7005)

The resulting catalogue of products of linear factors, represented by quadratics over the entry field in each slot, has a total logarithmic height budget \(O(\log(2D))\). Enumerating it costs \(2^{O(f\log(2D))}\operatorname{poly}(D,\beta)\), including false trials. For a proposed pair take its field span and descend to the entry field; for a proposed tangent take the entire tangent space, including all single-slot variations. The inverse image on the original lattice has ordinary rank at most \(f\max(4,t+1)\). Integer linear algebra computes its full lattice, and single-exponential exact SVP there stays within the claimed clock. Each candidate is compared in \(G\). A separate extension covers genuine CP rank at most any fixed number, including three, without supplied summands, even when the summands are defined over an algebraic closure. This extension does not assert a reader for arbitrary higher border rank. [Height catalogue](../research-audits/dyadic-single-row/A_CLASSICAL_HEIGHT_CATALOGUE_IN_A_SMALL_DYADIC_FIELD.md) · [Fixed product-count extension](../research-audits/dyadic-single-row/ORIGINAL_SHORTEST_WORDS_FROM_SCORE_TENSORS_OF_ANY_FIXED_RANK_OVER_A_SMALL_SUBFIELD.md)

**A certificate from the original Gram.** Retain the cheapest nonzero candidate and the original incumbent, giving a squared grade \(B\le U\). For a selected three-by-three minor let \(C\) be the at most \(9f\) integral readings that determine its entries. Enumerate their integral labels \(y\) in the verified box and filter by exact membership in \(C\mathbb Z^D\). Delete dependent rows to obtain \(C_0,y_0\). The least possible squared length of a real lift is
\[
   m(y)=y_0^t(C_0G^{-1}C_0^t)^{-1}y_0 . \tag{47.226}
\]
This follows by minimizing the original quadratic under the linear constraints. The consistent rank-zero case has lower bound zero. If every minor vanishes on all its retained labels with \(m(y)<B\), every cheaper nonzero original word would have rank at most two on every split. An original first of strictly smaller grade would therefore have been found by the completed search. Passing the test certifies that the returned word is shortest. A failed test can come from a real lift whose integral lifts all exceed the cap.

After completing the searches on several charts, take their common cheapest incumbent. The charts can certify it together. A word outside their union must yield a nonzero minor in each. For each tuple of one minor per chart, stack its rows in \(C\), optionally adjoining \(s\) further verified polynomial-size readings, and perform the same joint projection. If every label below \(B\) makes at least one minor zero, the union covers every cheaper nonzero original word. The closed test \(m(y)\le B\) certifies coverage of the tied shell as well. For \(h\) charts of degrees \(f_i\) the additional work is \(2^{O((h+s+\sum_i f_i)\log(2D))}\operatorname{poly}(\beta)\). In particular logarithmically many rational charts fit the strict budget. The proof supplies examples where two charts cover the shell together and each misses a shortest word. [Joint certificate and closed-shell example](../research-audits/dyadic-single-row/CERTIFYING_TENSOR_SEARCH_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md)

**A limitation of small Gram projections.** This certificate can fail even when the incumbent is already shortest. Put \(\delta_*=\lambda_1(L^\#)\), in the original physical metric. For a stack \(C\) of rank \(k\), the projected lattice on \(V=\operatorname{span}_{\mathbb R}(G^{-1}C^t)\) is discrete because \(V^\perp\) is rational for \(L\). Its dual is \(L^\#\cap V\). Transference therefore supplies \(k\) independent projected vectors of length at most \(k/\delta_*\). The integer simplex of total degree \(d\) is unisolvent for polynomials of that degree. Any nonzero polynomial on the reading space consequently has an attained label where it is nonzero and
\[
                         m(y)\le d^2k^2/\delta_*^2. \tag{47.227}
\]
For \(h\) charts choose a nonzero original minor polynomial in each and multiply them in their common dyadic coefficient field. The product has degree \(3h\); no field norm increases that degree. Its witness is an attained joint label, and Cauchy--Schwarz puts it in the verified coordinate box whenever its real minimum is below \(U\). Thus the strict joint test necessarily fails if
\[
                         B\delta_*^2>9h^2k^2. \tag{47.228}
\]
This holds for Gram-adaptive charts and guards, using the enlarged actual rank \(k\). A nonzero minor is automatic on an injective chart when \(D/f>2t+2\): otherwise its field-linear span, of dimension at least \(D/f\), would lie in the second secant cone, whose dimension is at most \(2t+2\). On a source isometric to its physical dual, with squared minimum \(\mu\), condition (47.228) holds at every nonzero incumbent if \(\mu>3hk\). This limits the stated certificate; it does not obstruct the tensor search or a method using the actual integral lift cost. [Attained-label proof](../research-audits/global-unconditional-audit-2026-12-06/ATTAINED_PROJECTION_LABELS_AND_THE_LIMIT_OF_SMALL_GRAM_CERTIFICATES.md)

One affordable strengthening rounds \(m(y)\) upward to the exact additive grid of quadratic values on its attained affine fiber. Integer first and second differences acquire this grid in polynomial bit cost. If the original bilinear lattice is integral unimodular and \(k<D/2\), its step is always one or two: a larger odd divisor, or a factor four, would make the primitive kernel modulo a prime a totally isotropic subspace of dimension greater than \(D/2\). The strengthened test therefore still fails, on a self-dual source, whenever
\[
                         B>9h^2k^2/\mu+2. \tag{47.229}
\]
The grid can contain levels not represented by an integral lift. To keep that distinction exact, choose one integral lift \(z_y\), a kernel basis \(K_C\), and the real minimizing lift \(x_y^{\rm re}\) from (47.226). Orthogonality gives
\[
 \min_{Cx=y,\ x\in L}q(x)
   =m(y)+\min_{u\in\mathbb Z^{D-k}}
                  q\bigl(K_Cu-(x_y^{\rm re}-z_y)\bigr). \tag{47.230}
\]
The second term is an ordinary kernel CVP, with zero excluded separately for homogeneous search. The largest native subspace in that kernel is obtained by stacking \(C,CJ,\ldots,CJ^{n-1}\). In unary rank it is zero for every nonzero ordinary row, although the ordinary kernel can have dimension \(n-1\). Sections 19H--19I therefore do not automatically supply this lift oracle. The full audit also prices aggregation over actual orthogonal glue classes and identifies a sufficient complete one-row cap oracle; neither its group size nor its affine solve is assumed affordable. [Exact fibers, value grids and native aggregation](../research-audits/global-unconditional-audit-2026-12-06/ACTUAL_PROJECTION_FIBERS_VALUE_GRIDS_AND_NATIVE_AGGREGATION.md)

### A shortest-vector tag below the tensor determinant scale

There is an input-defined tensor section that contains every first, including at large normalized minimum. Let \(L\) have ordinary rank \(N\ge128\), rational metric \(G\), and an integral isometry \(U^2=-I\); take \(U=J^{n/2}\) for a dyadic module. Put \(k=16N\), \(g(L)=(\det G)^{1/N}\), and take the **integral intersection** \(S_-=L^{\otimes k}\cap\operatorname{Sym}^k(L_{\mathbb R})\cap\ker(U^{\otimes k}+I)\). If \(x\) is shortest, its tag \(z_x=x^{\otimes k}-(Ux)^{\otimes k}\) has squared norm \(2\mu^k\), since \(x\perp Ux\). Every such tag lies below the computable cap
\[
        T=2(5N/18)^k(\det G)^{16}<g(S_-).
\]
The canonical prefix of \(S_-\) through \(T\) is therefore nonzero and proper. Its complementary quotient has least squared slope greater than \(T\), so no through-cap tag can project nontrivially there.

Here is the determinant calculation. In the cubic lattice the primitive basis of the integral symmetric intersection sums the distinct orderings of each multiplicity \(\alpha\), \(|\alpha|=k\); its squared length is \(w_\alpha=k!/\prod_i\alpha_i!\). Put \(D=\binom{N+k-1}{k}\) and \(J=(\prod_\alpha w_\alpha)^{1/D}\). For a uniform weak composition, \(a=\alpha_i\) has mean \(c=k/N\) and \(\mathbb E[a(a-1)]\le2c^2\). The bound \(\log(a!)\le(a+1)\log(a+1)-a\) and Jensen's inequality weighted by \(a+1\) give \(J^{1/k}\ge k/(2c+1)^{1+1/c}\ge4N/11\). Choose a Gaussian integer basis of \(L\); \(U\) exchanges each real pair up to sign. Its \(F=\binom{N/2+k/2-1}{k/2}\) fixed multiplicities have positive sign. Each remaining pair gives a primitive negative difference with squared length \(2w_\alpha\). Since \(D\ge F^2\) and \(w_\alpha\le N^k\), the cubic negative squared determinant scale to the power \(1/k\) is at least \((4N/11)(4/11)^{1/(F-1)}\ge10N/33\). A Hermitian change of metric multiplies that scale by \(g(L)^k\): permutation of the Gaussian axes gives every singular scale the same determinant exponent. Finally Minkowski's Euclidean ball bound gives \(\mu/g(L)\le4((N/2)!)^{2/N}/\pi<5N/18\). This proves both cap inequalities. The sector has rank \((D-F)/2\), exponential in \(N\); an expanded basis for the sector already exceeds the desired clock. Smaller ordinary dimensions can be solved by fixed-dimensional SVP.

**A physical test and its preparation cost.** In degree two the actual negative section consists of integral symmetric \(A\) with \(UAU^\mathsf{T}=-A\). Write \(T_A=G^{1/2}AG^{1/2}\) and \(E=\|T_A\|_{\rm HS}^2\). A rank-two support saturates to a Gaussian line with basis \(w,Uw\); in that basis \(A\) has entries \(a,b,b,-a\). Thus \(E=2(a^2+b^2)q(w)^2\). The least rank-two energy is \(2\mu^2\), and saturating an exact support followed by binary SVP reads its shortest word.

Higher ranks can be tested without expanding a tensor power. Suppose \(0<E\le2B^2\), \(\mu\le B\le F_0\mu\). Eigenvalues of \(T_A\) occur in pairs \(\pm\lambda_i\); put \(p_i=2\lambda_i^2/E\). In rank \(2s\) the product of the absolute nonzero eigenvalues is at least \((\mu/(2s))^{2s}\): in a primitive support basis it is the support Gram determinant times a nonzero integer, and the Hermite bound applies there. Hence for \(s\ge2\), AM–GM on all but the largest \(p_i\) gives \(1-\max p_i\ge(F_0N)^{-4}\). On three copies of the normalized vectorization of this same tensor, project the three left registers to their exterior cube. The probability is the third elementary symmetric polynomial of the left spectrum \(p_i/2,p_i/2\). It is zero for rank two and at least \(1/[16(F_0N)^4]\) in higher rank: if the largest \(p_i\ge1/2\), use the terms containing both copies; otherwise three independent spectral samples are distinct with probability at least \(3/8\). Each test uses six signed permutations. Repetition on disjoint triples gives exponential suppression for each higher-rank label. Preparing the copies, or selecting a rank-two plane carrying an original first, has a separate cost. [O'Donnell and Wright, *Quantum spectrum testing*, §6](https://arxiv.org/abs/1501.05028)

On the physical symmetric \(k=16N\) registers one can instead measure harmonic order using the sum over register pairs of projections onto \(N^{-1/2}\sum_i|ii\rangle\), in physical orthonormal coordinates. On radial order \(j\) its eigenvalue is \(2j(k-j+N/2-1)/N\), by tracing one pair in a radial power times a harmonic polynomial. A uniform superposition of pairs and the individual pair reflections block-encode the sum divided by \(\binom{k}{2}\). Adjacent eigenvalues have inverse-polynomial separation, so phase estimation and uncomputation resolve the order to error \(\epsilon\) with \(\operatorname{poly}(N,\log(1/\epsilon))\) gates. For even \(l\) the pure-power weight in harmonic order \(l\) is at most its dimension times \(w_0=\prod_{a=0}^{k/2-1}(2a+1)/(N+2a)\), by the sphere moment formula. Splitting the product into lengths \(N/2,N/2,N,2N,4N\) gives \(w_0<(33/100)^N\). The top harmonic weight is \((N-2)_k/[2^k((N-2)/2)_k]\le(2/3)^{15N+2}\), with \((a)_k\) the rising factorial. There are at most \(3^N\) firsts by reduction modulo \(3L\). After identifying quarter-turn orbits, distinct normalized tags have inner product at most \(2^{-k}\) in absolute value, since the absolute correlations of distinct firsts up to sign are at most \(\mu/2\). Their Gram is at least \(I/2\). Thus keeping only orders \(l_0<l<k\) loses exponentially small squared norm uniformly on their span for \(l_0=o(N/\log N)\). This is a Hilbert-space projection. An integral representative and a first-bearing input state require separate constructions.

**Testing a specified original grade.** At a sufficiently large even degree \(k'\) one can reflect about the physical span of the tags of *all* original words of a requested grade \(0<g\le B\), and read a verified word on acceptance. Use the acquired invertible score frame \(F\) with \(B\|f_i\|_*^2\le K^2\) for each row. For each four-unit orbit of ordinary primitive words (content one in the original integral basis) through \(B\), choose a canonical representative \(w\) with integral label \(Fw\). At most \(M=(2\lceil K\rceil+1)^N\) labels occur. Test validity by inverting \(F\), checking the original lattice, grade, primitive content and orbit convention. Select the label precisely when \(g/q(w)\) is a positive integer square. This includes nonprimitive grade-\(g\) words and returns \(\sqrt{g/q(w)}\,w\). Selecting \(q(w)\le t\) instead gives nested threshold tests.

Given a valid label, synthesize the normalized difference of the two orthogonal physical axis powers of \(w,Uw\). Conversely, leave one register untouched and estimate the real one-axis density on the others by measuring coordinate projectors and pairwise sums of coordinates on disjoint registers. Their joint law is the equal mixture of the two axis experiments. On either axis, error \(1/[100(1+\lceil K\rceil)^3]\) in its unit direction suffices: ratios of its scores to a largest absolute score round uniquely to rationals of denominator at most \(\lceil K\rceil\). Invert \(F\), saturate that rational line and recover the canonical label. Polynomially many registers in \(N,K,\log(1/\nu)\) give failure at most \(\nu\) by concentration. Defer the measurements, synthesize the tag, decode, erase its input label and reverse the decoder. The resulting unitary \(V\) has clean label columns within \(O(\sqrt\nu)\) of the desired tags. Their simultaneous operator error is \(O(\sqrt{M\nu})\) by the Frobenius bound; polar normalization gives the same order of error for their range projector. Taking \(\nu\ll\epsilon^2/M\), conjugate the digital reflection on selected labels and clean work by \(V\). The gate cost after frame acquisition is polynomial in \(N,K,\beta,\log(1/\epsilon)\), with all \(k'\) physical registers and controlled coordinate preparation included. The operator error applies to arbitrary inputs there. The degree-\(16N\) containment alone supplies neither these registers nor their weight on a selected span. [Coherent erasure and its error](../AFFINE_PHASE_BRIDGE.md)

One arithmetic step can increase that weight relative to a particular source law. Draw from the centered *unpunctured* \(D_{L,s}\) and replace the word by the canonical nonzero minimum of its coset modulo a saturated \(U\)-stable lattice \(B_0=L\cap W\), \(\dim_{\mathbb R}W=2e\). This costs \(2^{O(e)}\operatorname{poly}(\beta)\) for the affine solve and tie selection, using nonzero SVP on the zero coset. If the \(m\) signed firsts occupy \(j\) cosets, pairing \(b,-b\in B_0\) gives a first-probability multiplier at least \(\max(1,j\rho_s(B_0)/m)\). Here \(\rho_s\) denotes unnormalized Gaussian mass. Modulo \((1+i)B_0\), distinct firsts in one class are Gaussian associates or Hermitian-orthogonal, by dividing their sums and differences with all four units by \(1+i\). A nonzero coset has at most \((e+1)2^e\) firsts; the zero coset has at most \(4e(2^e-1)\). Thus \(m/j\le4e(2^e-1)\). If \(b\) bounds the grades of \(r\) field-independent input vectors, their rotations supply saturated flags with Gram–Schmidt lengths at most \(\sqrt b\); take \(W\) from \(e\) rotations of one vector and their quarter turns. The saturated lattice in \(W\) has covolume at most \(b^e\). At \(s^2=b\lceil\log_2(1000N)\rceil\), Poisson summation gives \(\rho_s(B_0)\ge s^{2e}/b^e\). With \(e=\min(\lfloor\log_2N\rfloor,n/2)\) the relative gain is superpolynomial at fixed native rank. The residual \(x-w_C\) given leader \(w_C\) has the positive Gaussian on \(B_0\) centered at \(-\operatorname{pr}_W w_C\); its controlled inverse erases this register at the stated width. Finite preparation error can be chosen small relative to the original first probability, bounded below by \(e^{-\pi b/s^2}(1+s\sqrt{\operatorname{tr}G^{-1}})^{-N}\) from the coordinate theta bound. Repetition or amplification still pays the absolute success probability. [Coset pairing](../NATIVE_GAUSSIAN_COSET_SELECTION.md) · [Gaussian parity argument](https://mathoverflow.net/questions/18568/leech-lattice-decomposition) · [Fixed-width positive Gaussian preparation](../research-audits/global-unconditional-audit-2026-12-06/FIXED_WIDTH_GAUSSIAN_CORRECTION_AND_ELEMENTARY_POSITIVE_POLAR_PREPARATION.md)

On a dyadic cyclotomic module of fixed native rank \(r\), take independent centered \(X,Y\sim D_{L,s}\). Let \(J\) be multiplication by \(\zeta_{2n}\), put \(\Pi=1-J\) and retain \(Z=\Pi^{-1}(X-Y)\) when \(X,Y\) agree modulo \(\Pi L\). The collision probability is at least \(2^{-r}\) by Cauchy–Schwarz on the \(2^r\) classes. Write \(P_{\rm in},P_{\rm out}\) for the first-shell probabilities before and after this conditioning, including zero in both laws. Completing the square gives the unnormalized weight of \(z\) as \(e^{-\pi q(\Pi z)/(2s^2)}\rho_{s/\sqrt2}(L-\Pi z/2)\). Poisson summation bounds the shifted mass by \(\rho_{s/\sqrt2}(L)\), and \(q(\Pi z)\ge\mu\) on the first shell. If \(\sum_{v\in L^\#}e^{-\pi s^2\|v\|^2/2}\le1+\eta\), centered Poisson summation therefore yields \(P_{\rm out}/P_{\rm in}\le 2^{r-N/2}(1+\eta)e^{\pi\mu/(2s^2)}\). At bounded \(\eta,\mu/s^2\) the merge exponentially reduces first-shell probability. Removing zero costs its actual success probability. [Ramified Gaussian combinations](../RAMIFIED_GAUSSIAN_COMBINATION_LIMIT.md)

**A Gaussian source prepared from the input.** Let \(U^2=-I\) be the integral quarter-turn isometry, \(\Lambda=L^\#\), \(\alpha=1+U\), and \(\bar\alpha=1-U\). For a basis of \(\Lambda\) let \(\beta_0^2\) be its largest squared Gram–Schmidt length. Put \(a=\lceil\log_2(1000N)\rceil\), \(s_0^2=a\beta_0^2\) and \(\sigma^2=(2a+2)\beta_0^2\). For an incumbent of grade \(B\) and Gram \(G\) in an integral basis of \(L\), choose \(P=2^h>\max(4,4B\operatorname{Tr}(G^{-1}))\). Prepare a positive Gaussian on \(\Lambda\) with squared width \(P\sigma^2\), compute its class modulo \(\alpha^h\Lambda\), and invert the Gaussian preparation for that class. The fiber basis has Gram–Schmidt squares \(P\) times those of the original dual basis, so the same width works for every class. The resulting amplitudes are square roots of the class probabilities. The preparation, inverse and finite Fourier transform cost polynomial work in \(N,h\), the input bits and the requested log precision. A character multiplied by \(\bar\alpha^h\) names an original coset modulo \(\bar\alpha^h L\). Its least squared determinant scale is at least \(P/\operatorname{Tr}(G^{-1})>4B\). On dyadic cyclotomic modules of fixed native rank, Section 19H therefore lists its through-\(B\) words at the stated quasipolynomial cost. [Fixed-width positive Gaussian preparation](../research-audits/global-unconditional-audit-2026-12-06/FIXED_WIDTH_GAUSSIAN_CORRECTION_AND_ELEMENTARY_POSITIVE_POLAR_PREPARATION.md) · [Coherent extraction of square-root class masses](../research-audits/global-unconditional-audit-2026-12-06/SQUARE_LINE_DISCRIMINANT_THETA_VECTORS_AND_COHERENT_POISSON_CONVERSION.md)

Let \(\mu\) be the squared minimum and \(m_1\) its multiplicity. After rescaling, Poisson summation writes the class probabilities as \((1+u_c)/|\Lambda/\alpha^h\Lambda|\). The nonconstant Fourier coefficients of \(u\) are nonnegative coset theta masses divided by the zero-class theta mass. The dual Gram–Schmidt bounds give \(\sum_{x\in L}\exp(-\pi s_0^2 q(x))\le2\) and \(\mu\ge1/\beta_0^2\). Hence the sum of nonconstant coefficients is at most \(r_0=\exp[-\pi(\sigma^2-s_0^2)\mu]\). In the Fourier series of \(\sqrt{1+u}\), each coefficient differs from that of \(1+u/2\) by at most \(r_0^2\), by the binomial series. Each first character thus has amplitude at least \(e^{-\pi\sigma^2\mu}/8\). Distinct firsts give distinct characters since \(P\mu>4\mu\). Their total probability is at least \(m_1 e^{-2\pi\sigma^2\mu}/64\). At stage \(i\), budget \(O(2^i)\) amplified calls per threshold and take the greatest grade through \(B\) whose lower probability bound, with \(m_1=1\), supports that budget with constant confidence. After a verified hit, bisect below it with the same state. On these fixed-rank inputs, summable errors for decisions and preparations give a bounded-error search with expected list cost times \(2^{O(1+\sigma^2\mu)}\), up to polynomial bit and confidence factors. On the integral unimodular family with \(\mu\ge cN\), every dual basis has \(\beta_0^2\ge\mu\). Parseval and \(|\sqrt{1+u}-1|\le |u|/(1+\sqrt{1-r_0})\) bound the total nonzero-character probability by \(r_0^2=\exp[-\Omega(N^2\log N)]\) for this preparation. Its zero character has no nonzero word through \(B\). [The high-minimum unimodular family](../SINGLE_OMITTED_NORM_CLASS.md)

**Reading a supplied integral fiber.** There is a classical polynomial-time decoder at this same degree for an integral unimodular \(G\). Let \(Q=G^{-1}\), \(j=(k-2)/2\), and let \(W_j(H)\) put a negative harmonic quadratic \(H\) into two slots and pair the remaining slots with \(Q\), summing all choices and pairings. Define \(K\) by intersecting the *rational image* of \(W_j\) with the integral tensor lattice. Its Gram multiplier is \(c_2=k!(N/2+2)_j/(2j!)\), by repeated application of the Laplacian to \(\|y\|^{2j}H(y)\). One must allow denominators in the quadratic parameter of \(K\).

For clarity, a denominator that works at every input is \(D_2=17N(16!)^{N/2}\). To see this, take a primitive integral \(H\) and compute the content of \(W_j(H)\) locally. Over an unramified quadratic extension, group \(Q\) into hyperbolic planes at odd primes and into unit lines and hyperbolic planes at two. At two an even unimodular binary block acquires an isotropic vector by lifting a simple quadratic root over \(\mathbb F_4\); adjusting its dual partner by half the partner's even norm gives a hyperbolic pair. At the balanced multiplicity sixteen per coordinate the full pairing coefficient is, up to a unit, \(B_0=(15!!)^{s}(16!)^r\) for \(s\) lines and \(r\) planes. Its derivative in direction \(H\) vanishes by trace zero. Changing two multiplicities to seventeen and fifteen singles out off-block entries with factor \(17B_0\) and within-plane diagonal entries with \(17B_0/2\), up to units. Transferring two copies between lines, or one pair between blocks, gives the differences of their normalized block scalars with factors \(17B_0/15\) or \(17B_0/16\). These factors follow by choosing which two slots receive \(H\) and pairing the remaining slots. Trace zero is the sum of the normalized scalars weighted by their block dimensions. Primitivity therefore bounds the content valuation by \(v_p(17NB_0)\le v_p(D_2)\). This proves \(D_2H'\) integral for every parameter \(H'\) of \(K\).

One can actually compute \(K\) on this denominator. For each prime power in \(D_2\), congruence-reduce \(Q\) to unit lines and determinant-unit pairs. Inside a pair the pairing numbers satisfy \(M_{u,v}=(u-1)Q_{11}M_{u-2,v}+vQ_{12}M_{u-1,v-1}\), with the analogous recurrence when \(u=0\) and \(M_{0,0}=1\). For a local multiplicity \(\alpha\) use coefficients \(\binom{\alpha}{\beta}M_{\alpha-\beta}\) of the feature variables of degrees \(|\beta|\le2\); \(\beta\) records the slots reserved for \(H\). Multiply across blocks, truncate above degree two, and retain module generators of the resulting coefficient rows at each total multiplicity up to \(k\). These updates are linear, hence preserve every coefficient test on \(H\) modulo the prime power. The number of features is \(O(N^2)\); CRT and Hermite normal form give exactly the parameters with integral image. The factors of \(D_2\) are found by trial division through \(\max(17,N)\).

Supply a representative \(T_0\) with exact norm and radial quadratic projection, for example a written sum of tags, whose contractions and pairings are powers of original inner products. In \(T_0+K\) the low parameters have fixed component residues in any integral dual frame after multiplication by \(D_2\). Ordinary LLL on the unimodular dual gives a basis of squared lengths at most \(\tau^2=2^{N-1}\): the last squared Gram–Schmidt length is at most one by the integral prefix determinant, and preceding squared lengths grow by at most two per step. The dual norm squared of each scaled quadratic reading is at most \(D_2^2\tau^4/c_2\). At the cap above, \(4TD_2^2\tau^4<c_2\); using \(k!\ge(k/e)^k\) and \(16!\le16^{16}\), it suffices that \((6/5)^{16N}>16(17N)^2\tau^4\), which holds for \(N\ge128\). Each reading is therefore determined by its centered residue. Reject half-integers, solve for the unique quadratic parameter, then test the exact difference lattice and the norm, whose high component is unchanged. This decides every supplied fiber through the cap. For a first tag its degree-two projection is proportional to \(xx^\mathsf{T}-(Ux)(Ux)^\mathsf{T}\); binary reduction on its saturated support returns a first. The clock includes the length and exact arithmetic costs of the supplied representation.

There is a shorter reader when the high representative is an arithmetic circuit for a homogeneous polynomial \(P(y)=a[(x^\mathsf{T}y)^k-((Ux)^\mathsf{T}y)^k]+(y^\mathsf{T}Qy)^2R(y)\), \(a\ne0\). It applies to rational positive \(G\). At the two roots of \(Q_{00}+2Q_{0i}t+Q_{ii}t^2\), the gradient at \(e_0+te_i\) belongs to the complex span of \(x,Ux\). These conjugate points over all \(i>0\) span the ambient space, so some gradient is nonzero. Its rational field components give a nonzero vector of the desired plane; adjoining its \(U\)-image and saturating recovers the plane. Automatic differentiation in the separate quadratic fields costs polynomial work in the circuit size, degree and actual evaluation bit heights. For a written bank of \(s\) quadratic forms \(B_j\), the chain rule puts those components for *any* polynomial in the bank in \(\operatorname{span}_{\mathbb Q}\{B_je_0,B_je_i\}\). Solving SVP on its sum with its \(U\)-image costs \(N2^{O(s)}\operatorname{poly}(\beta)\) for all these sections, also when none contains a first. This gradient decoder requires the displayed polynomial identity.

**From original words to physical tensor states.** In a lattice \(L_0\) of rank \(d\) containing every original first, take independent words of lengths at most \(T\), with \(\sqrt\mu\le T\le\Phi\sqrt\mu\) and \(\Phi=\operatorname{poly}_r(N)\). Scale their orthogonal Gram--Schmidt vectors to rational multiples of lengths in \([24,25]\sqrt d\,T\). Round each target independently by nearest plane, rounding each coefficient up or down with its original mean. For the error matrix \(E\) and unit \(u,v\), the conditional mean-zero errors in \(u^\mathsf TEv\) have squared coefficient sum at most \(T^2\) by orthogonality. The subgaussian tail at \(4\sqrt d\,T\) is at most \(2e^{-8d}\). Two \(1/4\)-nets of size \(9^d\) then give \(\|E\|\le8\sqrt d\,T\) with probability above \(0.94\). Retry until the original column Gram verifies singular values of \(B\) in \([16,34]\sqrt d\,T\). Rational coins and the certificate take expected polynomial bit time after frame acquisition. Gaussian-subfield rounding gives the same order on a quarter-turn-stable \(L_0\). [Frame acquisition](../RELEVANT_AGREEMENT_CLOSURE.md#a-quantitative-derivation-bound-independent-of-metric-height) · [Stochastic frame rounding](../TIGHT_ORBIT_READINGS.md#optional-stochastic-nearest-plane-refinement)

For \(H\ge1\) integral set \(\Lambda=2HB\mathbb Z^d\), \(I=[L_0:\Lambda]\). Centering one representative per nonzero Smith class fixes every first, and reduction modulo \(\Lambda\) erases the label. The clean uniform source therefore has first probability \(m_1/(I-1)\) for \(m_1\) first words. Determinants give \(I/I_{\rm old}\le[68/(7\sqrt d)]^d\) against the previous nearest-plane frame with least singular value \(3.5dT\), at the same \(H,T,L_0\).

More generally let a clean source and its inverse prepare any finite law \(p_x\) on nonzero original words. Put \(v_x=x/\|x\|\), \(z_x=(v_x-iUv_x)/\sqrt2\) in physical coordinates. At \(h\ge2\) a normalized tag \(\Phi_h(x)\) symmetrizes \(h\) copies of \(z_x\) and \(h-2\) copies of \(\bar z_x\), then appends two copies of \(\bar z_x\). The two chiralities are orthogonal. A coherent uniform shuffle prepares this symmetric component. Its slot pattern can be erased by reading the orthogonal chiralities, and the first \(2h-2\) registers have negative quarter-turn eigenvalue. The complete tags have pair inner products \(|\langle z_x,z_y\rangle|^{2h}\). Append the tag and undo the word source. On the zero flag its mean has squared norm \(Z=\operatorname{tr}(M_h^2)\), with \(M_h=\sum_x p_x|z_x^{\otimes h}\rangle\langle z_x^{\otimes h}|\). Since \(M_h\) has trace one on a space of dimension \(D_h=\binom{N/2+h-1}{h}\), \(Z\ge1/D_h\). Fixed-point amplification prepares the normalized mean to error \(\epsilon\) with \(O(\sqrt{D_h}\log(2/\epsilon))\) source and inverse calls. At logarithmic \(h\) this is quasipolynomial. For a unit first \(u\), the squared overlap with its tag is \((\mathbb E\|\operatorname{proj}_{\operatorname{span}(u,Uu)}v_x\|^{2h})^2/Z\). The large-degree word reader above has a separate degree and overlap requirement. [Fixed-point amplification](https://doi.org/10.1103/PhysRevLett.113.210501)

A short full Gaussian dual basis gives a polynomial-side box covering the firsts. On its Gaussian-primitive words, Möbius inversion and interval power sums evaluate the polynomial of \(T=\sum_x p(q(x))x^{\otimes k}\) in \(N^{O(\deg p)}\operatorname{poly}(N,k,K,\beta)\) work at the required precision, with box radius \(K\). In physical complex dimension \(d\), write \(D_j=\binom{d+j-1}{j}\). On the complex unit sphere the second and fourth moments are \(\|T\|^2/D_k\) and \(\|\operatorname{Sym}(T\otimes T)\|^2/D_{2k}\). Uniform coordinate phases of order greater than \(2k\) and Jacobi quadrature on the successive squared coordinate fractions integrate these moments exactly. These identities bound the relative second moment of the squared evaluator by \(C=D_k^2/D_{2k}\le\min(D_k,\binom{2k}{k})\). For nonzero \(T\), estimate its normalization with \(O(C\log(1/\delta))\) probes, clip the evaluator and reverse the quadrature isometry in \(\widetilde O(\sqrt C/\epsilon)\) loading calls at vector error \(\epsilon\). The same bound on every bank combination lets \(O(Cb^2)\) probes per confidence group estimate the Gram of \(b\) evaluators to constant relative accuracy. Whitening gives a density between \(P/(9a)\) and \(9P/a\) to the chosen accuracy, for span projector \(P\) of rank \(a>0\). Reference-register tomography estimates the best acceptance of a supplied bounded original-word reader on this span. [Gaussian quadrature](https://dlmf.nist.gov/3.5#v) · [Short integral readings](../TIGHT_ORBIT_READINGS.md)

Every positive rational Gram \(G\) also admits a product box of **distinct original words** covering every word through the incumbent. After clearing grade denominators, the one-extra-coordinate reduction has integer kernel generator \(v=(1,w)\) and a unitriangular integer section \(x\mapsto Ux\). On the section use \(h(x)=T^2(\|x\|^2-(w\cdot x)^2/\|v\|^2)\). For each rational polynomial \(p\), exact two-address moments prepare the perpendicular powers and detect zero. A map with singular values in \([1-\delta,1+\delta]\), \(\delta\le1/(100k_{\max})\), transfers them to the original metric with constant joint success. Thus the nonzero tensor \(\sum_x p(h(x))(G^{1/2}Ux)^{\otimes k}\) can be normalized and prepared, with its inverse, in polynomial work in the numerical \(k\le k_{\max},\deg p\), the written bits and \(\log(1/\epsilon)\). For each integer threshold through the incumbent, \(h\) separates the original grades on either side by a constant gap. A Chebyshev filter and signed prefix sums recover a shortest word at degree \(O(\sqrt{C_0}\log(C_0|\mathcal X|))\), where \(C_0\) bounds the whole box grade and exceeds the incumbent by at least one. This is a numerical parameter. At degree \(16N\) the unmodified box on a cubic input can give all shortest-word planes together weight at most \(2^{2-16N}\). A newly aligned transfer folds \(d=\lfloor(N-1)/3\rfloor\) long orthogonal coordinates in expected polynomial bit setup. Independent nearest-integer corrections retain every nonzero capped word and remove the entire tail alphabet. Uniform shortest-word probability gains its exact size relative to that transfer's own full box. One-coordinate floor moments prepare the folded physical tensor at the same degree and precision cost. With an isometric dyadic marking, reserving \(t\ge r\) rational dimensions before choosing the tail retains at least \(\eta/(2-\eta)\) of every capped word’s rotations at tail budget \((1-\eta/2)B\), where \(\eta=t/(4N)\). On integral unimodular inputs the tail can still have rank \(\max(0,\lfloor(N-t-2)/2\rfloor)\). For product geometric weights on this aligned chart, two raw moment counters and unary floor sums price the original squared length after the correction. A certified mean below an integer threshold yields a shorter original word by prefix bisection. For successive corrections, exact moments pay for the attained period table. A digital trial can instead sample the degree-\(h\) bank's leverage weights and evaluate the corrections on the sampled word. It finds a verified improvement in expected \(O((h+1)/\eta)\) trials when some polynomial-square law in that bank succeeds with probability \(\eta\). [Physical preparation and the grade gap](../research-audits/dyadic-single-row/DIAGONAL_LOW_RANK_MINIMIZATION.md) · [Grid moment contraction](../research-audits/global-unconditional-audit-2026-12-06/GRID_IMAGE_AND_MOMENT_CONTRACTION.md)

The centered Smith-class source supports a sampled low-degree optimization that returns an original word. On the real symmetric degree-\(h\) space of \(L_0\) put \(t_x=v_x^{\otimes h}\), \(M=\mathbb E\,t_xt_x^*\). For \(1\le h\le H\),
\[
 M\succeq \gamma_h I,\qquad \gamma_h=\frac{(h!)^2}{2(6Hd)^{2h}}.
\]
Indeed a unit symmetric tensor has an entry of magnitude at least \((16\sqrt d\,T)^h/d^{h/2}\) on the columns of \(B\). Its \(h\)-fold finite difference is \(h!\) times this entry. Column translations permute the Smith classes and wrap with probability at most \(h/(2H)\), including repeated directions. Cauchy--Schwarz on the \(2^h\) vertices and the source radius \(R=34HdT\) give the stated floor. Zero contributes nothing before normalization.

For each sampled word let \(D(x)\) be a verified nonzero original word of no greater grade, for instance a shortest word on its saturated Gaussian line. Put \(C_D=\mathbb E[q(D(x))t_xt_x^*]\) and \(\ell=T^2/\Phi^2\). Bounded sample entries estimate \(M\) and \(C_D/R^2\) in operator norm to \(O(\epsilon\ell\gamma_h/R^2)\). Generalized eigenvalue minimization then estimates the least Rayleigh quotient \(\lambda_D\) to \(O(\epsilon\ell)\). For its computed unit vector \(a\), accept fresh samples with probability \(|a^*t_x|^2\). The acceptance is at least \(\gamma_h\), and the conditional mean grade gives a verified word of grade \(\le\lambda_D+2\epsilon\ell\) with bounded error by choosing the estimation constants and repeating \(O(R^2/(\epsilon\ell\gamma_h))\) trials. For \(H=O(\log N)\) and inverse-quasipolynomial \(\epsilon\), sample counts, matrix dimension and original plane solves fit quasipolynomial time after frame setup. A shortest word follows when this upper bound lies below the next original grade. For \(d\asymp N\) the small feature space can still give an exponentially small first probability: for any unit program, an event of uniform mass \(p\) has conditional mass at most \(p/\gamma_h\), while \(I\ge(32H\sqrt d)^d\) and \(m_1\le3^d\). This last estimate concerns the literal first-word event in this source. [Polynomial Rayleigh search on original words](../research-audits/dyadic-single-row/PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md)

The same period permits arithmetic conditioning before minimum-finding. For each supplied bank, let \(P\) collect orthogonal projections after original isometries onto correction lattices' spans, and \(V\) be the product of their closed Voronoi cells. Cache an inverse image of one shortest word of each correction lattice. Unless a cached word is first, every first \(f\) satisfies \(Pf\in V\) by comparison with its nonzero translates. Starting at \(K=L_0\), replace \(K\) by \((K\cap P^{-1}\operatorname{span}_{\mathbb Z}(PK\cap V))+\Lambda\). Each strict change at least halves \([K:\Lambda]\). Restart the bank scan after each change. For a bank of image and correction ranks at most \(k\), its test costs \((k+1)^{O(k+1)}\) times polynomial input size, in at most \(1+\lfloor\log_2 I\rfloor\) scans. Smith form prepares the final nonzero classes directly. Comparing their original minimum with the cache takes \(O(\sqrt{[K:\Lambda]})\) minimum-finding queries at constant confidence, including the cache alone when \(K=\Lambda\). The covariance floor above applies to the unconditioned source. [Joint Voronoi subgroups](../research-audits/dyadic-single-row/ACQUIRING_THE_SUBGROUP_OF_JOINT_VORONOI_PROJECTIONS_OF_SHORTEST_WORDS.md) · [Iterating integer reading hulls](../research-audits/dyadic-single-row/ITERATED_LOW_RANK_READING_HULLS_AT_BINARY_HEIGHT.md)


## 19K. Connected supports, acquired banks and an original-grade cutoff

A different original-word search uses the connected parts of a shortest word in a sparse comparison metric. Its arithmetic data can be acquired before the word is known. The resulting budget test selects one cutoff and makes one final section search, returning either the exact original minimum and all ties or an empty nonzero ball through that cutoff. A small affordable budget is still a measured condition on the source.

Let the original lattice have a written finite-index packet envelope \(L\subset P=\bigoplus_{i<N}P_i\), with quotient \(H=P/L\), map \(\phi:P\to H\), and packet ordinary ranks at most \(f\). Here \(N\) counts packets. Let \(q\) be the original squared form and acquire a positive rational comparison form \(g\), positive rational packet forms \(h_i\), and rational constants satisfying
\[
 g\preceq q\preceq\kappa g,\qquad
 g(x)\ge\lambda\sum_i h_i(x_i),\qquad
 h_i(y)\ge m_0>0\quad(0\ne y\in P_i),\qquad
 \eta=\lambda m_0>0,\quad\kappa\ge1. \tag{47.231}
\]
All comparisons and packet lower bounds must be verified and their acquisition priced. Join two packets when their cross block in \(g\) is nonzero, and let \(\Delta\) be the graph's maximum degree. The original form \(q\) may be dense. A verified nonzero incumbent supplies \(U\ge\mu=\min_{0\ne x\in L}q(x)>0\).

Fix written integer search budgets \(0\le s_0\le N\) and \(c_0\ge0\). Enumerate every connected candidate support \(S\) of size at most \(s_0\). Write \(P^T\) for the packets supported on \(T\), and \(N[S]\) for the closed graph neighborhood. Integer normal forms and exact ordinary CVP acquire
\[
 \begin{aligned}
 M_S&=\{z\in P^S:\phi(z)\in\phi(P^{[N]\setminus N[S]})\},\\
 A_S(t)&=\langle\phi(z):z\in M_S,\ g(z)\le t\rangle,
                         \qquad 0\le t\le U .
 \end{aligned} \tag{47.232}
\]
These are actual source groups. One closest-to-zero representative of each coset modulo \(2M_S\) supplies all their jump grades at once. For a vector \(y\) and a different chosen representative \(z\) in its parity class, strict convexity makes \(g((y+z)/2)<g(y)\); induction using \(y=2((y+z)/2)-z\) proves the generation assertion. Preprocessing is performed once per candidate support, including every false candidate. [Connected-support theorem](../research-audits/dyadic-single-row/CONNECTED_SUPPORT_COMPONENTS_OF_AN_ORIGINAL_SHORTEST_WORD.md)

**Why bank orders bound the number of components.** Suppose the active groups contain every component syndrome of an original first. Partition their supports into banks whose generated subgroups \(H_B\) have internal direct sum. The first's connected components are disjoint and \(g\)-orthogonal; every component on \(S\) belongs to \(M_S\). Within a bank their syndromes sum to zero. Put \(m_B=1+\lfloor\log_2|H_B|\rfloor\). If an occupied bank has at most \(m_B\) components, their whole sum is an original nonzero word. Otherwise two subsets of its \(m_B\) cheapest components have equal syndromes. Their signed difference is an original nonzero word. If that bank contains \(c_B\) components of total surrogate cost \(T_B\), either construction has surrogate cost at most \(m_BT_B/c_B\). Original minimality and (47.231) therefore give
\[
 c_B\le\frac{\kappa m_BT_B}{\mu},\qquad
 c=\sum_Bc_B\le
       \left\lfloor\kappa\max_B
                    (1+\lfloor\log_2|H_B|\rfloor)\right\rfloor .
                                                        \tag{47.233}
\]
The last step uses \(\sum_BT_B=g(x)\le\mu\). This protects firsts; it does not bound the components of every word in a larger ball.

The bank partition need not be supplied. List generators of the active groups, retaining each generator's support label, and compute the canonical column HNF of their full relation lattice. Join coordinates appearing together in an HNF column, and join all generators belonging to one prescribed group. Graph components give the unique finest admissible bank partition; zero groups remain singleton banks. Indeed a coordinate split is independent exactly when every relation splits across it, which is equivalent to zero cross entries in the canonical HNF. The mandatory edges impose the unsplittable-group constraint. Every other admissible partition coarsens this one, so its maximum bank order cannot be smaller. This costs polynomial time in the complete written group data, with no group-element enumeration or integer factorization. It applies the earlier [relation-HNF decomposition](../research-audits/dyadic-single-row/CENTERED_CLASS_COMPONENTS_FOR_A_PRESCRIBED_PROFILE.md) to grouped generators. [Finest-bank proof](../research-audits/global-unconditional-audit-2026-12-06/FINEST_DIRECT_SUM_BANKS_FOR_CONNECTED_SUPPORT_SEARCH.md)

**Acquire the largest affordable original grade.** Clear both rational forms in a basis of \(P\) to obtain \(q(P),g(P)\subset\delta\mathbb Z\), with \(\delta>0\). At \(t=k\delta\le U\), set
\[
 \begin{aligned}
 s(t)&=\min\{N,\lfloor t/\eta\rfloor\},\\
 M(t)&=\max_{B\text{ in the finest active partition}}
                    \left|\sum_{S\in B}A_S(t)\right|,\\
 c(t)&=\min\{s(t),\lfloor\kappa(1+\lfloor\log_2M(t)\rfloor)\rfloor\},\\
 \mathcal P(t)&:\quad s(t)\le s_0\ \text{and}\ c(t)\le c_0.
 \end{aligned} \tag{47.234}
\]
The active supports have size at most \(s(t)\). Reject \(s(t)>s_0\) before forming them; do not truncate an unsupported allowance to \(s_0\). If \(s(t)=0\), set \(c(t)=0\) and accept. Otherwise zero groups have order one, so the maximum is defined.

This predicate is downward closed. Restrict a larger-grade direct partition to the smaller active family and smaller through-grade groups. It stays direct and each bank order decreases. The finest smaller partition can only improve its maximum order, so \(M(t)\), and hence \(c(t)\), are nondecreasing. Exact integer bisection on \(0\le k\le\lfloor U/\delta\rfloor\) finds the largest passing \(t_*\) in logarithmically many queries. These use stored jump grades and HNF only. The graph, candidate lattices and preprocessing remain fixed; there is no SVP or CVP inside the bisection.

At \(t_*\), enumerate unions of at most \(c(t_*)\) connected sets of total size at most \(s(t_*)\). For each union \(T\), compute the actual saturated section \(L\cap\operatorname{span}_{\mathbb Q}P^T\), skip rank zero, and solve nonzero SVP in the original \(q\). Let \(b\) be the least returned squared length, or infinity. Then
\[
 b\le t_*\ \Longleftrightarrow\ \mu\le t_*;
 \qquad b\le t_*\ \Longrightarrow\ b=\mu.                 \tag{47.235}
\]
If \(\mu\le t_*\), every first has support at most \(s(t_*)\), its component syndromes lie in the active groups, and (47.233) bounds its component count. Its entire support is searched. Thus a positive outcome gives the global minimum; modulo-three section CVPs list every tie, followed by original-coordinate restoration and deduplication. Otherwise the nonzero original ball \(q\le t_*\) is empty. A returned word above \(t_*\) is only a possible incumbent improvement, not a minimum certificate. In particular \(t_*=0\) is handled directly. If the budget test passes at the unknown original grade \(\mu\), this one final search necessarily succeeds, without supplying \(\mu\) to the algorithm.

The complete preprocessing and final search cost, with a fixed exponent on the original input length \(\beta\), is
\[
 2^{O((1+c_0)\log(2N)+s_0\log(2+\Delta)+fs_0)}
                     \operatorname{poly}(\beta),            \tag{47.236}
\]
in addition to the separately priced chart, comparison, packet bounds and incumbent. Polynomial HNF and bisection costs are absorbed; all false supports and sections are included. Preprocessing still pays \(s_0\), even when the final allowance is smaller. Explicit tie output pays its output size. These operations are deterministic on correct written inputs; bounded-error upstream acquisitions retain their complete-output confidence and amplification costs.

The [largest-passing-grade architecture](../research-audits/dyadic-single-row/ACQUIRING_DIGIT_TREES_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md) and [first-only section terminal](../research-audits/dyadic-single-row/INTEGRAL_MASKS_CERTIFYING_SPARSE_FIRST_WORDS.md) are prior. The addition is the monotone budget built from once-acquired component groups and their finest banks. It removes a guessed partition and favorable cutoff, not the need for a useful packet chart, sparse comparison or affordable support and component bounds. It is a homogeneous search, with no new affine-CVP or universal practical-recovery claim. [Parametric proof and cost ledger](../research-audits/global-unconditional-audit-2026-12-06/SELF_CERTIFYING_PARAMETRIC_BANK_CUTOFFS_FOR_ORIGINAL_SHORTEST_WORDS.md)

## 19L. Exact compatibility across physical sections

### Choosing coefficient blocks and solving in the physical metric

There are two indices one can compute before searching a proposed section. In a field frame, expand the original lattice over a lower dyadic field \(F\). The mark cycles its coefficient blocks, so they all project to the same module \(P\). The index of the original lattice in their product \(P O_K\) counts the missing residue classes. Over **all** field frames at fixed native rank, its minimum is the least norm of an integral ideal representing the Steinitz class of the input modulo classes extended from \(F\). A bounded-error quantum test finds an attaining frame through numerical index \(X\) in \(X^{O_r(1)}\operatorname{poly}(\beta)\) time. The transported Gram can still couple the blocks. For dyadic degree \(n\ge4\), take \(O_K\) with weight \(\lvert t+\zeta\rvert^2\), for even \(t\ge2\). The least coefficient index is one. Requiring the two half-field arms to be orthogonal raises the least index to exactly \(t^n+1\). [All fixed native ranks](../research-audits/dyadic-single-row/LEAST_RELATIVE_GLUE_IN_ALL_FRAMES_AND_EXACT_SEARCH_ON_BALANCED_SPLITS.md) · [Unary orthogonality example](../research-audits/dyadic-single-row/LEAST_HALF_FIELD_COEFFICIENT_GLUE_UNDER_A_NATIVE_SCALAR_CHANGE.md)

For a physical orthogonal split into two lower-field spaces \(W,W^\perp\), the relevant index is \(j=[L:(L\cap W)\perp(L\cap W^\perp)]\). In each of its \(j\) cosets, subtract an attained representative and project the target. The two lower closest-vector problems are now independent in the original metric. An input algorithm searches for a balanced tree of such splits and charges the **product of the actual indices along each path**. If every path has product at most \(Y\) and ends at field degree at most \(d_0\), it returns an exact closest or shortest word in \(Y^{O_r(1)}2^{O_r(\log^2(2n)+d_0)}\operatorname{poly}(\beta)\) time, with bounded error. The algorithm also tests the availability of such a tree. An integral unimodular source of squared minimum \(\mu\) can force a path product of at least \(2^{\mu/4}\) before its ordinary dimension falls to \(\mu/2\). [Balanced tree search and its original-word decoder](../research-audits/dyadic-single-row/LEAST_RELATIVE_GLUE_IN_ALL_FRAMES_AND_EXACT_SEARCH_ON_BALANCED_SPLITS.md)

On canonical self-dual unary ideals of squared minimum \(\mu\ge cn\) in the large relative classes, a single half-field projection admits at least \(n^{n/16-o(n)}\) common nonzero integer readings that pass every one of \(\exp(O(\log^2 n))\) positive semidefinite price tests at \(\mu\), when each price has rotation-averaged pullback bounded by the original form. At most \(3^n\) readings can come from original words through \(\mu\). Two independent multiplier readings in affine flats of dimension \(t\) locate the same word in an original section of rank at most \(2t+1\). For a polynomial-size multiplier bank, infeasible diagonal price tests can learn a passing union of \(k\) unknown flats in quasipolynomial time when \(k(t+1)=O(\log n)\). Each failed test supplies at most \(n/2+1\) tuples to branch on. On the high-minimum inputs above, at least \(2^{n/2}-k2^t-1\) nonzero Boolean labels outside the flats still pass every such diagonal price at the minimum. [Line covolumes and simultaneous projected prices](../research-audits/dyadic-single-row/ORTHOGONAL_LINE_LABEL_RANK.md)

### When different residue classes have the same physical cost

In a written rational orthogonal split, integer normal forms acquire the projected arm lattices $P_i$, their pure direction lattices $D_i$, and the two maps $P_i/D_i\simeq H$ to the common label group. Each compatible label specifies one coset in each arm. The sum of its two closest-vector costs is the exact cost in the original lattice at that label. Suppose $H$ has a verified basis of $N$ binary coordinates. Smith form lifts that common basis to active integral basis vectors on each arm. Test signed pair exchanges against the actual projected lattice, pure direction lattice, Gram matrix and target, retaining only verified cost-preserving affine maps with the required label action. A passing exchange can change the two exchanged label bits by a common offset. Along a forest of passing exchanges, aligning these offsets makes each exchange a plain transposition. The cost on that arm then depends only on the count of ones in each connected block. The two arms may group the coordinates differently. For a block partition $\Pi_i$ let $K_i=\prod_{A\in\Pi_i}(|A|+1)$. One actual lower closest-vector computation in $D_i$ for each histogram fills its table of costs.

To match two table entries, make one vertex for each block and prescribe its degree to be the required count. A coordinate whose two fixed offsets agree contributes an optional edge between its two blocks. When the offsets differ, give the coordinate its own vertex of degree one, linked to both blocks. A subgraph with the prescribed degrees recovers one common binary label. Reduction to general perfect matching therefore solves each of the $K_1K_2$ compatibility tests in polynomial time. Transport the minimizing arm words independently to the selected label and join them in the original lattice. One exact closest word costs $K_1+K_2$ lower closest-vector calls and $K_1K_2\operatorname{poly}(\beta)$ additional bit operations, including unsuccessful tests and the verified symmetry acquisition. The lower calls retain their actual metrics, dimensions and target heights.

For homogeneous shortest-vector search, use zero offsets and omit the all-zero histogram pair from the ordinary minimum. Its nonzero alternative has price $\min(\mu(D_1),\mu(D_2))$, ignoring zero-rank arms and taking zero on the other arm; this adds at most two pure-arm shortest-vector calls. Every other compatible label forces a nonzero original word. All ties can also be listed by conditional matching and complete lower-fiber lists, with their output multiplicity charged separately. For example, with $x\equiv y\bmod 2$ on two cyclotomic tracks, crossing partitions into $k\asymp\log n$ rows and columns take $\exp(O(\log^2 n))$ tests, even in a presentation where the common arm-preserving permutations have $\exp(\Theta(\log^3 n))$ label orbits. [Binary histogram matching](../research-audits/dyadic-single-row/MATCHING_CROSSING_BINARY_HISTOGRAMS_ON_ORIGINAL_AFFINE_FIBERS.md)

Even the full affine symmetry group of the total cost can leave exponentially many distinct classes at the optimum. In dyadic degree $n\ge8$, put $c=2n+1+\zeta-\zeta^{-1}$ and take the ideal $cO_K$ with squared weight $1/(c\bar c)$. Division by $c$ gives the coefficient cube. At the center with every normalized coordinate equal to $1/2$, all $2^n$ binary words are closest. They give distinct labels on the orthogonal half-field split. The symmetries of the total cost that are affine on its finite label group leave at least $2^n/(8n^2)$ orbits among these labels. Indeed the period lattice separates the short basis steps enough that their costs and second differences lift any such symmetry to a physical isometry preserving the period. Its shortest axes have two disjoint cycles as their graph of nonzero pairings, which bounds its linear isometry group by $8n^2$. Rounding in the normalized cube still returns one closest word in polynomial time. This example specifies the limit of listing orbits in a particular split. [A complete calculation of the closest-label orbits](../research-audits/dyadic-single-row/EXPONENTIALLY_MANY_CLOSEST_LABEL_ORBITS_FOR_THE_TOTAL_GLUE_PRICE.md)

For homogeneous search a different test uses only integral differences. Over $\mathbb Q$ or a dyadic CM field $F$ of degree $f$, acquire a finite bank of nonzero field-rank-one maps $D_e$ and verify that each sends the original lattice into itself. At any first $x$, either $D_ex=0$ or $q(D_ex)\ge q(x)$. Let the kernel-defining functionals span dimension $k$ over $F$, and let their common kernel have ordinary dimension $d_0$. Determinant identities supply a distribution on bases of those functionals with rational inclusion probabilities $p_e$. If a written integer $b\ge0$ satisfies $\sum_e p_eD_e^{t}GD_e\preceq bG$, every first has at most $b$ nonzero differences in some basis. Exact conditional expectations and rational convex combinations acquire a common polynomial-size family of bases with these marginals, without enumerating all bases.

On a passing test, set $j=\min(b,k)$. From each retained basis delete every $j$-element choice of functionals, intersect the remaining kernels with the original lattice by integer normal forms, and solve exact shortest-vector problems in the nonzero-rank sections. Their ordinary dimension is $d_0+fj$. Every original first lies in one of these sections. The deterministic cost is $\binom{k}{j}2^{O(d_0+fj)}\operatorname{poly}(\text{written bits})$, including failed sections and the finite family, after charging acquisition of the chart and maps. Complete ties use the same section method with their output costs retained. The accompanying proof also bounds the spectral budget below in terms of the original primal and dual minima. Thus the test supplies exact original search when the measured section count and dimensions are affordable; it does not supply affordable maps or sections on every original Gram. [Shortest words from integral differences](../research-audits/dyadic-single-row/SHORTEST_WORDS_FROM_BASES_OF_INTEGRAL_DIFFERENCE_MAPS.md)

### Smith-width certificates with six states

Let $P_i:L\to A_i=P_i(L)$, $1\le i\le m$, be written block maps, with positive forms $h_i$, targets $t_i=P_i z$, and additive residue maps $\phi_i$ whose sum is the actual matrix reading. Include all cyclic-wrap twists. Over the dyadic chain ring $O_F/(\pi^a)$, with $[F:\mathbb Q]=f$, certify a Smith-width bound $w_i$ for **every** element of $\phi_i(A_i)$ and a nonnegative nonzero-image cost $h_i(y-t_i)\ge E_i$ whenever $\phi_i(y)\ne0$. Verify the original metric comparison $\sum_i\lambda_i h_i(P_i x-t_i)\le q(x-z)$ with nonnegative weights.

Width greater than $k$ requires active blocks with total width credits at least $K=k+1$. Minimize their summed costs $\lambda_iE_i$, capping accumulated credits at $K$. The resulting lower bound $R_K$ is computed on $K+1$ states in $O(m(K+1))$ rational operations. Over a written bounded admissible weight polytope, shortest-path potentials give an exact rational LP. The strict inequality $R_K>B$ certifies width at most $k$ throughout the closed original cap; equality does not suffice. Ignoring additional source gluing only weakens this sufficient certificate. See [the Smith-width proof](../research-audits/global-unconditional-audit-2026-12-06/SMITH_WIDTH_CERTIFICATES_WITHOUT_ENUMERATING_RESIDUE_TABLES.md).

For $O_F$-linear maps on unary fractional-ideal blocks, local generation and Smith arithmetic acquire the entire-image width. At an affine target, a kernel $\pi^{b_i}A_i$ permits acquisition of $E_i$ by $b_i$ ordinary rank-$f$ CVPs, costing $b_i2^{O(f)}\operatorname{poly}(\mathrm{bits})$. These calls remain charged.

In the [same-input example](../research-audits/dyadic-single-row/FINITE_SMITH_WIDTH_AND_NATIVE_PROJECTED_BALLS.md#a-separation-on-the-same-input-reading-and-first-shell), $w_i\le4$, $E_i=E$, and $\lambda_i=7/8$. Width five requires two active blocks, costing $7E/4>E$. For $k=4$ the graph has six states, compared with $2^{50}$ syndrome states in the specified earlier recurrence. This is an exact certificate-cost comparison, not a benchmark. Recovering words and all ties still requires the separately paid original terminal; precision two alone does not meet the complete original ideal-ball radius gate.

## 19M. Logarithmic-radius lists from hidden integral embeddings

### Recovering useful readings without their original chart

A sufficiently dense integral embedding gives a logarithmic normalized radius for complete affine search. Write $d=rn$, $g=(\det G)^{1/d}$, and fix $r,C,b$. Suppose there exists a full-column-rank integer matrix $A$ on the original lattice such that $a A^tA\preceq G$ and $g\le C a$ for some $a>0$. The number of rows can exceed $d$, and the embedding may change the action of the cyclotomic mark. From $G,J$ and the original integral basis, the algorithm lists **all** words through squared cap $B\le b\,g\lceil\log_2(2n)\rceil$ at any rational center in bounded-error $2^{O_{r,C,b}(\log^2(2n))}\operatorname{poly}_r(\beta)$ time. The algorithm uses neither $a$ nor $A$.

Choose any $d$ independent rows of $A$ in the proof. Each is an original dual vector of squared length at most $1/a$. The least canonical term of the dual has dimension $s\ge n$ because its rational span is stable under the mark. Its covolume is the covolume of the complementary original lattice section divided by the covolume of the original lattice. The section's squared covolume is at least $a^{d-s}$ by the nonzero integral minors of $A$ on a section basis. Thus $s_1(L^\vee)\ge a^{-1}(a/g)^{d/s}$. A single complete dual ball at a rational radius squared between $C/g$ and $2C/g$ contains the hidden rows and lies within a fixed multiple of the least dual slope.

For an arbitrary residual $v=x-z$, sum each hidden row's squared readings over its $n$ rotations. The total over the $d$ rows is at most $nq(v)/a$. Sorted by cost, their $j$-th greedy choice independent over $K$ occurs by position $n(j-1)+1$. Hence some $r$ rows have independent orbits with combined squared cost at most $q(v)/a$. Try every $K$-independent $r$-tuple from the acquired dual ball. Round its rotated readings of $z$ to integers. For the tuple covering $x$, the integer displacement from those rounded readings has $\ell_1$ norm at most $4B/a$. Enumerating signed coordinate steps up to the computed allowance, inverting the full score matrix, and checking membership and cost in $G$ recovers every occupant. Different occupants can use different tuples.

There is also a certificate that can be checked on the returned rows. For each retained square score matrix $P$, form the integer matrix $P^tP$. Seek rational weights $p_P\ge0$ of sum one and a rational $T$ with
\[
                   \sum_P p_P P^tP\preceq T G.
\]
For the hidden-embedding class, the greedy proof works for any positive semidefinite test matrix $X$ normalized by $\operatorname{tr}(GX)=1$. The total hidden-row cost, now measured by trace against $X$, is at most $n/a$. Hence some tuple has $\operatorname{tr}(P^tP X)\le1/a$. Finite-dimensional minimax gives a mixture at price $1/a$. With $R_0$ the rational squared dual radius used above, the price $(1+\epsilon)R_0$ allows a rational certificate at any fixed $\epsilon>0$. For completeness, one may find the weights by rational semidefinite separation on the simplex. Mixing a feasible point at $R_0$ with a sufficiently small positive uniform weight gives a relative interior ball at the larger price. Its log inverse radius is polynomial in the written matrices and $\log(2+1/\epsilon)$, by bounding each $P^tP$ against a rational multiple of $G$. A singleton menu needs just the matrix comparison.

Once the weights and matrix inequality pass exact rational checks, the same list computation works for every center and cap on that input. Each residual $v$ has at least one tuple with $\|Pv\|^2\le Tq(v)$, and the original score enumeration uses at most $(2d+1)^{\lfloor4TB\rfloor}$ score trials per tuple, with polynomial written-bit work per trial. This certificate can be accepted on a partial dual list. The cost of discovering the rows and the squared budget $TB$ still determine the running time. [Complete affine readout from a verified menu](../research-audits/dyadic-single-row/COMPATIBLE_BLOCK_SHAPES_AND_COMPLETE_AFFINE_LABEL_READOUT.md)

Consecutive Fourier checks at a single polynomial-size split prime give examples with $\mu/g=\Theta(\log n)$. A window of $k$ consecutive zero readings excludes nonzero coefficient support of size at most $k$ modulo the prime by a Vandermonde determinant. Conversely, more sparse binary words than possible check values force a nonzero difference of squared cost $O(k)$ when $k\asymp\log n$. The input algorithm works in an arbitrary supplied basis and needs no locations of these checks. A general presentation as an integral section can have arbitrarily large determinant scale relative to its lower metric bound. The theorem requires a fixed upper bound on that ratio. In particular each nonzero row already implies $g\,\mu(L^\vee)\le C$. [Hidden ordinary embeddings and growing affine balls](../research-audits/dyadic-single-row/HIDDEN_ORDINARY_CUBE_ENVELOPES_AND_LOGARITHMIC_AFFINE_BALLS.md)

The logarithmic radius is sharp for a uniform guarantee that explicitly lists all occupants. Already the ordinary cube contains $\binom{n}{j}$ binary vectors of weight $j$. Taking $j=\min(\lfloor B\rfloor,\lfloor\sqrt n\rfloor)$ gives $2^{\omega(\log^2 n)}$ outputs when $B/\log n$ tends to infinity. Finding one shortest word has a different output requirement. [Earlier output-size bound](../research-audits/dyadic-single-row/A_UNIFORM_GROWING_AFFINE_IDEAL_RADIUS_IN_QUASIPOLYNOMIAL_TIME.md)

An extension permits competing field-valued readings with distinct metrics on their actual image lattices. A regularized covariance argument acquires the useful directions from one complete original dual ball. On the resulting finite menu the algorithm can verify a common bound by solving for weights and invariant block metrics. Once the bound is verified it certifies the full affine search directly. [Field-valued readings](../research-audits/dyadic-single-row/ACQUIRING_HIDDEN_FIELD_READINGS_FROM_ONE_ORIGINAL_DUAL_BALL.md) · [Verified block prices and affine readout](../research-audits/dyadic-single-row/COMPATIBLE_BLOCK_SHAPES_AND_COMPLETE_AFFINE_LABEL_READOUT.md)

## 19N. Ordinary readings and the cost of their integral fibers

The original physical metric can still be used after ordinary linear readings destroy the cyclotomic action on a fiber. Let \(H\) be its integral difference lattice in a supplied integral marked parent \(L\), and let \(D=\det\operatorname{Gram}(H)\). At any rational center and fixed squared cap \(C\ge1\), the complete list in \(H\) is obtained by filtering a parent list. Every through-\(C\) ball in \(H^\#\) requires at most \(D\) such lists, since \(H^\#/H\) has exactly \(D\) elements. For a general written integral lattice \(H\) in the same rational space these costs acquire the factor \(b=[H:H\cap L]\). On a unimodular parent, imposing \(k\) polynomial-norm ordinary rows gives \(D\le d^{O(k)}\) by saturation of their span and Hadamard's inequality. Thus the fiber can have almost the full ordinary dimension while \(O(\log n)\) readings still have a quasipolynomial total determinant budget.

At each step choose a primitive dual vector \(v\) of squared norm less than \(1/2\) and replace the current lattice by the kernel of its integer reading. This multiplies the Gram determinant by \(\|v\|^2\). The final kernel \(K\) has dual minimum squared at least \(1/2\), and the removed metric quotient \(Q=H/K\) has rank at most \(\log_2D\). Shifted Gaussian mass bounds on the \(D\) or fewer cosets of \(K\) give the finite Fourier decoder on this ordinary kernel. Exact closest-vector computations in \(Q\), followed by Gaussian lifts in \(K\), approximate CVP at all targets and all successive minima. With a complete parent affine list at squared cap \(C\ge1\), and \(m=\operatorname{rank}_{\mathbb Z}H\), the length factor is
\[
 O\!\left(1+\sqrt{m/C}\,[\log(2m)+\sqrt{\log(2D)}]+m/C\right).
\]
On the joint completeness event the list includes all ties through \(C\), and each distance or successive minimum of square at most \(C\) is attained exactly. The bounded-error quantum calculation costs
\[
 (2bD)^{O(1)}\,2^{O_{r,C}(\log^2(2n))}\operatorname{poly}_r(\beta).
\]
[Gaussian approximation on ordinary integral sections](../research-audits/dyadic-single-row/GAUSSIAN_APPROXIMATION_ON_UNMARKED_INTEGRAL_SECTIONS_AND_ORDINARY_SCORE_FIBERS.md)

There is a second exact test at a larger original cost. Subtract the minimum real squared cost \(m_0\) of the affine space and compute the exact closest squared cost \(\delta_Q^2\) in the removed quotient at the projected target. If \(B-m_0-\delta_Q^2\le C\), the whole original through-\(B\) list can be recovered. Every nonzero quotient vector has squared length greater than two. For any integer \(e>\sqrt{C/2}\), two quotient occupants in the same \(2eQ\) class would have a midpoint in \(Q\) and a half-difference of square greater than \(C\), contradicting the slack bound. One exact closest representative per class therefore suffices. Its residual in \(K\) has a complete affordable list. The quotient has at most \((2e)^{\operatorname{rank}Q}\) classes, so this exact high-cap extension costs \((2bD)^{O_C(1)}2^{O_{r,C}(\log^2(2n))}\operatorname{poly}_r(\beta)\). A negative residual certifies emptiness; other empty-list conclusions retain the amplified completeness confidence. For instance the single constraint \(T x_1+x_2=T/2\) on the cube, with \(T\) positive even, has real floor below \(1/4\) and integral minimum \(T^2/4\). The test lists the fiber through \(T^2/4+C\) with determinant parameter \(T^2+1\) and a polynomial dependence on its numerical value. A general fiber whose remaining allowance exceeds \(C\) still requires a shortest-word argument. [Exact affine sections at a large original cost](../research-audits/dyadic-single-row/EXACT_AFFINE_SECTIONS_AT_A_LARGE_ORIGINAL_COST.md)

On integral unimodular inputs with a large minimum, one computation can treat every score of an ordinary row. Put \(d=rn\), let \(\mu\) denote the squared minimum, and assume \(\mu\ge\rho d\). Take a primitive original row represented by \(u\) with \(U=q(u)\le A d^2\). For fixed \(A,\rho,C\) and sufficiently large \(d\), the algorithm computes an ordinary section of rank at most two. This section contains every original shortest word whose score \(\langle u,x\rangle\) passes the residual test above for the homogeneous search. To see the dimension bound, start with \(u\), adjoin lifts of the determinant-halving directions, then lifts of all vectors of the projected dual through \(C\). A third independent direction would produce an original rank-three section of squared covolume at most \(U\max(1,C)^2\). The Hermite bound gives a lower bound of \((\mu/3)^3\), which is larger in this range. The perpendicular component of each covered shortest word occurs in the computed list. Exact binary SVP then gives an original shortest word as soon as any score of this row covers one. Computing the section and its shortest word uses only the supplied row and input metric. Finding a row that covers a shortest word on every input remains open. [All scores of one ordinary row](../research-audits/dyadic-single-row/ALL_SCORE_FIBERS_OF_ONE_SHORT_ORDINARY_ROW_AT_A_LINEAR_MINIMUM.md)

A coefficient section gives a different test. For an integral evaluation into the original lattice, acquire the first semistable coefficient section and check its common zeros. At a first \(z\) with positive image rank, the Hermite bound on the image and semistability on the kernel bound the trace of the evaluation Gram below. If the measured trace is too small this separates the first-word hull. A whole-cap cut uses a certified original lower bound. On high-minimum unary ideals a real law at the false grade \(\mu-1\) can pass the holomorphic coefficient tests at every degree. The linear and quadratic Grams already expose a nonintegral mean norm profile of zero trace variance, which violates an original quartic integer gap. [Evaluation rank and the mixed norm test](../research-audits/global-unconditional-audit-2026-12-06/SCALAR_PACKING_ORIGINAL_CAP_GRAMS_AND_FIXED_RANK_WORD_READOUT.md)

## 19O. Exact shortest-word search on a calibrated score graph

Each accepted path of the calibrated graph returns a nonzero lattice word. The search can end by pricing complete paths, by solving sections of the original lattice, or by certifying that a proper sublattice and saved candidates together contain a first. In the general case an explicit bound counts the prefixes still requiring a search.

An alternative source represents words as \(A\sigma/2\). Dyadic columns and one odd pivot make every output an original nonzero word and cover every first across the pivots. Every nonempty signed partial sum is nonzero, which guarantees a fractional packing of four-component forests of weight at least \(\mu/2\) on a pivot attaining the minimum. The work to find the signing still depends on the number of violated edges. On the same source, consistent conditional moments can supply a rounding whose error in the dense original grade is less than one. Two-bank residue tests instead search lists over all completions of a partial query. A uniformly positive gain yields a cut at that query; a broad union of supports can stall. Even agreement of all untagged intermediate flows admits a rank-seven example below the true minimum. [Sign representation and forest search](../research-audits/dyadic-single-row/JOINT_COORDINATE_GRAPH_CUT.md) · [Conditional grade rounding](../AFFINE_READING_PREPARATION.md) · [Partial-query residue tests](../BOOLEAN_CRT_BAG_READOUT.md)

**The search bound.** Write \(n\) for the field degree, \(r\) for the fixed native rank, \(N=rn\), and \(\beta\) for the original bit length. Let \(H\) be the positive integral working Gram, \(d(x)=x^\mathsf{T}Hx\), and \(\mu_H\) its nonzero minimum. One can use the original integral form when a suitable small prime is available. On arbitrary rational inputs first use [marked SVP height compression](../MARKED_SVP_HEIGHT_COMPRESSION.md), whose minimizing words lift to original minimizers. The construction below computes from the input a nondecreasing bound \(T(t)\) on the number of nodes tested at integer threshold \(t\). After the fixed-rank frame acquisition the deterministic search costs
\[
  2^{O_r(\log^2(2N))}\operatorname{poly}(\beta)\,[1+T(\mu_H)] .
\]
Bounded-error quantum search replaces the bracket by its square root. The exponent on \(\beta\) is fixed. The bound includes unsuccessful queries, and \(T(\mu_H)\) can be large.

**A graph whose every path gives a lattice word.** For field degree one, ordinary fixed-dimensional SVP directly solves the problem. Assume henceforth that the dyadic degree is at least two. Take an odd prime \(p\equiv-1\bmod 2n\) at which \(H\) is nonsingular, larger than \(K_0=\max(2,\lfloor c\log(2N)\rfloor)\) for a fixed \(c\). After compression \(\log|\det H|\) is polynomial in the initial dimension. Refine the prime progression modulo a larger power of two with more than \(K_0+\log_2|\det H|\) reduced lifts. Linnik's theorem gives a prime of polynomial size in each lift, so scanning the original progression finds a suitable prime in polynomial work. Modulo \(p\) the cyclotomic ring is a product of quadratic fields with conjugation equal to Frobenius. Relative to the coefficient dot product, the invariant Gram on each factor is a nonsingular Hermitian matrix. Orthogonalization and surjectivity of the quadratic-field norm give its factorization \(C^*C\); finite-field scans and CRT recover all the factors. In the [tight integral orbit frame](../TIGHT_ORBIT_READINGS.md), round each row in its prescribed coset modulo \(p\) times the short dual sublattice. Increasing the frame scale by \(p\) preserves its relative rounding bound. This produces a square reading \(A\) with \(A^\mathsf{T}A\equiv H\bmod p\) in original integral coordinates, and a known polynomial bound \(K\) on the absolute readings of every word through the incumbent.

A layered graph may simply read all tapes \(y\in[-K,K]^N\cap\mathbb Z^N\), keeping one counter for \(\|y\|^2\bmod p\). It may instead enforce specified rotation windows or correlation sums, provided every uncached first still occurs on at least one graph and their construction costs are included. Keep one branch for each final residue \(j\). Discard tapes zero modulo \(p\): a shortest word is primitive and \(A\) is invertible modulo \(p\).

In the row coordinates of \(A\) the full integral dual contains \(\mathbb Z^N\). Clearing denominators and taking reduced triangular Hermite normal form gives a full dual basis \(F\) with \(|(FA^{-1})_{ij}|\le1\). For a dyadic \(b>4NK\) of this order set \(P=\operatorname{nint}(bFA^{-1})\) entrywise, and \(C=FA^{-1}\bmod p\). With a fixed nearest-integer tie rule and centered residues \([\,\cdot\,]_p\), compute
\[
 z_0=\operatorname{nint}(Py/b),\qquad z=z_0+[Cy-z_0]_p,\qquad W(y)=F^{-1}z .
\]
Every output is integral in the original lattice basis. On \(y=Ax\) the rounding error before the first nearest-integer operation is at most \(NK/(2b)<1/8\), so \(W(Ax)=x\) throughout the box. On all tapes \(AW(y)\equiv y\bmod p\). Thus every retained path produces a nonzero word of grade \(d(W(y))\equiv j\bmod p\). Minimizing over all branches and the cache recovers a first. A repaired word can have different rotation correlations from its tape.

**Individual residue witnesses.** Write \(d(W(y))=\sum_\alpha D_\alpha\) by expanding the integral quadratic form in \(z\). Each term is an endpoint lookup on at most four additive counters: for each of two coordinates, an integer entry of \(Py\) and an entry of \(Cy\bmod p\). Their numerical ranges are polynomial in \(N\), including at intermediate steps. For each prime \(\ell\le K_0\), take its largest power \(m\le K_0\). Over \(\mathbb F_\ell[X]/(X^m)\), the indicator of grade \(a\bmod m\) on a *single* path is
\[
 [X^{m-1}]\,(1+X)^{m-1-a}\prod_\alpha(1+X)^{[D_\alpha]_m},
 \qquad 0\le a<m .
\]
Indeed \((1+X)^m=1\), and just the canonical exponent \(m-1\) contributes. Writing each factor as one plus a multiple of \(X\), at most \(m-1\) nonconstant factors survive in any summand. Their counter graphs give a direct-sum linear representation of size \(N^{O_r(m)}\) times the base graph size. For any signed rational additive edge price \(L\), at each vertex extend the incoming rows of this representation and retain a basis greedily in order of actual prefix price, with path pointers. Below every price cutoff these rows span all incoming rows below that cutoff. A common next edge preserves the span property. Hence the cheapest retained terminal row on which the indicator is nonzero gives the actual least-\(L\) path in the bin; an empty bin is detected exactly. The proof also applies after fixing a prefix or tracking one additional pair of coordinates.

These witnesses sometimes settle a branch directly. Let \(Q=\prod m\) and suppose the width of \(d-L\) on this branch is at most \(w\). If the returned paths have \(s\) distinct grades and \(Q>\max(1,w/p)^s\), their least grade is exact. Indeed, for a missed minimum \(\gamma\), the witness in its bin at each \(m\) would have grade \(d_m>\gamma\) with \(m\mid(d_m-\gamma)/p\le w/p\). Each pairwise coprime \(m\) divides one of at most \(s\) positive integers, forcing their product to be at least \(Q\).

**Joint lower bounds and exact readout.** Let \(Q=\operatorname{lcm}(1,\dots,K_0)=\prod m\). Here \(Q\le 2^{4K_0}\), by iterating \(\operatorname{lcm}(1,\dots,2u)\mid\operatorname{lcm}(1,\dots,u)\binom{2u}{u}\) to the next power of two. For each \(R\bmod Q\), each term \(\alpha\), and each \(m\), take the convex hull of the lifted path-edge vectors whose *whole grade* is \(j+pR\bmod m\). Give all lifts a common terminal and record the endpoint term on the last arc. The individual selector optimizes every lifted-edge price on its hull, including a zero-price emptiness test. Use one unit marginal \(u_\alpha\) in the intersection of these hulls over \(m\); synchronize all their projections to a single base-edge flow \(f\). Minimize the sum of the terminal term costs, denoted \(\mathcal D(u)\). Each actual joint path is feasible. Set \(b_R=+\infty\) on infeasibility; otherwise round the optimum \(\lambda_R\) upward to the first positive member of \(j+pR+pQ\mathbb Z\) at least \(\lambda_R\). Exact rational optimization and separation apply also in the relative affine hull: all constituent vertices are zero-one vectors of the written edge dimension, giving polynomial facet bit bounds by minors. All sectors and failed solves fit the stated prefactor. [Grötschel, Lovász and Schrijver, §6.4](https://link.springer.com/book/10.1007/978-3-642-78240-4)

An optimum can itself give a word. Write \(t_v\) for the common through-flow at a vertex of its positive support. Find a source-to-terminal path \(P_*\) maximizing
\[
       \theta(P)=\sum_{e\in P}f_e-\sum_{v\ {\rm internal\ to}\ P}t_v
\]
by the acyclic longest-path recurrence. The least mass of \(P\) in any decomposition of \(f\) is \(\max(0,\theta(P))\). At each internal vertex, at most \(t_v-f_e\) of the designated prefix can leave by another edge. Routing that prefix to all available alternative capacity first, then routing the remaining flow, attains each lower bound in topological order. If \(\theta(P_*)>0\), every eligible decomposition thus contains this *same* path. The lifts are deterministic. Its unit tuple is feasible, and subtracting the forced mass of that tuple and renormalizing preserves membership in every hull and every common marginal. For mass one the tuple already equals the path. Optimality in either case gives \(d(W(P_*))=\lambda_R\). This argument covers positive simplex supports and can also decide nonsimplex supports. Always verify the word. Alternatively, when the complement selectors certify that every supported path meets every bin, route by the outgoing-flow probabilities. Compute its mean grade \(Y\) on the pair graphs and descend by conditional means. If \(Y<b_R+pQ\), the resulting path attains \(b_R\).

**Exact prices on complete paths.** The common-flow width below is inexpensive to compute. One can also fit a price on the actual paths, using as many states as their distinct suffix responses require. On the trimmed graph write \(d(P\omega)=u_P v_\omega\) at a vertex: \(u_P\) lists the states of the term counters above, and \(v_\omega\) evaluates each term after that suffix. Fix a reference prefix and suffix at every vertex. Forward and backward Hermite normal form give the integer spans of differences from those references: propagate the rows or columns augmented by a constant one and take the kernel of the last coordinate. Let \(S\) be a column basis of suffix differences. Modulo an integer \(m_*>0\), merge two prefixes exactly when \((u_P-u_{P'})S=0\bmod m_*\). Their grades then differ by the same constant on every continuation. On \(e:v\to w\) use the same representative prefix \(P\) to emit \(a_e\equiv d(Pe\omega_w)-d(P\omega_v)\bmod m_*\), where \(\omega_v,\omega_w\) are the reference suffixes. Both completions are legal at \(v\); changing to a prefix with the same key adds a common constant modulo \(m_*\) to their grades. Restricting to suffixes beginning with \(e\) also preserves the destination key. Starting at the reference grade, the emissions telescope to \(a(P)\equiv d(P)\bmod m_*\). Enumerate reached states only, up to a declared budget. Over the integers the same construction, when affordable, gives an exact signed shortest path.

For a width budget \(h m_*\), fit rational edge prices \(L\), including a free initial constant, under \(0\le d(P)-L(P)\le w\le h m_*\) on every complete path. Here is a separating oracle. For maximum path length \(D\), including the common initial edge, round each \(2D(L_e-a_e)/m_*\) to an integer; accumulate the rounded increments modulo \(2D\), starting at \(D\), and add \(m_*\) to the emitted price per wrap (with its sign). The resulting additive price \(A\) satisfies \(|A-L|\le3m_*/4\) and \(q=(d-A)/m_*\in\mathbb Z\). A path with \(\prod_{i=0}^h(q-i)\ne0\) violates the trial constraints. Otherwise, in each class \(q=i\), the mask \(\prod_{j\ne i,\,0\le j\le h}(q-j)\) selects the true extrema of \(A-L\) by the same cheapest-independent-row rule, now over the rationals. Adding \(i m_*\) tests the proposed endpoints. The masks use monomials through degree \(h+1\) in the term states, the additive accumulator and a constant. Exact rational optimization therefore either rejects the width or returns prices; minimizing \(A+i m_*\) in each occupied class gives a literal grade minimizer. Path incidence minors give polynomial bit bounds for an optimal basic solution after splitting free prices. The cost is polynomial in the reached graph, depth and written heights times \((s+h+3)^{O(h+1)}\), for local term dimension \(s=\operatorname{poly}_r(N)\). A truncated state search leaves the original prefix bound available. [Weighted path features](../WEIGHTED_FEATURE_WINDOWS.md) · [Exact rational optimization](https://link.springer.com/book/10.1007/978-3-642-78240-4)

There is also a square reading whose **physical output is additive** on a graph that emits each complete digit once. Acquire two bounded equivariant readings \(F_1,F_2\) whose rows jointly generate the integral dual and an integral left inverse \(V\) to their stack. Choose an odd polynomial radix \(b\) exceeding twice their protected digit bound and coprime to \(p\). In the same tight-frame rounding prescribe \(A\equiv F_1+bF_2\bmod b^2\) as well as its original residue modulo \(p\). Scaling the target frame by \(pb^2\) leaves \(A^\mathsf TA\le uH\) with \(uB\) polynomial in \(N\). For every raw digit extract its two centered base-\(b\) digits modulo \(b^2\), forming \(Z(y)\). Lift \(A^{-1}\bmod p\) to an integral map \(C\) into the lattice. Then \(W(y)=Cy+(I-CA)VZ(y)\) is a sum of original word increments, \(AW(y)\equiv y\bmod p\), and \(W(Ax)=x\) on the protected ball. Enforce the nonzero residue as above. The verified paired-frame search has polynomial expected overhead at fixed rank. [Primitive paired frames](../PRIMITIVE_PAIRED_FRAMES.md) · [Integral frame retractions](../ORDINAL_FRAME_RETRACTIONS.md)

On this graph the **minimum cost of a continuation** can be cheaper to learn than the prices of all continuations. For a prefix with emitted word \(x\) ending at \(v\), write \(G_v(P)=\min_s d(x+s)-d(x)\), where \(s\) runs over suffix words. At the sink this is zero. A child reached by increment \(z\) gives the proposal \(L_e(P)=d(x+z)-d(x)+G_w(Pe)\). Process vertices backwards. For a fixed \(v\), merge histories at \(u\) whose functions \(t\mapsto G_v(Pt)\) on paths \(u\to v\) differ by a constant. To learn the resulting additive-output machine, start with one reference suffix at each \(u\) and retain a history for each score row distinguished after subtracting its reference value. Extend the representatives by one edge. Pay the difference of reference values on that edge, then use the destination representative with the same tested row. Literal prefix values come from the already verified child machines. To verify a trial \(H_v\), test \(H_v\le L_e\) by shortest paths on each machine product. With binary branching, sum \((L_0-H_v)(L_1-H_v)\) over attained prefixes by degree-two additive moments. A positive sum yields a prefix on which neither child is tight. On any discrepancy telescope along that prefix: at some edge the extended row and its chosen representative disagree on the remaining suffix. Adding that suffix distinguishes two histories permanently. Thus the computation and minimizing-path recovery take polynomial bit work in the expanded graph, its actual number of distinct normalized rows over all \((u,v)\), and the input. [Learning deterministic transducers](https://lmcs.episciences.org/16670)

A second deterministic rule can change direction at each cut. Let \(r_v,c_v\) count the rows and columns of \((d(p+s))_{p,s}\) modulo additive constants, for the actual prefixes and suffixes at \(v\). The minimum and a realizing path take polynomial work in the graph, bit heights and \(\max_v\min(r_v,c_v)\). To see this, try a doubled budget \(t\) and propagate at most \(t\) literal prefixes per vertex. Merge equal rows, retaining the cheapest at a fixed attainable suffix. Row keys are pairings with a basis of suffix differences, acquired by backward affine-span propagation. If the resulting bank still exceeds \(t\), propagate keys backwards on the suffix graph, now pairing with a basis of differences *among the incoming prefixes*. If more than \(t\) keys occur, abandon the trial. A fixed connecting path preserves all distinct partial keys by translation, so overflow can be tested early. Otherwise choose a cheapest incoming prefix at each representative suffix. Every suffix with the same key permits the same replacement. Thus even if neighboring cuts retain opposite sides, an optimum still has a representative with each fixed continuation. At the displayed budget every cut succeeds. This uses the eligible graph above, whose nonzero condition is already enforced.

For an arbitrary original Gram with integral grades, a finite Fourier box covering the incumbent ball also gives a direct test. Assign the zero address the incumbent word of grade \(B\) and clip every other grade at \(B+1\). Write \(H\) for this diagonal cost in the Fourier basis. If a real, reversibly evaluable direction \(|h|\le A\) has \(\langle h,(H-BI)h\rangle\le-\gamma<0\) under uniform normalization, loading \(h/A\) and Fourier sampling returns a verified improvement with joint probability at least \(\gamma/(BA^2)\). Finding a direction with this margin remains a separate cost. [Original grade in the Fourier box](../QUOTIENT_PHASE_FOURIER_STATE.md#original-grade-from-a-bounded-fourier-direction)

**Reading shortest words from a relation on original coordinates.** An integral Gram can also be used directly. In an original basis with orthogonal tail Gram \(H=\operatorname{diag}(B_i)\), let \(C\) be the tail–head cross block and \(S\) the head Schur complement. Require \(B_i>4B\) at the incumbent \(B\) and \(C_i=c_i e_{j_i}^{\mathsf T}\) at distinct head coordinates with positive \(c_i\mid B_i\). Section 19J supplies such a basis. An empty tail gives the ordinary coordinate box. Use the integer box \(|u_j|\le\lfloor\sqrt{B(S^{-1})_{jj}}\rfloor\) and the original word
\[
 z(u)=(u,-\lfloor H^{-1}Cu+1/2\rfloor).
\]
Every word through \(B\) occurs exactly once since each tail residual has magnitude below \(1/2\). A verified diagonal lower bound for \(S\) and the squared tail residuals give additive lower bounds. For a numerical budget \(D_0\), charge each term \(v\) by \(\lfloor D_0v/B\rfloor\) and retain total charge at most \(D_0\). On the resulting source, interval sums of \(1,q(z),q(z)^2\) use at most four local coordinate factors even for dense \(S\). Charge the numerical budgets and the local integer interval or quotient-and-remainder cells. [Physical polynomial Ritz search](../research-audits/dyadic-single-row/PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md)

One can instead sample original coefficients against the remaining Gram–Schmidt cap volume. A two-coordinate Schur test can discard a letter with no feasible integer partner while preserving every capped word. The transition probabilities include the normalization at each prefix. Even after pair consistency, a fixed admissible head order on some high-minimum unimodular inputs gives at most \(3^N(C/\sqrt N)^{N/4}\) shortest-word probability per scalar attempt. [Cap sampling and the order-dependent bound](../DUAL_TRIANGULAR_SHELL_COST.md#normalized-sampling-in-an-original-cap)

Freeze the source with its zero record, its unmodified ordinal \(0\le t<M\), and a coordinate bound \(|z_i|\le X\). Pack the whole word as \(Y=\sum_{i=0}^{N-1}A^i z_i\) with \(A>2M(2XM+X)\). Suffix counts give each letter's ordinal increment by counting completions of earlier choices at the same prefix. This increment and the contribution to \(Y\) are affine on each fixed-charge cell after splitting at cumulative-count boundaries. Two binomial expansions accumulate their mixed powers using integer interval sums or two-dimensional quotient-and-remainder sums. Compute the resulting Gram of the monomials \(t^iY^j\) in increasing bidegree until its kernel supplies a nonzero relation \(H_*(t,Y)=0\) of total degree \(D\). On a rational affine factor \(Y=at+b\), two records determine an original affine line. Clear their ordinal difference, at most \(M\), and uniqueness of the balanced radix gives the coordinate identities. To find the records, divide \(H_*\) by the factor's full power. The square of the quotient is a nonnegative weight supported on the graph. Check the integer ordinal roots of the quotient restricted to the graph, then use positive interval sums to find up to two further records, subtracting the known zero atom. Reprice the explicit records and solve the saturated original span of a line in rank at most two whenever two graph records are found. These candidates dominate all nonzero records on the factors.

A univariate restriction of \(H_*\) with more than \(D\) roots vanishes identically. Thus a longer affine fiber is already covered. An unpaired interval leaves at most \(D\) letters. In a paired cell the quotient counts for different residues differ by at most one. A surviving short fiber therefore leaves at most \(D+2\) quotient rows, each with at most \(D\) unresolved residues. Write \(E\) for the resulting live edge count and \(F\) for the number of accepting states. At a state with more than \(D\) prefixes, combine each suffix with \(D+1\) prefixes of distinct ordinals. Any common irreducible factor of the translated polynomials that contains a rational suffix point is affine. All \(D+1\) translates of that factor divide \(H_*\), so two coincide up to scale. It is therefore invariant along a rational direction with nonzero ordinal increment. An irreducible polynomial in the remaining linear coordinate can have a rational zero only in degree one. Bézout leaves at most \(D^2\) suffixes off those lines. Lines containing more than \(D\) suffixes were covered for every prefix, and the remaining lines contribute at most \(D^2\) more. Charging the first edge that crosses \(D\) prefixes bounds the unresolved record count by \(2ED^3+DF\). Sums of the squared product of the affine factors on ordinal intervals locate those records for exact original repricing. The least candidate is a shortest word. The cost is polynomial in the first successful bidegree, paid cells, budgets and written bits. Disjoint Voronoi windows can prune pairs of letters before this fit. For each pair compute the Voronoi window and a shortest word in the original section spanned by its dual coordinates, including paired tails. Either a cached section supplies the minimum or every represented first passes the windows. Count the retained blocks with the same budget recurrence. After regrouping use the fixed mixed-radix head address in place of its ordinal, and choose the packing base using the full address range. On an integral self-dual input with squared minimum \(\mu\ge cN\), every matching and every allowed tail rank retain at least \((\mu^2/(64N))^{N/2}\) records including zero, for the stated diagonal budgets and any extra quadratic tail budget at least \(dB/N\). They contain a grid of side \(\Omega(\sqrt N)\) in all \(N\) original coordinates. Each affine factor meets at most as many points as there are positions on one grid edge. Each convex block cell leaves at most \((D+1)^4\) singleton residues modulo \(D+1\) outside the handled lines. The residual bound above therefore forces \(\log D=\Omega(N\log N)\) for polynomially many cells and states. For overlapping windows, exact counts and marked sums remain polynomial on stars with a fixed number of fractional endpoint slopes, and on forests of signed coordinate differences with a fixed number of widths. On the latter, summing a child over its edge interval shifts breakpoints by the edge width and an integer endpoint correction. The resulting circuit, with disjoint child variables and a unique parse, leaves at most \(2ED^4+FD\) records outside the affine factors for \(E\) joins and choice edges and \(F\) roots after restricting the letter sets. Both the cell costs and the attained degree are charged. With unrestricted endpoint slopes the count can encode the number of independent sets even on an input with known shortest words. [Window counts and degree bounds](../research-audits/dyadic-single-row/ACQUIRING_THE_SUBGROUP_OF_JOINT_VORONOI_PROJECTIONS_OF_SHORTEST_WORDS.md#counting-disjoint-and-overlapping-coordinate-windows)

**Recovering a word from lower bounds on its address residues.** On one covering graph at raw cutoff \(t\), use independent integral readings \(f_i\) with \(|f_i x|\le K\) through the incumbent. The address \(z(x)=\sum_{i=0}^{N-1}(f_ix+K)(2K+1)^i\) lies in \([0,X]\), \(X=(2K+1)^N-1\), there. Its digits recover the unique possible word by rational inversion. For each ordinary prime \(\ell\), add one counter for \(z(W)\bmod\ell\) to the same graph. Let \(l_{\ell c}\) be a certified lower bound on **all** path grades in cell \(c\), with \(+\infty\) for a proved empty cell. This includes every repaired word that aliases a protected address.

Here is one way to acquire the bounds. Given rational path functions \(a_j\) evaluable on queried paths, fit rational linear machines \(h_j\) using actual prefix rows and suffix tests. For provisional machines propagate a basis of literal paths for \((1,d,h_1^2,\ldots,h_s^2)\) by linear updates and tensor products. Maximizing a capped intercept \(\gamma\) subject to \(d=\gamma+\sum_j\lambda_jh_j^2,\ \lambda_j\ge0\) on that basis certifies the floor \(\gamma\) on the entire cell. Use a cap greater than the initial incumbent. Reprice every queried word. Compare the basis paths with the literal feature values when the floor is weak. A mismatch yields, by telescoping the row interpolation along that path, a suffix test that increases an observed cut rank. For each grade \(g\) observed in this stream, also fit \((d-g)a_j\), assigning zero at \(g\), with identity \((d-g)^2(d-\gamma)=\sum_j\lambda_jh_j^2\). Its floor is \(\min(g,\gamma)\). If away from one unknown grade the literal features admit low rational cut ranks and \(d=\alpha+\sum_j\lambda_ja_j^2\) with \(\alpha>\mu_H\), the unmasked comparisons either reach that grade or make the bulk identity hold on the entire attained basis. In the former case the masked features have low ranks everywhere. This earns a floor above \(\mu_H\) or exposes a first, and eventually gives a floor at least \(\mu_H\) in either case. A round of \(T_0\) steps for each discovered branch costs \(O(T_0^2)\) times polynomial graph and bit costs. The rank bound prices actual tests and feature evaluations. [Learning rational path functions from queries](https://doi.org/10.1137/S009753979326091X)

Sweep the distinct lists \(R_\ell(v)=\{c:l_{\ell c}\le v\}\) at their observed breakpoints. This includes the pattern at the unknown \(\mu_H\). For any chosen primes of product \(M\) with list sizes at most \(s\ge1\), put \(j=2s-1\). Find an integer polynomial of degree at most \(j\) vanishing modulo each prime on its listed residues. After scaling coefficient \(i\) by \(X^i\), the coefficient lattice has determinant at most \(X^{j(j+1)/2}M^s\). If \(M>(j+1)2^{j/2}X^j\), LLL gives a nonzero polynomial of absolute value below \(M\) throughout the integer interval. Every compatible address is a root by divisibility. An empty list excludes every address. Factor over the rationals, verify the roots, invert the readings and retain only genuine nonzero working-lattice words, repriced in the working metric. This costs polynomial work in \(s,\log X\) and the written primes and lists. Try \(s\) through the largest menu prime, taking all primes with list size at most \(s\). A sieve of polynomial numerical size in the required \(s,\log X\) suffices. [Coefficient-lattice list recovery](../NATIVE_AFFINE_PATH_SEARCH.md)

If all but \(s\) cells at each of enough primes have earned the stated floors, the inclusive lists recover a first unless one was already seen. For a verified incumbent \(B'\), use the strict lists \(l_{\ell c}<B'\) to exclude every cheaper address or price its word. A verified off-graph word can improve the incumbent. Certify the least resulting grade \(B''\) only when \(\lfloor uB''\rfloor\le t\) on the required covering graph or portfolio. Every cheaper first would then have supplied the same protected word address at all the primes. Race the polynomial raw cutoffs and budget all product graphs, feature tests, failed list tests and inversions. This address search pays for unresolved word residues. On a graph emitting genuine nonzero original words, a second search can discard a whole squared length after verifying one witness at that length. After height compression, lift a working minimum and verify it in the original metric.

**Searching by the number of affordable squared lengths.** Write \(q(x)\) for the integral original squared length and \(\mu\) for its minimum. Let \(\ell_\theta\) be an additive path price, affine in a parameter from a bounded rational polytope of dimension \(d\). For each allowed price a first must be cached or have a path of price at most \(\mu\). Suppose that for some price the paths costing at most \(\mu\) have at most \(s\) distinct squared lengths above \(\mu\). The price and those lengths need not be given.

At trial \(g\), keep a set \(A\) of witnessed grades above \(g\). To find a cheapest path outside them, retain at each vertex a basis of actual monomial rows in increasing price order, through degree \(2|A|\) in the original coordinates. For a fixed continuation \(c\), the test \(\prod_{a\in A}(q(x+c)-a)\) is linear on those rows. If it is nonzero on a discarded row, it is nonzero on some retained row of no greater price. Maximize the minimum outside price by rational linear programming, separating with these paths. An empty complement or an optimum strictly above \(g\) settles the trial after checking the cache. Otherwise a dual support of at most \(d+1\) outside paths includes an affordable one for every allowed price. Reprice them all. Return any original word through \(g\), or branch on adding one of their grades to \(A\). At \(g\le\mu\) one branch charges a fresh exceptional grade at each failure, with one possible extra grade \(\mu\) on a lower trial. Budgeted bisection as above therefore costs \((d+2)^{O(s+1)}(N+s+2)^{O(s+1)}\) times polynomial graph and bit work in ordinary dimension \(N\). This pays for ties, failed branches and every path sharing a deleted grade.

In fixed native rank \(r\), the same search allows \(b\) additional Galois orbits of the metric-weighted energy \(e(x)=x^*Hx\). Its normalized trace gives \(q(x)\) up to the fixed grade scale. Within one trial exclude the observed orbits by multiplying their conjugate linear factors in \(e(x)\); every conjugate has the same wrong grade. Also exclude the current incumbent grade \(B>g\) by one factor \(q(x)-B\). For each continuation, \(e(x+c)\) is affine over the real subfield in \(e(x)\) and \(2r\) field coordinates of \(x\). Thus the native factor of degree \(k\) costs \(\binom{k+2r+1}{2r+1}\) features. After each failure retain all the witnessed orbits. Below \(\mu\), a witness of grade \(\mu\) sets \(B=\mu\) and excludes the entire first shell from later tests. After \(b+2\) failures some witness belongs to a fresh exceptional scalar grade. Try each such witnessed grade in \(A\) and restart the orbit tests. At most \(s\) such choices along one branch suffice. Charging all choices and doubling work budgets gives quasipolynomial search for \(s=O(\log n)\) and polynomial \(b,d\) on a polynomial-size graph at fixed rank. A uniform bound on the required grades or orbits remains open.

A tuple of projective Hermitian energies, observed at zero and an \(F\)-basis of shifts, puts the word in an original affine section of dimension at most \((2r+1)[E:\mathbb Q]\) for projective scalars in \(E\subseteq F\). An alternative on bounded integral scores learns a polynomial equation in the score polynomial and its derivative at one admissible comparison price. Finite-field lifting then lists candidates for original verification. [Sections from shifted projective values](../research-audits/dyadic-single-row/AFFINE_HERMITIAN_PROFILE_SEARCH.md#original-sections-from-shifted-projective-values) · [Differential recovery from path prices](../research-audits/dyadic-single-row/LOGARITHMIC_DERIVATIVES_OF_SHIFTED_PHYSICAL_WORDS.md#learning-one-differential-equation-from-original-word-prices)

Affordable labels can occupy several rotation classes modulo an unknown native submodule. At fixed orbit count and native rank, a search learns characters on affordable differences and tries the resulting classes at the complete affine-list cost. At a named degree-one split prime, cheapest prefixes and suffixes give the exact affine hull at any affordable cutoff: subtract the cheapest destination prefix from every affordable edge extension of a cheapest source prefix. Each difference is realized by two paths with a common suffix, and the differences telescope along every affordable path. Hermite normal form gives the lattice of differences at full precision. At most \(r\) banks generate the common annihilator after choosing phases, by Nakayama's lemma. [Learning rotation classes](../research-audits/dyadic-single-row/UNKNOWN_MODULUS_AFFINE_HINTS.md#learning-rotation-classes-from-affordable-original-words)

**One reading per affine rank.** An additive graph of original words can supply both a reading at a place \(\pi\) above three and its value. On a shortest word’s affordable digit path, require at each prefix a bounded-degree equation vanishing on competing affordable nonfirst digits and missing the true digit. Products of lifted equations certify that actual path witnesses represent the protected reading. Scaled differences of witnesses identify candidate readings. At fixed native rank, polynomial degrees and logarithmically many digits give quasipolynomial work on a polynomial-size graph, plus the price search. On an explicit additive graph, mixed-characteristic representatives give affordable ternary feature spans with exact integer grade exclusion at fixed degree and polynomial grade bit cost. A fixed number of additive native readings also supports local-ring modules at cost polynomial in grade bit length, degrees and precision. [Mixed-characteristic representatives](../research-audits/dyadic-single-row/MIXED_CHARACTERISTIC_PRODUCT_BLOCK_SUPPORTS.md) [Learning a reading and its digits](../PROJECTIVE_WINDOW_DESCENT.md#one-unknown-reading-per-affine-rank) · [Grade suppression on original words](../research-audits/dyadic-single-row/UNKNOWN_MODULUS_AFFINE_HINTS.md)

On an affine cell of native difference rank \(b\), one primitive scalar reading to precision \(a\) gives each named fiber index \(3^{na/2}\). Its squared normalized determinant increases by \(3^{a/b}\). With a polynomial-factor incumbent \(B\), logarithmic precision suffices to put the last canonical quotient above squared slope \(16B\). The affine decoder then leaves at most one projected point through \(B\), so every surviving fiber has smaller difference rank. The search pays for every attempted cell and requires a productive reading on a first-bearing branch at each of at most \(r\) stages. At conjugate places, readings on a word and its scalar rotation separate their two components when the same priced source covers both addressed paths. A full paired residue can also suffice at one digit. If an actual representative \(u\) of a shortest word modulo \(3L\) has squared length below \(7\mu\), testing \(u\) and \(-u/2\) for original membership recovers a first. More generally, a sparse multiplier at both places can be tried by integral division at its strict squared-length threshold. [Paired representatives and sparse multiples](../TERNARY_MINIMUM_ISOLATION.md)

**A common subspace from affordable word squares.** For each complete bank acquire in price order a basis of the rational span \(S_a(u)\) of the repaired physical squares \(ww^\mathsf T\) through \(u\). The four-counter lifts give every \(z_i z_j\), hence the physical square \(F^{-1}(zz^\mathsf T)F^{-\mathsf T}\); the cheapest-independent-row rule over \(\mathbb Q\) retains actual witnesses for all cutoffs. There are at most \(N(N+1)/2\) independent terminal squares. Require every bank to cover all projective rotations of one common first, up to cached exceptions; rotating each bank's entire set of records supplies this from single-orientation coverage. Intersect all \(J^j S_a(u)(J^j)^\mathsf T\) to obtain \(S\). A protected first \(x\) has \(xx^\mathsf T\in S\). Any nonscalar rational \(C\) solving \(CM=MC^\mathsf T\) for \(M\in S\) therefore puts \(x\) in a proper rational eigenspace. Intersect the rational eigenspaces for a basis of such operators successively (the scalar operators impose no restriction). The resulting common eigenspaces have total dimension at most \(N\); conjugation by \(J\) permutes them. If an orbit has \(n/h\) components of dimension \(d\), its representative is stable under \(J^{n/h}\) and has native rank \(d/h\). Hence the representative ranks sum to at most \(r\). Solve one saturated original section per orbit at its actual rank and conductor. An operator \(C\) acquired at a lower price can still help after its equations cease to hold on all of \(S\). Start with \(R=\{CM-MC^\mathsf T:M\in S\}\). Choose an entry \(ij\) that is nonzero on \(R\) and for which \(Re_i+Re_j\) fits the dimension budget. Save this space before restricting \(R\) to entry \(ij\) zero. If no such entry exists while \(R\ne0\), stop this test. If elimination reaches zero, a protected \(x\) with \(Cx\) independent of \(x\) belongs to a saved space: at its first nonzero pivot the two columns of \((Cx)x^\mathsf T-x(Cx)^\mathsf T\) span its image. Solve each saved section at its actual width. If a saved section contains a rotation of the protected first, its minimum attains the first grade. Otherwise every protected rotation is an eigenvector of \(C\). Intersect the rational eigenspaces of its conjugates, use the same orbit count, and compare their minima with all saved candidates. A stalled elimination leaves the prefix search available. [Congruence center of an orbit span](../research-audits/global-unconditional-audit-2026-12-06/PRIMITIVE_ORBIT_SPAN_AND_TENSOR_SEPARATOR.md)

**A common word from several split primes.** Work in the current marked lattice \(L\) and freeze its calibrated graphs before choosing primes. At a closed cutoff \(u\), each bank must contain an affordable genuine tape for an orientation of the *same* shortest word through \(u\), or a verified exception must already represent its orbit. Prices may underestimate grade on genuine tapes. Use one reference native frame \(y=Ax\in R^r\), \(R=\mathbb Z[\zeta_{2n}]\), with power-basis coefficients bounded by \(K\) on genuine tapes. When frames differ, transport their evaluations to this frame and avoid denominator primes. Let \(n\ge4\) and \(\sigma(\zeta)=\zeta^5\), whose fixed field is \(\mathbb Q(i)\). Bounded smaller degrees have fixed ordinary rank.

An auxiliary split prime ideal \(a=(q,\rho_a)\) fixes the orientation. Put \(h(y)=\sum_{j=1}^r(2K+1)^{j-1}y_j\). Its coefficients have absolute value at most \(K_h=((2K+1)^r-1)/2\), and balanced radix makes \(h(y)\ne0\) on every nonzero bounded tape. In this branch require \(h(y)(\rho_a)\ne0\) and choose \(t\bmod 2n\) giving the least positive residue of \(\rho_a^t h(y)(\rho_a)\) in its rotation orbit. This is unique since \(\rho_a\) has order \(2n\). All represented rotations now give the same \(y^*=\zeta^t y\).

At each data site \(P=(p',\rho)\), a split prime and a primitive root, read the projective \(2r\)-tuple \([y^*(\rho):y^*(\rho^5)]\), allowing a zero symbol. In each bank put a unit flow on each site lift, with common projected base edges and expected additive price at most \(u\). Equate the site-symbol marginals across banks and denote their feasible set by \(\mathcal C_a(u)\). A protected word in this branch supplies simultaneous feasible flows. Each lift reads one auxiliary counter and \(2r\) data counters before the orientation lookup, costing \(q(p')^{O(r)}\) times its graph size, including price states. This also applies when \(q=p'\).

For numerical degree \(d\ge1\), put \(b_P=\lfloor\log_2 p'\rfloor\), \(k_0=\lceil\log_2(2nK^2)\rceil\) and \((z)_+=\max(z,0)\). The branch passes if \(\mathcal C_a(u)\) is empty or
\[
 \frac1n\min_{\pi\in\mathcal C_a(u)}
 \sum_P\left[d b_P\pi_{P,0}+\sum_{z\ne0}\sum_{j=1}^d
       \left(b_P\pi_{P,z}-\frac{j(b_P+1)}{d+1}\right)_+\right]
       >\frac{n(d+1)-1}{4}+\frac{d k_0}{2}.
\]
The left side is a rational LP. Its dual chooses decreasing weights in \([0,1]\) for the \(d\) multiplicity layers of each nonzero symbol: for fixed \(\pi\) the displayed profits decrease with \(j\). Threshold all weights at one common level. The midpoints of the intervals between successive weights give polynomially many assignments of integer multiplicities. For any protected word, averaging their scores against its feasible point mass attains at least the LP value. One assignment therefore clears the bound for that word.

Try each pivot \(i\) as the globally nonzero track. For every pair \((y^*_j,y^*_i)\), \(j\ne i\), and for \((\sigma y^*_i,y^*_i)\), form a nonzero homogeneous binary polynomial of degree \(d\) over \(R\). A predicted projective point of multiplicity \(e\) costs at most \(e(e+1)/2\) residue digits: in a unit-coordinate chart require Hasse derivatives of orders \(0\le j<e\) to vanish modulo \((p')^{e-j}\) at a lift of the point, lifting \(\rho\) to that precision. Taylor's identity gives valuation at least \(e\) at every match. Omit a zero projected point; a pair vanishing there automatically gives valuation at least \(d\). A fully zero tuple earns this for every pair.

Compute the coefficient lattice by HNF. Each imposed residue digit costs index at most \(p'\). In rank \(n(d+1)\), LLL bounds the binary logarithm of the coefficient norm by \([n(d+1)-1]/4\) plus the sum of the charged \((b_P+1)\) per digit divided by \(n(d+1)\). By Cauchy–Schwarz at the embeddings, Parseval and AM–GM, the logarithm of the absolute norm of a nonzero evaluation, divided by \(n\), is at most this bound plus \(d k_0/2\). For the selected assignment the prime divisibilities exceed it, forcing every form to vanish at the actual pair over the number field. [Projective interpolation](../DENSE_PROJECTIVE_PRICING.md) · [Multi-place divisibility](../research-audits/dyadic-single-row/ADELIC_BRACKETS_FOR_SIMULTANEOUS_CONGRUENCES.md) · [Multiplicity interpolation over number fields](https://arxiv.org/abs/1107.2321)

Factoring the forms gives at most \(d\) candidate ratios per pair. The ordinary ratios fix all relative tracks; the last ratio \(c\) imposes \(\sigma z=cz\) on the pivot. Two nonzero solutions have quotient fixed by \(\sigma\). Thus each assignment gives at most \(r d^r\) lines over \(\mathbb Q(i)\). Pull each line back by \(A\), saturate its intersection with the working lattice, and solve in ordinary rank at most two in the working metric. Rotation preserves that metric. Reprice all candidates and exceptions and use the winner-preserving lift to the original lattice. This proof only uses the identity \(y=Ax\) for genuine tapes.

Let \(S\) comprise the distinct passing auxiliary ideals, including empty branches. If a protected common first \(x\) exists through \(u\) and its orbit was missed by the completed decoders and cache, then it satisfies \(h(Ax)=0\bmod a\) for every \(a\in S\). Intersect these kernels by HNF. To see their exact index, clear an integer \(c_0\) with \(Y=c_0A(L)\subset R^r\) and avoid primes dividing \(c_0[R^r:Y]\). Then \(Y\) surjects onto \((R/\prod_{a\in S}a)^r\), and the first coefficient of \(h\) is one. The residual index is \(\prod_{a\in S}q_a\). Since \(|N h(y)|^2\le(nK_h^2)^n\), a larger squared index completes the search through \(u\). Otherwise exact search on the residual has its actual cost. A failed branch supplies no congruence. With fixed tables and degree menu, passing is hereditary downwards, so bisection finds the largest cutoff meeting the completion test. Compare its verified words with that cutoff. Polynomial-size split-prime pools can be acquired by the progression argument above, avoiding finitely many denominator and index factors. All branch LPs, tables, degree layers, interpolations, factorizations and binary solves cost polynomial work in their written sizes and numerical \(d\) at fixed \(r\). Every nonempty \(S\) in the coprime screen yields a proper marked child. Keep all exceptions: whenever a first through \(u\) is required, the child or the saved candidates contain one. The index step is valid also when there is no word through \(u\). Trimming and rebuilding in original coordinates bounds the depth and height of a chain of such proper moves polynomially. A uniform quasipolynomial bound would follow if every unresolved current lattice afforded a direct solve or a passing branch with all exceptions priced. When \(S\) is empty the search still pays its fallback. [Adaptive proper sublattice moves](../research-audits/dyadic-single-row/POLYNOMIAL_DEPTH_FOR_ADAPTIVE_PROPER_ORIGINAL_SUBLATTICE_MOVES.md)

**Completing one segment of a split-prime cycle.** There is also an exact search whose cost depends on a count of compatible readings. Keep the calibrated banks and their modulus fixed. For evaluation choose a separate completely split prime \(p_c\) satisfying the denominator and index screens above. For each primitive root \(\rho\), tabulate the least price of every literal pair \((y(\rho),y(\rho^5))\) with \(p_c^{2r}\) counter states per bank. Minimize over simultaneous rotations of the pair in each bank and take the maximum over banks. At cutoff \(u\), retain pairs of price at most \(u\) as edges. The permutation \(\rho\mapsto\rho^5\) has two cycles of length \(M=n/2\). On either cycle count walks \(W(u)\) from a fixed layer back to their exact starting value by matrix multiplication. Each protected rotation supplies a walk. Distinct tapes with the same pair give one edge, and edges from different tapes can form a walk.

Put \(g=s_1(L)\) and use a rational cap \(Ng\le B\le2Ng\), which contains a first by Minkowski on the least canonical term. Prescribing all \(r\) readings at \(j\) distinct sites gives an original affine coset of \(IL\), where \(I\) is the product of their prime ideals. The coprime index screen above makes the frame an isomorphism at these sites. For each native rational subspace \(V\), localization gives \(IL\cap V=I(L\cap V)\). In native rank \(s\) this increases the covolume by \(p_c^{js}\), so \(s_1(IL)=p_c^{2j/n}g\). Once this is at least \(B\), HNF gives the coset offset and Section 19H lists its entire ball through \(u\le B\) in the working metric.

Partition the cycle into \(k\ge2\) arcs of at least \(j\) edges each. Let \(N_i(a,b)\) count paths on arc \(i\) with endpoint values \(a,b\). For fixed cyclic boundary values the interiors concatenate independently, giving exactly \(\prod_iN_i(a_i,a_{i+1})\le W(u)\) walks. Every walk therefore has an arc with positive count at most \(W(u)^{1/k}\). Scan the \(kp_c^{2r}\) endpoint choices, enumerate paths only in those cells, and price the coset fixed by their first \(j\) tail sites. Compare all nonzero outputs and cached exceptions. This includes false paths and empty lists; \(W(u)=0\) excludes the uncached protected case.

Choose \(k=\lfloor\log_2(2N)\rfloor\), \(j=\lfloor n/(2k)\rfloor\) and \(p_c\ge(2N)^{2\lceil\log_2(2N)\rceil}\). For \(n\ge4k\) these choices give \(p_c^{2j/n}\ge2N\); bounded smaller degrees use ordinary SVP at fixed \(r\). The progression search above supplies such a prime of quasipolynomial numerical size times a fixed polynomial in the input length. For this prime \(W(u)\) increases weakly with \(u\). Index the \(kp_c^{2r}\lfloor W(u)^{1/k}\rfloor\) possible calls by arc, endpoints and path number. Reject padding and cells over budget. Suffix counts unrank the specified path, even if all tables are recomputed on each query. Classical traversal makes that many calls to the bounded-error quantum list algorithm. Quantum search takes the square root of the call bound, even on an empty search. Amplify each list call, verify membership, nonzero status and grade, copy its decision and uncompute its history. Failure probability \(\epsilon\) per index gives coherent oracle error \(O(\sqrt\epsilon)\); the maximum total query and work bounds have polynomial logarithms. Set per-trial error inversely polynomial in those bounds to control accumulated error and the expected cost of an overrun. Rerun a measured hit to recover a word. Doubling the budget and bisecting first for its largest affordable cutoff, then for the minimum on the working grade grid, gives cost after bank setup at most
\[
  2^{O_r(\log^2(2N))}\operatorname{poly}(\beta)\left[1+W(\mu_H)^{1/(2k)}\right].
\]
In particular \(\log(1+W(\mu_H))=O_r(\log^3(2N))\) suffices. The count includes every compatible walk for the prime actually chosen. [Quantum search with an unknown number of solutions](https://arxiv.org/abs/quant-ph/9605034)

**Paying for the unresolved prefixes.** Form the set \(\mathcal U=\bigcup_{b_R<\infty}(b_R+pQ\mathbb Z_{\ge0})\) at each root. If it misses \([1,t]\), reject the graph. For each surviving progression let \(g_R\) be its largest term through \(t\). For each \(m\) find the first \(u\in\mathcal U\) strictly greater than \(g_R\) with \(u\equiv g_R\bmod pm\). Let \(c(t)\) be the minimum over these \(R\) of the maximum over \(m\) of \(u-g_R\). A full period always suffices. Integer division on the \(Q\) progressions computes all gaps. Increasing \(t\) can only decrease \(c(t)\), since \(\mathcal U+pQ\subseteq\mathcal U\). For a descendant minimum \(\gamma\le t\), shifting any larger attainable grade in its bin by \(g_R-\gamma\), a nonnegative multiple of \(pQ\), proves that one bin separates \(\gamma\) from every higher grade there by at least \(c(t)\).

At a literal prefix let \(X\) range over synchronized unit suffix flows on the four-counter graphs, starting at its actual counters; write \(f(X)\) for the common base flow. Reject if \(\min\mathcal D(X)>\tau=j+p\lfloor(t-j)/p\rfloor\). The best width of the residual \(\mathcal D-L\) over all additive prices is
\[
     w=\max_{f(X)=f(Y)}(\mathcal D(X)-\mathcal D(Y))
\]
by linear-programming duality. If \(w<c(t)\), run the individual selectors with the width-minimizing additive price returned by the dual program and reprice their witnesses: one attains any branch minimum through \(t\). Using the least-squares price instead also succeeds if its unnormalized squared error is below \(c(t)^2/2\), by the two-path Cauchy inequality. Exact moments for this fit use pairwise products of the endpoint lookups. A literal terminal is checked directly.

At each vertex \(v\) count the initial counter tuples over all prefixes separately for each pair graph by forward transfer. In a rational program take three suffix-flow families \(X,Y,Z\) of mass \(h\), with the same initial supplies, bounded in each pair and tuple by these counts. Each family has synchronized base flow, and \(f(X)=f(Y)\). Maximize \(h\) subject to
\[
       \mathcal D(X)-\mathcal D(Y)\ge c(t)h,\qquad \mathcal D(Z)\le\tau h .
\]
Each split prefix contributes three unit witnesses, so their sum is feasible and the optimum \(h_v(t)\) bounds their number at \(v\). Also let \(S_v\) be the squared error of the root fit summed over complete paths visiting \(v\). Distinct prefixes there have disjoint completions and refitting can only reduce error. Consequently one may take
\[
 T(t)=1+\#\{\text{root branches}\}
  +\sum_{\text{live branches}}\sum_v\deg^+(v)
      \min\{\lfloor h_v(t)\rfloor,\lfloor 2S_v/c(t)^2\rfloor\}.
\]
The floors bound integer split counts; the outdegree pays for unsuccessful children. This bound increases weakly with \(t\). Double a budget, bisect for its largest affordable threshold up to the incumbent, and test that threshold. Upon success, search below it with the same budget and recover a verified word at the least successful grade. The first budget covering \(T(\mu_H)\) suffices. For the quantum version use bounded-depth backtracking, charge binary expansion of the outgoing choices, and recompute each node's rational tests reversibly. Allocate joint confidence to setup, threshold tests and witness recovery. The polynomial in depth is absorbed in the prefactor. The remaining quantitative question is how large this computable tree bound can be at the actual minimum. [Montanaro, *Quantum walk speedup of backtracking algorithms*](https://arxiv.org/abs/1509.02374)

For a split-prime chart one can stop after a certified fraction of the searches. Pad unary inputs by an orthogonal track above the incumbent. Conditional on an accepted determinant, use \(2h\)-wise independent root phases at the complex places and independently sort the padded \(D=2^{\lceil\log_2(rn)\rceil}\) coordinates by \(2h\)-wise independent field keys, breaking ties by address. Here \(h=\lceil C_A\log_2(2rn)\rceil\). Polynomial evaluation enumerates \(S=n^{O_r(h)}\) seeds. For a fixed first, matching the independent \(2h\)-th coefficient moments and repairing with relative vector error at most \(1/(100\sqrt n)\) bounds the exceptional fraction for peak energy \(K/n\) by \(2rn(16h/K)^h\), with \(K=\lceil n^{1/4}\rceil\). At each key threshold apply the same moment bound to normalized energies and to coordinate counts. With \(\Delta\) between \(n^{-1/8}\) and \(2n^{-1/8}\), the additional exceptional fraction is at most \(4(D+1)(4hK/(n\Delta^2))^h\). Prefixes splitting a tied key lie between its two adjacent thresholds, giving discrepancy at most \(2\Delta+1/D\). Choose \(C_A\) so the total is at most \(\eta=2^{-\lceil A(\log_2 n)^2\rceil}\), treating bounded \(n\) directly. Use outward-rounded prefix windows and price the actual squares. At an original cap any verified hit suffices. Otherwise \(\lfloor\eta S\rfloor+1\) distinct completed negative seed certificates settle the cap even when cost and coverage are correlated. If this many searches finish within \(t\), time slicing costs \(O(St)\) after shared setup. Write \(P_0\) for expected determinant setup and \(\Theta_g(t)\) for the probability of this completion event at cap \(g\). Doubling the total budget, trying dyadic cutoffs and retrying with fresh determinants gives an expected clock polynomial in input bit length and logarithmic factors times \(\max_{1\le g\le\mu}\inf_{t\ge1}(P_0+St)/\Theta_g(t)\). A timeout can lower a temporary search cap. Only a certificate or a verified hit moves a certified endpoint. [Split-prime matrix repair and original grade gap](../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md)

A three-term equation on four cyclic conjugates of the unary phase \(x/\tau x\) gives at most four original half-field lines. A different test uses paired Gaussian coefficients in a chosen half-field chart on each of \(r\) independent field readings. Inspect a joint projected tuple for \(t\) disjoint nonparallel pairs and \(t-1\) additional occupied sites. If the physical windows exclude every such tuple through the original minimum, both rotated views have small support or at most \(t-1\) exceptions to one direction. A fixed shear makes their two direction equations independent. Enumerating error masks and recovering integral readings from \(O_r(t)\) real parameters gives an exact original shortest word in \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta)\) for \(t=O(\log n)\), including the window tests and cached anchor exceptions. Passing these tests requires \(\mu/s_1=O_r((t+1)\log n)\) even for readings chosen from the metric. Inputs with linear normalized minimum need another selection criterion. [Phase equations](../research-audits/dyadic-single-row/PRESCRIBED_PROFILES_AND_THREE_TERM_EQUATIONS_FOR_THE_HALF_FIELD_PHASE.md) · [Joint windows and rotated reading test](../research-audits/dyadic-single-row/ACQUIRING_THE_SUBGROUP_OF_JOINT_VORONOI_PROJECTIONS_OF_SHORTEST_WORDS.md#a-two-rotation-test-on-attained-readings)

### A first word from scalar moments on a product of original words

Two moment tests recover an original first. For the scalar test take the first-containing lattice \(L_0\) and the verified original frame \(A=B\) from §19J with singular values in \([16,34]\sqrt d\,T\), \(d=\operatorname{rank}L_0\), \(T\le(16N)^r\sqrt\mu\). Center each binary digit multiple of each Smith generator of \(L_0/A\mathbb Z^d\), giving \(m=O_r(N\log(2N))\) columns with \(\|A^{-1}u_j\|_\infty\le1/2\). The product \(At+\sum_j\epsilon_j u_j\), \(\epsilon_j\in\{0,1\}\), \(|t_i|\le\lceil m/2\rceil+2\), covers every first. Its Smith digits match the class and its remaining integral translation has coordinates of magnitude at most \(1+m/2\). Count repeated words with their positive tape multiplicities. [Original frame construction](../RELEVANT_AGREEMENT_CLOSURE.md#a-quantitative-derivation-bound-independent-of-metric-height)

Clear a common grade denominator and let \(C\) bound the resulting integral grades, \(W\) the number of tapes. For \(1\le g<C\), set \(M=C-g\). On the public grid \(0,\ldots,M\), choose the degree-at-most-\(h\) polynomial \(P\) of least squared norm with \(P(0)=1\). The endpoint kernel of the Hahn polynomials gives \(\sum_{j=1}^M P(j)^2=\rho/(1-\rho)\), where \(\rho=\prod_{j=0}^h(M-j)/(M+j+1)\). Indeed the inverse squared norms of the orthogonal polynomials normalized at zero telescope to \(1-\rho\). For \(h<M\), stationarity makes \(P\) orthogonal to lower degrees under the positive weights \(j\) at \(1,\ldots,M\). Its roots are positive, so \(|P(t)|\ge1\) for \(t\le0\). At \(h=M\) use \(\prod_{j=1}^M(1-t/j)\). Taking \(h=\min(M,\lceil\sqrt{2M\log_2(16C^2W)}\rceil)\) makes the positive-grid squared sum less than \(1/(4C^2W)\). [Hahn polynomials and their norms](https://dlmf.nist.gov/18.19#T1)

For an emitted grade \(q\) use \(F_g(q)=q(g+1/2-q)P(q-g)^2\). Every tape with \(0<q\le g\) contributes at least \(1/2\), zero contributes nothing, and the total absolute contribution above \(g\) is less than \(1/4\). Thus the sign of the sum decides the threshold. At \(g=C\) use \(F_C(q)=q\). Bisect the grade range, then bisect tape intervals, always retaining a child with positive sum. The last tape gives a shortest word, including when several words tie. This uses scalar moments through \(D=O(1+\min(C,\sqrt{C\log(2CW)}))\), without finding all occupied grades. The public polynomial comes from rational elimination and grid power sums through \(2h\).

On a binary tree of the sites let \(w\) be the largest cross rank of the rational Gram of \([A,u_1,\ldots,u_m]\) across a tree edge. At each node retain moments of the internal grade and a basis of its boundary readings, assigning weights two and one respectively. The parent grade adds the two child grades and the cross bilinear term. Independence factors each resulting moment, including after an interval is restricted. Leaf power sums and these substitutions give \((2+D)^{O(w+1)}\operatorname{poly}(\beta,N,\log W,\log C)\) work after frame and tree setup, including traceback. The rank and the numerical grade range both enter the clock. [Acquisition of a Gram decomposition tree](../GRAM_LAYER_TREE_ACQUISITION.md)

There is also a free prime-field source with literal original sublevels through the incumbent \(U\). Retain \(L_0\) containing every word through \(U\) by growing a native span with short quotient words until short integral dual rows exclude all nonzero projections. On \(L_0\) acquire nearly orthogonal integral readings \(y=Ax\) and companion readings \(z=C y\) whose joint rows generate the dual. After subtracting a sufficiently small positive multiple of \(C^\mathsf TC\), the metric on \(y\) is strictly diagonally dominant. It is a positive sum of coordinate squares and signed pair squares. Restore the subtracted term with the corresponding squares of \(z\). The paired-frame equations for \((y,z)\) have polynomial numerical row norms at fixed native rank. Choose a numerical prime \(p=\operatorname{poly}_r(N)\) larger than twice their absolute bounds on the low-energy reading box and large enough that its pair sums cannot wrap. On **all** \(t\in L_0/pL_0\), evaluate the positive sum \(E(t)\) on centered residues. If \(E(t)\le U\), its reading bounds lift the frame equations to integer equalities, and the joint integral left inverse gives a unique \(x\) of grade \(E(t)\). Conversely every original word through \(U\) has unwrapped readings. This preserves ties and zero after verified expected quasipolynomial setup. On any prescribed affine subspace the first \(h\) moments cost \((dp)^{O(h)}\operatorname{poly}(\beta,h)\) by expanding the sum and enumerating the joint image of at most \(h\) scalar readings per term. The degree needed for the endpoint test above is still charged. [Primitive paired frames](../PRIMITIVE_PAIRED_FRAMES.md) · [Polynomial modulus and original words](../research-audits/dyadic-single-row/A_POLYNOMIAL_MODULUS_AND_ONE_CUBIC_OUTPUT_AT_THE_ORIGINAL_MINIMUM.md)

**Search by the dimension of the fitted space.** On any finite source containing an original first, take \(m\) integral linear scores \(v=Fx\) with a rational left inverse and a bound \(R\ge1\) on \(\|v\|\) through the incumbent. On a fixed-native-rank input, use the short frame with its own acquired incumbent or a cheaper one. The certified bounds \(U f_iG^{-1}f_i^\mathsf T\le K^2\) give \(R=\sqrt m\,K\) (round up), polynomial numerically. For integer original grade \(q\), supply the joint second moments of \(v,b,qb\) for written features \(b(x)\), with positive total weight at least one per emitted word. In the full coefficient box \(|x_i|\le\lceil\sqrt{U(G^{-1})_{ii}}\rceil\), product power sums supply these moments for polynomial features at their expanded monomial cost. Regress \(v\) on \((q-g)b\) and let \(C(g)\) be the unnormalized residual Gram. At grade \(g\) the regressor vanishes, so \(vv^\mathsf T\preceq C(g)\) for each such word. [Original short scores](../TIGHT_ORBIT_READINGS.md) · [Positive feature Grams](../research-audits/dyadic-single-row/PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md)

A priced path graph with linear feature updates can supply a comparison form even with highly unequal path multiplicities. For each scalar query, propagate suffix covector spans backwards and quotient the prefix rows by their annihilators. At a fixed cutoff retain actual rows in price order whenever they lie outside \(1+1/L\) times the symmetric convex hull of earlier rows, with \(L\) the path length. Common linear transfers give a factor \((1+1/L)^L<3\) for directional support. An exchange at returned basis coordinate of absolute value above two more than doubles the absolute determinant. At termination the \(a\) actual basis rows \(b_i\) give \(H=36a\sum_i b_i b_i^\mathsf T\), between the maximum squared directional reading and \(36a^2\) times that maximum in every direction. Use \(H\) in the same Schur fit. The volume increase per retained row in dimension \(w\) is at least a factor \(1+(2L+1)^{-w}\), so acquisition costs \((2L+1)^{O(w_*)}\) times polynomial graph and bit work, with \(w_*\) the largest rank encountered in any directional query, including failed exchanges. [Feature windows](../WEIGHTED_FEATURE_WINDOWS.md) · [Awerbuch and Kleinberg, §2.3](https://www.cs.cornell.edu/~rdk/papers/OLSP.pdf)

Set \(S=\max(4R,1)\), \(\tau=1/(100S)\), \(\lambda=(\tau/16)^2\) and \(P=C(C+\lambda I)^{-1}\). Since \(\lambda^2t/(t+\lambda)^2\le\lambda/4\) for \(t\ge0\), \(\|(I-P)v\|\le\sqrt\lambda/2\). Round entries symmetrically with grid step \(\tau/(100mS)\). The rounded matrix's eigenspace for eigenvalues at least \(1/2\) lies within projector error \(\tau/(4S)\) of a computable rational \(h\)-plane \(E\), by rational symmetric eigenvalue isolation. Every protected \(v\) of grade \(g\) has distance at most \(\tau\) from \(E\). One computes all required planes without scanning grades. After dependent nuisance columns are removed, the regression Gram is generically invertible (at \(g=-1\)). Off its determinant roots, entries of \(P\) are rational functions of \(g\). Isolate their crossings of the grid thresholds in \([-1,1]\), processing equality points and singular grades separately at their actual ranks. The number of cells and the bit cost are polynomial in the moment data, \(m\) and numerical \(S/\tau\). [One-parameter sign cells](../research-audits/dyadic-single-row/REAL_PARAMETER_FAMILIES_NEAR_AN_ORIGINAL_SHORTEST_WORD.md)

For each integer-containing cell, sweep the coordinate projections of \(FL\). Intersect each projected lattice with the preceding integer affine hull times one free coordinate. Keep the hull through the ellipsoid \(\|z\|^2/R^2+\operatorname{dist}(z,\operatorname{pr} E)^2/\tau^2\le2\), using one closest point per parity class. Every protected prefix passes. Differences between feasible prefixes have norm at most \(S\) and distance below \(4\tau\) from a space of dimension at most \(h\). In any \(s\)-minor with \(s>2h\), expansion along that space bounds the absolute determinant by \(2^s S^h(4\tau)^{s-h}<1\). Integrality forces the minor to vanish. The parity calls have rank at most \(2h+1\). Reset each hull from its bounded witnesses. At the last coordinate invert \(F\) on the hull and solve for its least nonzero original word, if present. Process cells in grade order until all grades below the best verified word are covered. At the true minimum its cell must recover a first. After moment acquisition the cost is \(2^{O(h_*+1)}\) times the preceding polynomial, where \(h_*\) includes all processed cells through the minimum, including cells for empty grades. [Parity-CVP hulls and prefix search](../research-audits/dyadic-single-row/PARITY_CVP_FOR_AFFORDABLE_AFFINE_HULLS.md)


First multiplicity can be removed from this last test on the full box. With \(N\) independent scores \(|v_i|\le K\) through the incumbent, draw \(w_i\) independently and uniformly from \(1,\ldots,A=8NK+1\). Set \(c=NAK\), choose an integer \(p>2c\) of polynomial numerical size, and refine the grade to \(p q+[c+w^\mathsf Tv]_p\), omitting zero. At a first the residue is unwrapped. Fix all but one weight. The least value on each score slice is a line in that weight, and their lower envelope has at most \(2K\) breakpoints. A union bound gives a unique earliest word with probability above \(3/4\). One residue counter modulo \(p\) suffices for the joint moments by summing coordinate powers on arithmetic progressions and convolving. On every draw, cover refined grades below \(p\) times the current original incumbent. Even after isolation, off-grade residuals can give large fitted dimension. [Bounded integral isolation](../research-audits/global-unconditional-audit-2026-12-06/BIASED_INTEGRAL_ISOLATION_AND_SINGLETON_FIRST_SHELL_CHAMBERS.md)


A primitive polynomial equation in the quartic rotation reading and the real Hermitian profile gives a complete original-word list at the universal unary first cap, with polynomially many possible rotation orbits. On a first-preserving priced graph the equation can come from the last canonical quotient of the integral feature module. At one unknown prime, determinants of actual affordable differences identify the places to try, and testing a saturated enlargement limits the number of precision steps to logarithmic depth under the bounded chart. A named profile by itself still leaves a realization problem. [Curve and prime acquisition](../research-audits/dyadic-single-row/ONE_QUARTIC_INTEGER_READING_FOR_ORIGINAL_SHORTEST_ORBIT_FIBERS.md#reading-a-curve-in-the-quartic-and-the-real-profile) · [Realized first-profile families](../research-audits/dyadic-single-row/SHORTEST_PROFILE_ALLOCATION_AUDIT.md#realized-families-at-one-first-profile)

A measured covariance gives another original decision operation. A small transverse residual can be priced after acquiring both a low-dimensional plane and a native metric. With literal finite coordinate tables, one complete physical list per occupied label suffices when its total prediction error is below the certified threshold. In either case a complete miss supplies a strict cut at the same query; a failed residual test leaves the cap open. [Physical residuals at the same query](../research-audits/global-unconditional-audit-2026-12-06/LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md#physical-residuals-at-the-same-query)

## 20. The acquired workflow and original minimum search

Fix the original incumbent, protected domain, exceptions and budget before a cap search. A completed affine list decides its closed cap at the declared confidence, including ties. An inconclusive moment, covariance or content test leaves its cap undecided. Keep each valid cut only on its proved domain through its certified ceiling; a primitive-tag cut protects every first there. If a candidate has grade \(v\), a valid lower bound \(\gamma\le\mu\) certifies it when \(v-\gamma\) is less than the original grade spacing.

For Section 6 the metric and objective are fixed before the cap. If \(\Phi(\mu)\) exceeds one by the stated optimization error on an occupied first-bearing branch, the test passes at every cutoff through \(\mu\). Its stored passing cutoff is at least \(\mu\); the completed scalar lists and original fibers then give a first. A word found by a different test at this larger cutoff still needs its own optimality certificate.

Convex optimization, rational normal forms and algebraic extraction have their stated classical costs. Charge the quantum preparation and confidence budgets of Chapters 31 and 35, all false branches and every original fiber. In (47.150) and (47.158) the residue-plane inverse requires \(b=O(\log N)\) for the strict quasipolynomial bound; the controlled first and replacement dimensions are four and eight. Equation (47.166) requires positive labels \(D=O(\log^2N)\). Other ordinary sections allow dimension \(O(\log^2(2N))\) for a single-exponential solve. The number of adaptive refinements and the cost of producing their input banks remain additional. Sections 19D–19I charge all complete affine decoders, original lifts and height resets; (47.223) gives the all-target length approximation. Sections 19J–19N give separate tests with their own support, score or integral-fiber budgets.

Section 19O prices the smaller response count at each path cut. On the direct original-coordinate source it instead prices the first bidegree giving a relation on the packed word and ordinal, together with the actual budget states and cells. Other moment tests pay the scalar degree and Gram cross rank or the largest fitted dimension through the first grade. Section 19J prices the centered source after subgroup restriction and bounds the first signal of the unconditioned low-degree feature space. A uniform quasipolynomial exact-search bound at the first grade remains open. The [current results summary](RESULTS_AND_REMAINING_GAP.md) gives the explicit resource limits of the proved algorithms.

### Sources and attribution

The bounded optimizer and retained-target extension are developed in [Bounded integer-gap joint trace certificates](../research-audits/global-unconditional-audit-2026-12-06/BOUNDED_INTEGER_GAP_JOINT_TRACE_CERTIFICATES_AND_ORIGINAL_READOUT.md). The exact calibration and its optimal same-cap continuous comparison are in [Degree-four finite-cap certificates](../research-audits/global-unconditional-audit-2026-12-06/DEGREE_FOUR_FINITE_CAP_CERTIFICATES_AND_CONTINUOUS_MEAN_COMPARISON.md). The [all-level grid-SOS boundary](../research-audits/global-unconditional-audit-2026-12-06/ALL_LEVEL_GRID_SOS_BOUNDARY.md) and [integer-interval certificates](../research-audits/global-unconditional-audit-2026-12-06/INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md) are earlier arithmetic antecedents; their whole-coset degree statements are not silently transferred to additional source-built chambers.

The scalar completion and balanced-center formulas are in [Schur reduction](../research-audits/global-unconditional-audit-2026-12-06/SCHUR_REDUCTION_OF_JOINT_MEAN_METRICS_TO_ORIGINAL_AFFINE_READOUT.md), with the current public peer [unary-ball analysis](../research-audits/dyadic-single-row/EXACT_UNARY_BALLS_FROM_JOINT_MEAN_METRICS_ON_AFFINE_CAPS.md). The [simultaneous carry-box calculation](../research-audits/global-unconditional-audit-2026-12-06/SIMULTANEOUS_CARRY_BOXES_AND_ORIGINAL_LINEAR_EQUATION_GATES.md) keeps the actual index and original metric. The complete unary decoder is the established [affine-2g theorem](../research-audits/dyadic-single-row/AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md).

The quotient list contract and small physical fibers are the public peer [polynomial-tag last-quotient theorem](../research-audits/dyadic-single-row/DECODING_A_POLYNOMIAL_TAG_ON_THE_LAST_CANONICAL_QUOTIENT.md) and [conjugate-reading fiber theorem](../research-audits/dyadic-single-row/SMALL_PHYSICAL_FIBERS_OF_LAST_QUOTIENTS_OF_CONJUGATE_READINGS.md). The exact two-/three-reading module and chamber covariance above expand [Conjugate-tag modules and bounded certificates on actual carry chambers](../research-audits/global-unconditional-audit-2026-12-06/CONJUGATE_TAG_MODULES_AND_BOUNDED_CERTIFICATES_ON_ACTUAL_CARRY_CHAMBERS.md). The chapter dependency record preserves its reviewed proof pin and the editorial-only publication transformation; its operative derivations are included here.

The fixed-row union of unary lists and the rational whole-weight hypograph cuts are developed in [Bounded conjugate scalar menus and input affine-move banks](../research-audits/global-unconditional-audit-2026-12-06/BOUNDED_CONJUGATE_SCALAR_MENUS_AND_INPUT_AFFINE_MOVE_BANKS.md), including its entire-shape appendix. The natural-dual acquisition and quantitative normalization argument are proved in [Positive dual moments from an automatic SOS Gram bound](../research-audits/global-unconditional-audit-2026-12-06/POSITIVE_DUAL_MOMENTS_FROM_AN_AUTOMATIC_SOS_GRAM_BOUND.md). The [low-rank dual proof](../research-audits/global-unconditional-audit-2026-12-06/LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md) supplies the exact fiber and priced-cut operation and robust support-function search.

[Exact integer-gap separation and flat original-word readout](../research-audits/global-unconditional-audit-2026-12-06/EXACT_INTEGER_GAP_SEPARATION_AND_FLAT_ORIGINAL_WORD_READOUT.md) proves the complete integer-index oracle and original-coordinate atom/cut accounting. Flat extension itself is the theorem of [Curto--Fialkow, Theorems 1.1--1.2](https://cs.newpaltz.edu/~fialkowl/files/kmoment.pdf); the multiplication-algebra approach is developed in [Laurent--Rostalski, Theorem 8 and Section 2.2](https://optimization-online.org/wp-content/uploads/2010/08/2705.pdf). The repository's earlier Hankel and exact-inertia constructions are credited in that analytical source. No novelty is claimed for flat extraction.

The two new moment-cap mechanisms are proved in [Inverse-covariance affine cap oracles and Schur residual readout](../research-audits/global-unconditional-audit-2026-12-06/INVERSE_COVARIANCE_AFFINE_CAP_ORACLES_AND_SCHUR_RESIDUAL_READOUT.md) and [Content-normalized native moment caps and original-word cuts](../research-audits/global-unconditional-audit-2026-12-06/CONTENT_NORMALIZED_NATIVE_MOMENT_CAPS_AND_ORIGINAL_WORD_CUTS.md). Their operative list imports are the preceding affine-2g theorem and [the complete integral unary ball through ten](../research-audits/dyadic-single-row/A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md). The deterministic grade-one terminal uses the prescribed-generator theorem of Lenstra--Silverberg under the proved ideal equality; the [public Hermitian covariance audit](../research-audits/dyadic-single-row/HERMITIAN_COVARIANCE_AUDIT.md) records its distinction from a general prescribed-norm or cofactor search. These imports supply complete lists and their confidence costs; the actual-image, content and old-query arguments are given above.

The homogeneous-tag inverse and the controlled first projector operation are developed in [One homogeneous quartic tag and small-residue original fibers](../research-audits/global-unconditional-audit-2026-12-06/ONE_HOMOGENEOUS_QUARTIC_TAG_AND_SMALL_RESIDUE_ORIGINAL_FIBERS.md) and [A controlled first projector cut at rational covariance rank eight](../research-audits/global-unconditional-audit-2026-12-06/A_CONTROLLED_FIRST_PROJECTOR_CUT_AT_RATIONAL_COVARIANCE_RANK_EIGHT.md). These independently reviewed analytical results are locally committed at this revision. The complete quartic inverse, orbit-score preparation and real-dyadic four-square compiler remain their explicit operative predecessors.

The primitive-domain improvement is proved in [Primitive homogeneous quartic tags at a linear score modulus](../research-audits/global-unconditional-audit-2026-12-06/PRIMITIVE_HOMOGENEOUS_QUARTIC_TAGS_AT_LINEAR_SCORE_MODULUS.md). Its local-frame and two-digit unit-loss antecedent is [Four binary digits for quartic rotation labels](../research-audits/dyadic-single-row/FOUR_BINARY_DIGITS_FOR_QUARTIC_ROTATION_LABELS_AND_SEARCHING_SMALL_RESIDUE_SETS.md); the complete finite-unit inverse is the preceding quartic source.

[Query-specific native refactorizations and projection optimization](../research-audits/global-unconditional-audit-2026-12-06/QUERY_SPECIFIC_NATIVE_REFACTORIZATIONS_AND_PROJECTION_OPTIMIZATION.md) proves the sharp PSD-maximization rank and common-field rational approximation. [Signed low-rank objectives and priced compression](../research-audits/global-unconditional-audit-2026-12-06/SIGNED_LOW_RANK_OBJECTIVES_ON_NATIVE_COVARIANCES_AND_PRICED_COMPRESSION.md) supplies the explicit full-class center, signed optimizer and minimization theorem. Its compression import is [the trace-constrained dyadic-tower theorem](../research-audits/dyadic-single-row/TRACE_CONSTRAINED_RATIONAL_COVARIANCE_COMPRESSION_ALONG_THE_DYADIC_TOWER.md). The small-label theorem, including the complete skew-series lifting and conjugation descent, is [Uniform small-label conjugate kernels](../research-audits/global-unconditional-audit-2026-12-06/UNIFORM_SMALL_LABEL_CONJUGATE_KERNELS_BY_SKEW_SERIES.md). None of these composition statements removes the old-query verification or the separate first-bearing hypothesis.

Section 19D develops [Quasipolynomial affine ideal balls at every fixed determinant multiple](../research-audits/dyadic-single-row/QUASIPOLYNOMIAL_AFFINE_IDEAL_BALLS_AT_EVERY_FIXED_DETERMINANT_MULTIPLE.md). Its input-derived equation and projective coefficient module come from [multiprime affine-ball interpolation](../research-audits/dyadic-single-row/MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md), using the [canonical evaluation lemma](../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration). The new complete residue cover is [the singular mixed-conjugate reader](../research-audits/dyadic-single-row/SINGULAR_MIXED_CONJUGATE_EQUATIONS_AT_BOUNDED_ORIGINAL_SCORE_PRECISION.md), whose finite integral-linear backend is [the mixed-conjugate precision theorem](../research-audits/dyadic-single-row/DOUBLING_PRECISION_ON_MIXED_CONJUGATE_EQUATIONS_WITH_A_UNIT_PARTIAL.md). The last affine lift uses the original target and metric. The certified implementation uses Theorem B(a) on the narrower residue cosets in Section 19H.

Section 19E develops [Weighted odd-Witt banks and complete growing-radius affine balls](../research-audits/global-unconditional-audit-2026-12-06/WEIGHTED_ODD_WITT_BANKS_AND_COMPLETE_GROWING_RADIUS_AFFINE_BALLS.md) and [Unary SVP and CVP approximation from growing-radius lists](../research-audits/global-unconditional-audit-2026-12-06/UNARY_SVP_CVP_APPROXIMATION_FROM_GROWING_RADIUS_LISTS.md). The actual coefficient module, Gaussian determinant, rational cutoff and partition estimates are the earlier [shared odd-Witt interpolation](../research-audits/global-unconditional-audit-2026-12-06/SHARED_ODD_WITT_INTERPOLATION.md) theorem. The downward-closed Hasse count composes that acquired bank with the singular reader above. The length constants in (47.185) are the pinned primary [B(b) and B(c) statements](https://raw.githubusercontent.com/anthropics/formal-math/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean), with their [rank-explicit clock and correct-or-reported-failure convention](https://raw.githubusercontent.com/anthropics/formal-math/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean). The exact and approximate conclusions use the unchanged original metric.

Section 19H develops [Complete affine balls in every fixed cyclotomic module rank](../research-audits/dyadic-single-row/COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md). Its independent representative argument and transported deficient chains extend the joint-image formation beyond curves, retaining the full-source coefficient module and singular reader above. The constant-accuracy section transfer uses [the compact cubic-section construction](../research-audits/dyadic-single-row/UNIVERSAL_CYCLOTOMIC_CUBE_SECTIONS_AND_THE_COST_OF_SHORTEST_WORD_SEARCH.md). At fixed rank and fixed radius multiple, a successful run certifies the entire list by classical replay of its filtration answers.

Section 19I develops the [Gaussian affine-list decoder](../research-audits/dyadic-single-row/GAUSSIAN_SAMPLING_AND_LINEAR_RADIUS_GAIN_FROM_AFFINE_IDEAL_LISTS.md), [canonical-quotient and successive-minimum extension](../research-audits/dyadic-single-row/QUOTIENT_GAUSSIANS_AND_ALL_SUCCESSIVE_MINIMA_AT_FIXED_CYCLOTOMIC_RANK.md), and [height reduction with uniform sublinear approximation](../research-audits/dyadic-single-row/HEIGHT_REDUCTION_FOR_CYCLOTOMIC_BALLS_AND_UNIFORM_SUBLINEAR_APPROXIMATION.md). The primary finite Fourier contract is Construction 28.3 and Appendix B of [the pinned lattice paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf); the Gaussian mass input is [Regev–Stephens-Davidowitz, reverse Minkowski theorem](https://annals.math.princeton.edu/2024/199-1/p01). The explicit unary factor above substitutes the already acquired Section 19E cutoff into (47.214); it does not require the later uniformization.

The quantitative field algorithms, canonical filtration, exact rational convex implementation, ordinary CVP and complete affine decoding retain their already proved contracts. This chapter develops the certificate and natural-moment alternatives together, including their exact original terminals. It supplies neither arbitrary thin SDP feasibility nor a universal termination theorem for repeated original cuts. The algorithms developed here are analytical, not an implemented performance evaluation.
