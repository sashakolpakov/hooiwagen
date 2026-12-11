# Finite-cap arithmetic certificates and original-word recovery

Alexander Kolpakov — Advent 2026

Working Chapter 47, 11 December 2026.

[Chapter 46](CONVEX_ORIGINAL_CAPS_AND_ACQUIRED_EQUATIONS.md) acquired a metric whose evaluation bound holds throughout a continuous convex cap. Actual lattice words satisfy additional arithmetic inequalities: an integer \(t\) always has \(t(t-1)\ge0\), although the real interval between zero and one does not. This chapter uses such information in a finite polynomial certificate and retains the exact original source and objective.

There are now two acquired outcomes. A passing metric has a complete original-word algorithm: a canonical prefix, a scalar affine-ball list, or a small physical-fiber search. In a specifically constructed scalar-menu class, every failed test instead supplies exact rational normalized positive moment data whose original mean energy is at most the queried grid grade plus one quarter of the grade spacing. This second outcome is obtained by an explicit classical convex computation, without assuming a representing measure or a hidden shortest shell.

The moment data have further exact terminals. Small covariance rank leads to an original closest-vector problem; flat moments admit complete atom extraction; a negative polynomially weighted integer gap gives an original-valid cut. Two additional tests acquire a scalar inverse-covariance metric or an integral content-normalized statistic from the same query. When their measured gates pass, complete unary lists and actual original inverses return a competitor or a cap-valid cut negative at that unchanged query. We prove the formation, readout and bit costs, with every zero exclusion, false candidate and list-completeness error charged. For the homogeneous marked-lattice task, a certified score frame also gives one orbit-constant quartic tag with a complete inverse on every written small affine tag plane. A controlled first covariance replacement retains one projector statistic at rank at most eight; cuts obtained from a later replacement are still tested at the unchanged original query. A primitive-domain version reduces the tag modulus to a linear function of the certified score bound while retaining every first. Covariance objectives can be optimized before exact low-rank compression, and small positive conjugate labels give a separate complete linear-fiber reader.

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

The move bank itself must be acquired. One priced construction is the public [low-rank affine-move portfolio](../../research-audits/dyadic-single-row/LOW_RANK_AFFINE_MOVES_AND_NECESSARY_INEQUALITIES_ON_FIRST_WORDS.md). For completeness, let \(M_0\) be a nonzero written ordinary rank-\(k\) correction lattice with \(k\ge1\), let \(m_0=\mu(M_0)\), and verify \(\|A\|_{q\to q}\le C\). Through an incumbent at most \(m_0\), every lowering correction satisfies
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

This is a benchmark only for a metric valid on the whole continuous box and for the displayed determinant sufficient gate. An original-energy cap can remove its corners. Lattice-valid predicates may fail at those corners even when they protect every actual target. Neither case is covered by this lower bound. No restriction on every possible last-quotient terminal is inferred.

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

The one-step cost is \(2^{O(k)}\) times a fixed polynomial in the written source and moment bits. For \(k=O(\log^2(2d))\), this is strict quasipolynomial. Every false and forbidden-point case is included.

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

The cuts (47.110), (47.112), (47.116) are valid on all allowed original words and can be frozen across later grades. Predicates valid only on a retained first subset retain their separately recorded exceptions and target scope. All budgets and the compensation in (47.71) stay fixed during an original-grade search. Passing primal objectives are monotone in the exact nested class; approximate output metrics need not be.

For a prescribed portfolio, total cost is the sum of the expanded classical optimization costs and the paid source preparation, scalar lists and original CVP calls. In particular \(s=O(\log d)\), quasipolynomially many written cuts and trials, and the stated polynomial-logarithmic budget heights give quasipolynomial expanded work with a fixed original-bit exponent. A potentially long adaptive sequence has no asserted bound. Confidence is allocated to all inherited randomized or quantum preparation/readout calls; the new rational convex and algebraic operations themselves are deterministic.

## 18. A scalar covariance supplies an affine-ball test

The previous terminals inspect ordinary covariance rank or higher moment structure. There is also a test that uses one field-valued covariance while keeping the original moment query unchanged. Its metric and arithmetic image are always computable. A strict comparison with the actual ideal scale supplies an initial complete affine-ball test; an exact source value grid can strengthen it.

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
Equality holds at \(e=c^{-1}\). Moving the center from \(L_1m\) adds a nonnegative squared distance. Therefore (47.128) is exactly the condition that this scalar invariant ball can have radius strictly above its old expected energy while staying within the imported \(2g\) bound. This is a comparison within this fixed-feature mechanism, not an assertion about other features or other complete readers.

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
The new list contains the original word \(1\). This separates the two acquired tests on the same easy source and query; it supplies no general passing guarantee. The [standalone value-grid proof](../../research-audits/global-unconditional-audit-2026-12-06/ACTUAL_SOURCE_VALUE_GRIDS_AND_INVERSE_COVARIANCE_CAP_TESTS.md) records the full source, boundary and confidence contract.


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

The second construction uses uncentered native moments and integrality. It always forms a quadratic statistic integral on an actual source section. A measured expectation below eleven permits a complete finite list; an expectation below two has a deterministic variant.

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

Here the all-input score construction concerns the original homogeneous marked-lattice shortest-vector problem, of native rank \(r\), field degree \(N\) and ordinary dimension \(d=rN\). Thus \(q(y)=y^{\mathsf T}Gy\) in the actual integer coordinates; this original norm and its ties are retained. The paid [orbit-score construction](../../TIGHT_ORBIT_READINGS.md) acquires a square integral nonsingular matrix \(S\), with its rows grouped into \(r\) signed root orbits, and an actual nonzero incumbent of grade \(U_0\). It supplies an explicit integer score bound \(Q=O_r(d^4)\) at fixed native rank. Check the orbit identities, the incumbent and, for every row \(s_i\),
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
A tag residue modulo \(q_{\rm tag}R'\) therefore specifies at most one possible exact bounded tag, obtained by centering the coefficients. The [complete quartic inverse](../../research-audits/dyadic-single-row/ONE_QUARTIC_INTEGER_READING_FOR_ORIGINAL_SHORTEST_ORBIT_FIBERS.md) lists every bounded \(w\) for that exact tag in deterministic polynomial written time, including false tags. It keeps the automorphism unit in its ramified normalization; it assumes neither a supplied valuation nor a unit tag. Exact unpacking, original membership, nonzeroness and the ORIGINAL norm filter the list. An exact tag has at most \(2M\) roots, possibly several original rotation orbits; all are checked.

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
If \(c=0\), positivity implies \(\Sigma_F=0\), and the point inverse applies directly. Otherwise \(c\) is totally positive. The already proved [real-dyadic four-square compiler](../../research-audits/original-target-2026-12-05/continuation/FOUR_SQUARE_COMPILER_AUDIT.md) acquires the four \(b_j\) in classical Las Vegas expected polynomial bit time, with recognized bounded-clock amplification.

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

## 20. The acquired workflow and original minimum search

The inputs specify a finite computation. The following version retains unresolved outcomes rather than treating them as original infeasibility.

~~~text
Acquire the actual affine source, original metric and permitted row bank.
Pool first-only exceptions; fix valid predicates, physical order and budgets.
Choose the structural comparison point and radial budget before energy search.
For each paid branch and queried original grid grade U:
    Optimize the natural scalar-menu primal with its derived Gram bound.
    If a verified menu passes:
        store it for its complete scalar-list/original-fiber terminal.
    Otherwise:
        acquire exact rational PSD normalized moments, ell(q) <= U + delta/4;
        run the all-integer-gap separator;
        if a negative localizer is found, return its valid cut;
        else test the paid covariance-rank and exact flatness terminals;
        acquire covariance/content tests for the applicable source interfaces;
        on a passing gate, run the complete lists and actual original inverses;
        if a bounded homogeneous tag and PSD tag moments are available:
            read its measured covariance plane when affordable;
            optionally read the controlled first and rank-eight replacement planes;
            on the primitive domain, use the smaller modulus and retain that restriction;
            optionally optimize a written covariance objective before compression;
            test every replacement-derived cut at the unchanged OLD query;
        read an acquired small-label linear equation at its separate fiber cost;
        return each verified original competitor or valid cut obtained;
        record every cap cut's validity ceiling and completeness confidence;
        if none applies, record an unresolved moment outcome.
Compare all verified words in the original objective.
Count every repeated optimization, cut insertion and quantum readout.
~~~

A moment outcome or a failed covariance/content gate is not a NO certificate for the existence of original words through \(U\). It must not be treated as evidence that the original cap is empty in an exact-feasibility bisection. In particular the one-sided metric search of Section 6 stores a passing grade at least the unknown first grade; an arbitrary atom below that larger grade cannot replace the passing decoder's coverage proof.

For the scalar menu there is nevertheless the same robust metric search. The class and objective are fixed before \(U\); lowering \(U\) preserves every certificate. If the exact optimal \(\Phi(\mu)\) exceeds one by the declared additive optimization error at an occupied first-bearing branch, every query through \(\mu\) returns a passing menu. The sentinel invariant of Section 6 then gives a final stored grade at least \(\mu\). Its complete scalar lists and actual original fibers recover a first. The new dual alternatives are available at failed trials, but this proof does not need to reinterpret them as feasibility answers.

Before inserting a NO-based cap cut from Sections 18--19B, retain its exact validity domain and ceiling. The primitive-tag reader protects only the primitive queried cap, which contains every first; its NO does not exclude nonprimitive competitors. A cap cut may refine a search on its protected domain at that grade or below; it cannot be silently reused at a higher grade. These tests supply an old-query separator without a representing measure, but their conditional gates do not replace the first-bearing margin used by the metric-search proof.

For a separately returned competitor of grade \(v\), a valid lower bound \(\gamma\le\mu\) with \(v-\gamma<\delta\) certifies \(v=\mu\), because original grades are \(\delta\)-spaced. A first returned at \(U=\mu\), a candidate accompanied by this gap certificate, or a passing menu on a protected first-bearing branch is therefore an exact original recovery. Merely having positive moments, a small mean energy or a measure supported on integer words is not an independent optimality certificate above the first grade.

All new convex optimization, moment separation, rational normal forms, covariance/content formation and flat algebraic extraction are classical. Source preparation retains Chapters 31 and 35's proved quantum costs and declared confidence. A passing menu uses \(h\) complete unary lists and their actual ordinary fibers; no hidden native-\(h\) call is introduced. The inverse-covariance test adds the unary affine lists and ordinary inverse dimensions in (47.136); the content test adds the unary grade-ten lists and shared-budget tuples in (47.146), with a fully classical grade-one option. The homogeneous-tag plane inverse adds (47.150) after its charged certified-score preparation; the controlled first-step mixture uses the existing classical expected-polynomial four-square compiler. Its first plane has dimension at most four and its replacement plane at most eight, but an additional old-query negativity test remains necessary. The smaller primitive-tag inverse has the cost (47.158) on its retained domain. The objective suppliers in (47.160) have classical expected polynomial bit cost and exact output identities; original-plane readout remains additional. The linear-conjugate reader adds (47.166) for an acquired equation containing a first. The original polynomial-prefix option retains its separate native-\(u\) canonical cost (47.33). “One terminal” never means one internal quantum invocation.

For \(s=O(\log d)\), the physical monomial counts \(W\) and \(p\le W^2\) are strict quasipolynomial. With a quasipolynomial paid bank/cut count, appropriately bounded expanded bit lengths, \(h=O(\log^2d)\), and any additional ordinary inverse-fiber dimensions also bounded by \(O(\log^2(2N))\), the stated operations have quasipolynomial total cost with a fixed exponent on the separate original height. For the homogeneous-tag residue-plane inverses (47.150) and (47.158), impose the separate bound \(b=O(\log N)\) to retain the strict \(2^{O(\log^2 N)}\) clock; the controlled first and replacement dimensions four and eight satisfy this condition automatically. For (47.166), impose \(D=O(\log^2N)\) on the positive odd numerical labels. No numerical original-energy scan, large integer-gap scan or implicit uncharged atom table occurs. The number of adaptive refinements is an additional parameter, not a consequence of the objective penalty.

The completed advance is that failure in the constructed scalar-menu class now yields exact, normalized, positive original-energy moments on every input satisfying its source interfaces. The exact word-or-cut operations use that data without assuming an occupied center or a shortest-shell value lattice. The new covariance and content statistics are acquired from these moments; their strict measured gates give further complete original word-or-old-query-cut operations. What remains is a uniformly affordable way to force a passing terminal or a first-bearing menu. Singleton occupancy alone does not force flatness; an exact covariance rank is not a numerical near-rank; a cut that raises one dual witness's cost does not bound the number of future witnesses.

### Sources and attribution

The bounded optimizer and retained-target extension are developed in [Bounded integer-gap joint trace certificates](../../research-audits/global-unconditional-audit-2026-12-06/BOUNDED_INTEGER_GAP_JOINT_TRACE_CERTIFICATES_AND_ORIGINAL_READOUT.md). The exact calibration and its optimal same-cap continuous comparison are in [Degree-four finite-cap certificates](../../research-audits/global-unconditional-audit-2026-12-06/DEGREE_FOUR_FINITE_CAP_CERTIFICATES_AND_CONTINUOUS_MEAN_COMPARISON.md). The [all-level grid-SOS boundary](../../research-audits/global-unconditional-audit-2026-12-06/ALL_LEVEL_GRID_SOS_BOUNDARY.md) and [integer-interval certificates](../../research-audits/global-unconditional-audit-2026-12-06/INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md) are earlier arithmetic antecedents; their whole-coset degree statements are not silently transferred to additional source-built chambers.

The scalar completion and balanced-center formulas are in [Schur reduction](../../research-audits/global-unconditional-audit-2026-12-06/SCHUR_REDUCTION_OF_JOINT_MEAN_METRICS_TO_ORIGINAL_AFFINE_READOUT.md), with the current public peer [unary-ball analysis](../../research-audits/dyadic-single-row/EXACT_UNARY_BALLS_FROM_JOINT_MEAN_METRICS_ON_AFFINE_CAPS.md). The [simultaneous carry-box calculation](../../research-audits/global-unconditional-audit-2026-12-06/SIMULTANEOUS_CARRY_BOXES_AND_ORIGINAL_LINEAR_EQUATION_GATES.md) keeps the actual index and original metric. The complete unary decoder is the established [affine-2g theorem](../../research-audits/dyadic-single-row/AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md).

The quotient list contract and small physical fibers are the public peer [polynomial-tag last-quotient theorem](../../research-audits/dyadic-single-row/DECODING_A_POLYNOMIAL_TAG_ON_THE_LAST_CANONICAL_QUOTIENT.md) and [conjugate-reading fiber theorem](../../research-audits/dyadic-single-row/SMALL_PHYSICAL_FIBERS_OF_LAST_QUOTIENTS_OF_CONJUGATE_READINGS.md). The exact two-/three-reading module and chamber covariance above expand [Conjugate-tag modules and bounded certificates on actual carry chambers](../../research-audits/global-unconditional-audit-2026-12-06/CONJUGATE_TAG_MODULES_AND_BOUNDED_CERTIFICATES_ON_ACTUAL_CARRY_CHAMBERS.md). The chapter dependency record preserves its reviewed proof pin and the editorial-only publication transformation; its operative derivations are included here.

The fixed-row union of unary lists and the rational whole-weight hypograph cuts are developed in [Bounded conjugate scalar menus and input affine-move banks](../../research-audits/global-unconditional-audit-2026-12-06/BOUNDED_CONJUGATE_SCALAR_MENUS_AND_INPUT_AFFINE_MOVE_BANKS.md), including its entire-shape appendix. The natural-dual acquisition and quantitative normalization argument are proved in [Positive dual moments from an automatic SOS Gram bound](../../research-audits/global-unconditional-audit-2026-12-06/POSITIVE_DUAL_MOMENTS_FROM_AN_AUTOMATIC_SOS_GRAM_BOUND.md). The [low-rank dual proof](../../research-audits/global-unconditional-audit-2026-12-06/LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md) supplies the exact fiber and priced-cut operation and robust support-function search.

[Exact integer-gap separation and flat original-word readout](../../research-audits/global-unconditional-audit-2026-12-06/EXACT_INTEGER_GAP_SEPARATION_AND_FLAT_ORIGINAL_WORD_READOUT.md) proves the complete integer-index oracle and original-coordinate atom/cut accounting. Flat extension itself is the theorem of [Curto--Fialkow, Theorems 1.1--1.2](https://cs.newpaltz.edu/~fialkowl/files/kmoment.pdf); the multiplication-algebra approach is developed in [Laurent--Rostalski, Theorem 8 and Section 2.2](https://optimization-online.org/wp-content/uploads/2010/08/2705.pdf). The repository's earlier Hankel and exact-inertia constructions are credited in that analytical source. No novelty is claimed for flat extraction.

The two new moment-cap mechanisms are proved in [Inverse-covariance affine cap oracles and Schur residual readout](../../research-audits/global-unconditional-audit-2026-12-06/INVERSE_COVARIANCE_AFFINE_CAP_ORACLES_AND_SCHUR_RESIDUAL_READOUT.md) and [Content-normalized native moment caps and original-word cuts](../../research-audits/global-unconditional-audit-2026-12-06/CONTENT_NORMALIZED_NATIVE_MOMENT_CAPS_AND_ORIGINAL_WORD_CUTS.md). Their operative list imports are the preceding affine-2g theorem and [the complete integral unary ball through ten](../../research-audits/dyadic-single-row/A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md). The deterministic grade-one terminal uses the prescribed-generator theorem of Lenstra--Silverberg under the proved ideal equality; the [public Hermitian covariance audit](../../research-audits/dyadic-single-row/HERMITIAN_COVARIANCE_AUDIT.md) records its distinction from a general prescribed-norm or cofactor search. These imports supply complete lists and their confidence costs; the actual-image, content and old-query arguments are given above.

The homogeneous-tag inverse and the controlled first projector operation are developed in [One homogeneous quartic tag and small-residue original fibers](../../research-audits/global-unconditional-audit-2026-12-06/ONE_HOMOGENEOUS_QUARTIC_TAG_AND_SMALL_RESIDUE_ORIGINAL_FIBERS.md) and [A controlled first projector cut at rational covariance rank eight](../../research-audits/global-unconditional-audit-2026-12-06/A_CONTROLLED_FIRST_PROJECTOR_CUT_AT_RATIONAL_COVARIANCE_RANK_EIGHT.md). These independently reviewed analytical results are locally committed at this revision. The complete quartic inverse, orbit-score preparation and real-dyadic four-square compiler remain their explicit operative predecessors.

The primitive-domain improvement is proved in [Primitive homogeneous quartic tags at a linear score modulus](../../research-audits/global-unconditional-audit-2026-12-06/PRIMITIVE_HOMOGENEOUS_QUARTIC_TAGS_AT_LINEAR_SCORE_MODULUS.md). Its local-frame and two-digit unit-loss antecedent is [Four binary digits for quartic rotation labels](../../research-audits/dyadic-single-row/FOUR_BINARY_DIGITS_FOR_QUARTIC_ROTATION_LABELS_AND_SEARCHING_SMALL_RESIDUE_SETS.md); the complete finite-unit inverse is the preceding quartic source.

[Query-specific native refactorizations and projection optimization](../../research-audits/global-unconditional-audit-2026-12-06/QUERY_SPECIFIC_NATIVE_REFACTORIZATIONS_AND_PROJECTION_OPTIMIZATION.md) proves the sharp PSD-maximization rank and common-field rational approximation. [Signed low-rank objectives and priced compression](../../research-audits/global-unconditional-audit-2026-12-06/SIGNED_LOW_RANK_OBJECTIVES_ON_NATIVE_COVARIANCES_AND_PRICED_COMPRESSION.md) supplies the explicit full-class center, signed optimizer and minimization theorem. Its compression import is [the trace-constrained dyadic-tower theorem](../../research-audits/dyadic-single-row/TRACE_CONSTRAINED_RATIONAL_COVARIANCE_COMPRESSION_ALONG_THE_DYADIC_TOWER.md). The small-label theorem, including the complete skew-series lifting and conjugation descent, is [Uniform small-label conjugate kernels](../../research-audits/global-unconditional-audit-2026-12-06/UNIFORM_SMALL_LABEL_CONJUGATE_KERNELS_BY_SKEW_SERIES.md). None of these composition statements removes the old-query verification or the separate first-bearing hypothesis.

The quantitative field algorithms, canonical filtration, exact rational convex implementation, ordinary CVP and complete affine decoding retain their already proved contracts. This chapter develops the certificate and natural-moment alternatives together, including their exact original terminals. It supplies neither arbitrary thin SDP feasibility nor a universal termination theorem for repeated original cuts. The algorithms developed here are analytical, not an implemented performance evaluation.
