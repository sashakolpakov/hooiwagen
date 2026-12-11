# Finite-cap arithmetic certificates and original-word recovery

Alexander Kolpakov — Advent 2026

Working Chapter 47, 11 December 2026.

[Chapter 46](CONVEX_ORIGINAL_CAPS_AND_ACQUIRED_EQUATIONS.md) acquired a metric whose evaluation bound holds throughout a continuous convex cap. Actual lattice words satisfy additional inequalities. An integer \(t\), for example, always satisfies \(t(t-1)\ge0\), although real points between zero and one do not. This chapter allows a protecting metric to use that arithmetic information.

The construction has three distinct parts. First, acquire integrality on the entire written affine source. Second, optimize a finite, explicitly bounded class of polynomial certificates. Third, apply a complete original-word algorithm to the acquired metric. None of these parts presupposes the unknown finite shortest shell.

The new metric optimization is classical. Its final algorithm can be the canonical-prefix algorithm developed in [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md), the established unary affine-ball decoder, or a last canonical quotient followed by low-dimensional original-metric search. Which algorithm applies depends on the feature being protected.

A certificate degree and a budget are part of the written input. The resulting optimization is complete within that bounded class. It does not prove that the class passes on a first-bearing branch of every lattice. We will give an exact finite-cap example that passes, explain how first-only affine-move predicates enter without losing their exceptional words, and keep this remaining coverage requirement explicit.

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

## 2. Acquiring arithmetic inequalities and retaining exceptions

An affine reading \(\ell\) is integral on \(\mathcal L\) precisely when its value at the supplied offset and its values on the difference basis are integers. This is an exact rational test. For every written integer \(k\),
\[
 (\ell-k)(\ell-k-1)\ge0
 \tag{47.8}
\]
on all source words. Products of these gaps, squares, and nonnegative branch clauses are permitted when their degree and expanded list size are charged. A complete gap list over a numerical range \([-B,B]\) costs \(O(B+1)\) per reading; binary length alone does not pay that enumeration.

The published singleton-chamber construction supplies short integral readings with polynomial numerical first-word range on its declared successful preprocessing event. This is useful input to (47.8). It does not supply the actual values of those readings at the isolated word.

There is a second source of predicates that is valid only on firsts. Here “first” means a nonzero minimum of the original homogeneous lattice, even when the current branch is an affine section. For an affine or constrained original optimization problem, the move must preserve that original admissible domain before optimality implies the sign below. Preservation of the ambient lattice alone does not replace this requirement. Let \(A\) be an injective rational linear map preserving the original lattice, and let \(w\) be an actual original lattice word. Every original first \(x\) with \(Ax+w\ne0\) satisfies
\[
 q(Ax+w)-q(x)\ge0.
 \tag{47.9}
\]
The zero image is an exception, not evidence for this inequality. Solve \(Ax=-w\) rationally, test original membership and nonzeroness, and save any solution through the incumbent. For a finite move bank, put all such solutions in a separate candidate pool. Define \(\mathcal A\) to be the original firsts in the branch excluding that pool. Then every predicate (47.9) is valid on \(\mathcal A\). If an excluded word is first, it is already available for original comparison. Otherwise every first remains protected. No polynomial disjunction is needed.

The move bank itself must be acquired. One priced construction is the public [low-rank affine-move portfolio](../../research-audits/dyadic-single-row/LOW_RANK_AFFINE_MOVES_AND_NECESSARY_INEQUALITIES_ON_FIRST_WORDS.md). For completeness, let \(M_0\) be a written ordinary rank-\(k\) correction lattice, let \(m_0=\mu(M_0)\), and verify \(\|A\|_{q\to q}\le C\). Through an incumbent at most \(m_0\), every lowering correction satisfies
\[
 \|w\|\le(C+1)\sqrt{m_0}.
\]
Choose \(t=1+\lfloor2(C+1)\rfloor\). A closed ball of that radius contains at most one point in each coset of \(tM_0\): two would have distance both at most \(2(C+1)\sqrt{m_0}\) and at least \(t\sqrt{m_0}\). One exact rank-\(k\) CVP call per coset therefore lists all corrections, including ties. Exact fixed-rank SVP supplies \(m_0\). The price is
\[
 (1+C)^{O(k)}2^{O(k)}\operatorname{poly}(\text{written height},d).
 \tag{47.10}
\]
The numerical \(C\), every selected sublattice, and every rejected trial are charged. This proves acquisition of the predicates; it does not prove local optimality implies global optimality.

## 3. The whole-source coefficient module and the metric convention

For (47.4), acquire
\[
 \Lambda_g=\{P_0\in K[S]:\deg P_0\le T,\ 
                           P_0(g(Y(\mathcal L)))\subseteq R\}.
 \tag{47.11}
\]
This is integrality on the entire unbounded source. In actual integer coordinates, the composition has total degree at most \(e\). Its values on the Newton simplex
\[
 \alpha\in\mathbb Z_{\ge0}^d,\qquad |\alpha|\le e
 \tag{47.12}
\]
determine all forward differences. Integral values there are equivalent to integral values at every integer point, because all multivariate binomial coefficients are integers even at negative arguments. Clearing denominators and taking an integral dual by HNF gives \(\Lambda_g\).

The module has full native rank \(u\). Indeed a nonzero coefficient polynomial cannot vanish identically on the infinite image of a nonconstant affine line under \(g\circ Y\). The generic acquisition price is
\[
 (d+N+e+1)^{O(e+1)}\operatorname{poly}(\beta).
 \tag{47.13}
\]
This is independent of the auxiliary order \(s\). Faster unary q-ordering methods may be used under their established input hypotheses; they are not needed for the bound here.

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

Choose a nonzero \(P_0\) in the prefix. Then \(P_0(g(X))\) is a nonzero polynomial of degree at most \(e\). Classical exact factorization over the specified field lists all its roots in \(K\). Invert \(Y\), and test actual source membership, original clauses, original energy and nonzeroness. Constants, false field roots and empty inverse images are all charged. Every protected nonzero word through \(U\) is returned on the canonical algorithm's complete-success event.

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

The actual coefficient module is \(R^2\), and \(H=\operatorname{diag}(2,1/4)\) has ordinary determinant \(2^{-N}\). Its strict prefix is explicitly \(R(X-1)\), recovering the original word.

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
by applying \(T_h\) to its ordinary basis and taking all scalar rotations and HNF. If its ordinary rank is already at most \(2(h-1)\), direct exact physical CVP/SVP is affordable. Otherwise \(\Gamma_0\) has full native rank \(h\).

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

## 12. The acquired workflow and the remaining requirement

The input data now specify a finite computation:

1. Acquire an attained source, exact original objective, scalar packing or conjugate feature, and its whole-source integral coefficient module.
2. Fix the protected target interpretation, saved exceptions, polynomial predicates, SOS order and coefficient budget.
3. Optimize the bounded compatible mean class with exact rational cuts.
4. Search original grades by binary length with the appropriate strict optimum margin.
5. Use the polynomial-prefix, scalar affine-ball, or conjugate-fiber terminal and compare actual original words.

The ordinary polynomial degree controls the classical certificate Gram size. The feature controls the arithmetic module and quantum native rank. Original source height, all branch sizes, numerical degree parameters and every false call remain separate in the cost. Source preparation can use the quantum algorithms developed in Chapter 31 and [Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md); the new bounded optimization does not introduce another quantum primitive.

The missing universal implication is precise: one must show that a source-computable paid bank contains a first-bearing member whose written bounded certificate class passes one of these gates. A singleton first-shell chamber gives occupancy but not that inequality. A complete root or fiber algorithm gives readout but not a protecting metric. The degree-four example proves that arithmetic predicates can improve the metric class; it does not establish universal passage on high-minimum nonprincipal inputs.

### Sources and attribution

The bounded optimizer and retained-target extension are developed in [Bounded integer-gap joint trace certificates](../../research-audits/global-unconditional-audit-2026-12-06/BOUNDED_INTEGER_GAP_JOINT_TRACE_CERTIFICATES_AND_ORIGINAL_READOUT.md). The exact calibration and its optimal same-cap continuous comparison are in [Degree-four finite-cap certificates](../../research-audits/global-unconditional-audit-2026-12-06/DEGREE_FOUR_FINITE_CAP_CERTIFICATES_AND_CONTINUOUS_MEAN_COMPARISON.md). The [all-level grid-SOS boundary](../../research-audits/global-unconditional-audit-2026-12-06/ALL_LEVEL_GRID_SOS_BOUNDARY.md) and [integer-interval certificates](../../research-audits/global-unconditional-audit-2026-12-06/INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md) are earlier arithmetic antecedents; their whole-coset degree statements are not silently transferred to additional source-built chambers.

The scalar completion and balanced-center formulas are in [Schur reduction](../../research-audits/global-unconditional-audit-2026-12-06/SCHUR_REDUCTION_OF_JOINT_MEAN_METRICS_TO_ORIGINAL_AFFINE_READOUT.md), with the current public peer [unary-ball analysis](../../research-audits/dyadic-single-row/EXACT_UNARY_BALLS_FROM_JOINT_MEAN_METRICS_ON_AFFINE_CAPS.md). The [simultaneous carry-box calculation](../../research-audits/global-unconditional-audit-2026-12-06/SIMULTANEOUS_CARRY_BOXES_AND_ORIGINAL_LINEAR_EQUATION_GATES.md) keeps the actual index and original metric. The complete unary decoder is the established [affine-2g theorem](../../research-audits/dyadic-single-row/AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md).

The quotient list contract and small physical fibers are the public peer [polynomial-tag last-quotient theorem](../../research-audits/dyadic-single-row/DECODING_A_POLYNOMIAL_TAG_ON_THE_LAST_CANONICAL_QUOTIENT.md) and [conjugate-reading fiber theorem](../../research-audits/dyadic-single-row/SMALL_PHYSICAL_FIBERS_OF_LAST_QUOTIENTS_OF_CONJUGATE_READINGS.md). The exact two-/three-reading module and chamber covariance above expand [Conjugate-tag modules and bounded certificates on actual carry chambers](../../research-audits/global-unconditional-audit-2026-12-06/CONJUGATE_TAG_MODULES_AND_BOUNDED_CERTIFICATES_ON_ACTUAL_CARRY_CHAMBERS.md). The chapter dependency record preserves its reviewed proof pin and the editorial-only publication transformation; its operative derivations are included here.

The quantitative field algorithms, canonical filtration, rational ellipsoid implementation, exact CVP and complete affine decoding retain their already proved contracts. This chapter consolidates their stated interfaces and the bounded finite-cap construction. It does not claim a new general positivity oracle or a new unrestricted lattice-minimum theorem.
