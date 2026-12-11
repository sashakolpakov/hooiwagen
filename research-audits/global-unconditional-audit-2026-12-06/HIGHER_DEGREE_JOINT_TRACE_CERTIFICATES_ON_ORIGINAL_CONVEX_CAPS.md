# Higher-degree joint trace certificates on original convex caps

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

This note extends the acquired degree-one joint-mean metric to a written holomorphic polynomial feature. It gives a finite, rational sum-of-squares certificate class with a fully priced near-optimal compatible determinant optimizer. Its matrix sizes are polynomial in the actual physical monomial count. The final quantum coefficient rank remains the number of feature powers, not that monomial count.

The result acquires the best metric in the specified certificate class up to a chosen multiplicative margin. It does not prove that the class passes on every first-bearing cap, or that it exhausts all valid higher-degree mean bounds.

## 1. Actual input and certificate class

Let \(K=\mathbb Q(\zeta_{2N})\), with \(N\ge2\) a power of two and \(R=\mathbb Z[\zeta_{2N}]\). The power basis is orthonormal for normalized trace. An actual ordinary affine source \(L\) has rational physical coordinates \(y\in\mathbb R^d\), \(d\ge1\), and an exact rational integer parametrization. Its unchanged original objective and injective rational affine packing are
\[
 q(y)=E+(y-p)^tG(y-p),\qquad G=G^t>0,\quad E\ge0,
 \qquad Y:\mathbb Q^d\longrightarrow K.
 \tag{1}
\]
The inverse of \(Y\) on its rational image is retained. In particular, the coordinate origin of an affine chart need not be the original zero word.

The cap is
\[
 C_U=P\cap\{q\le U\},
 \tag{2}
\]
where \(P\) is a written rational polytope. Eliminate exact affine-hull equations first. Empty and dimension-zero branches are handled directly. As in the full original-cap construction, fix an incumbent \(U_{\max}\), a first searched positive-volume grade \(U_0\), and a rational point and ball
\[
 B(c,r)\subset C_{U_0},\qquad q(c)<U_0,\qquad r>0.
 \tag{3}
\]
Their logarithmic heights are polynomial in the actual source. All relevant linear clauses are strict at \(c\); redundant zero clauses are removed. Cases with no positive-volume searched grade are direct.

Supply a nonconstant \(g\in K[X]\) of degree \(D\ge1\), a center \(z\in K\), and \(T\ge1\). Set
\[
 e=DT,\qquad u=T+1,\qquad D_0=Nu,\qquad
 W=\binom{d+e}{e}.
 \tag{4}
\]
Write \(v_e(y)\) for the column of all ordinary real monomials in \(y\) of degree at most \(e\), starting with \(1\). Let
\[
 a(y)=\operatorname{coeff}\left(
       1,\overline{g(Y(y))-z},\ldots,
         \overline{g(Y(y))-z}^{\,T}\right)=Fv_e(y).
 \tag{5}
\]
The coefficient map is in the fixed power basis, so \(F\) is a written rational \(D_0\)-by-\(W\) matrix. Expanding the feature powers has cost polynomial in \(W,N,u,e\) and written coefficient height; circuit inputs must separately pay for their expanded coefficients.

Let \(J_0\) be simultaneous multiplication by \(\zeta_{2N}\) on the \(u\) raw coefficient tracks. A symmetric rational \(Q_D\) is the trace realization of a compatible \(K\)-Hermitian inverse metric precisely when
\[
 J_0^tQ_DJ_0=Q_D.
 \tag{6}
\]
Positivity is equivalent to positive definiteness at every complex place. Its actual joint mean is
\[
 \Psi_Q(y)=a(y)^tQ_Da(y)
   =\frac1N\sum_\sigma
        v(g_\sigma(Y_\sigma(y))-\sigma z)^tQ_\sigma
        \overline{v(g_\sigma(Y_\sigma(y))-\sigma z)},
 \quad v(s)=(1,s,\ldots,s^T)^t.
 \tag{7}
\]

Supply a finite written list \(h_1,\ldots,h_m\) of rational polynomials of degree at most \(2e\), nonnegative on \(C_{U_{\max}}\), with \(h_j(c)>0\). Nonnegativity is a supplied certified property of this list, not an unpriced general polynomial-positivity algorithm. A concrete source-only choice is any paid list of products of the actual affine clauses of \(P\), of total degree at most \(2e\); their signs and strict values follow directly. The algorithm does not enumerate an unbounded hierarchy or all clause subsets. The same fixed list is used throughout energy search.

Introduce \(\lambda,\mu_j\ge0\) and a symmetric \(W\)-by-\(W\) matrix \(S\succeq0\). Require the exact polynomial identity
\[
 1-\Psi_Q(y)+
   \lambda\bigl((1+q(y))^e-(1+U)^e\bigr)
       -\sum_{j=1}^m\mu_jh_j(y)
       =v_e(y)^tSv_e(y).
 \tag{8}
\]
Coefficient comparison makes (8) rational affine equalities. Its other conditions are linear matrix inequalities. On \(C_U\), the power difference is nonpositive and each \(h_j\) is nonnegative, so (8) implies \(\Psi_Q\le1\).

There are at most \(\binom{d+2e}{2e}\le W^2\) coefficient equations: every monomial of degree at most \(2e\) is a product of two monomials of degree at most \(e\). Thus all matrices, arrays and equality spaces have size polynomial in \(W,N,u,m\).

## 2. The actual coefficient module is separate

Acquire the full actual module
\[
 \Lambda_g=\{P_0\in K[S]:\deg P_0\le T,\;
                     P_0(g(Y(L)))\subset R\},
 \tag{9}
\]
in the coefficient basis \(1,(S-z),\ldots,(S-z)^T\). Source integrality is on the whole unbounded actual affine lattice, not merely on an unknown finite cap.

The generic construction expands the features in actual integer source coordinates and uses the total-degree-\(e\) Newton simplex. Forward differences prove integrality on all integer arguments, including negative ones, exactly from that finite evaluation set. The coefficient integral dual is then acquired by denominator clearing and HNF. Its cost is
\[
 (d+N+e+1)^{O(e+1)}\operatorname{poly}(\beta).
 \tag{10}
\]
The exponent on original written height \(\beta\) is fixed.

The formal substitution is injective. Along any nonzero actual source direction, \(g(Y(x_0+tb))\) is a nonconstant field polynomial in \(t\). A nonzero \(P_0\) cannot vanish at all its infinitely many values. Finite evaluation conditions, together with denominator clearing, consequently give a full discrete native-rank-\(u\) module, with no formal-identity quotient left unacquired.

If \(Y(L)\) is a unary fractional \(R\)-ideal, acquire instead the whole degree-\(e\) scalar integer-valued module by the general published q-ordering theorem and take its exact preimage under \(P_0(S)\mapsto P_0(g(X))\). This is polynomial in numerical \(N,e\) and written height. The temporary degree-\(e\) module is used for classical arithmetic only; no quantum filtration at native rank \(e+1\) is called. A translate of an ideal can likewise be handled after its exact affine substitution, if that source structure is actually supplied.

Let \(A_\Lambda\) be an ordinary basis of (9) in raw coefficient coordinates and set
\[
 K_\Lambda=(\det A_\Lambda)^2.
 \tag{11}
\]
All fractional coefficient ideals, source denominators and affine offsets belong to this actual determinant.

## 3. Compactness of the compatible matrix

Choose a rational physical line segment in the inner ball (3), with a nonzero rational direction. The packed linear direction is a nonzero field element. At \(e+1=DT+1\) distinct rational points on that line, the feature \(g(Y(y))-z\) takes at least \(T+1=u\) distinct values: a degree-\(D\) nonconstant field polynomial has at most \(D\) preimages of a fixed value. Select \(u\) distinct values by exact equality tests in \(K\). Distinctness persists at every embedding.

Let \(a_1,\ldots,a_u\) be the corresponding ordinary feature columns in (5). Their field Vandermonde is nonsingular. Hence the ordinary \(D_0\)-by-\(D_0\) matrix
\[
 Z_Q=(a_1,J_0a_1,\ldots,J_0^{N-1}a_1,\ldots,
               a_u,J_0a_u,\ldots,J_0^{N-1}a_u)
 \tag{12}
\]
is invertible.

Every feasible certificate has \(\Psi_Q(y_i)\le1\). Compatibility gives the same value on each scalar rotation in (12), whether or not the rotated column is itself the feature of a cap point. Therefore
\[
 \operatorname{tr}(Q_DZ_QZ_Q^t)\le D_0,\qquad
 0\preceq Q_D\preceq M_QI,
 \quad M_Q=\max\{1,D_0\operatorname{tr}((Z_QZ_Q^t)^{-1})\}.
 \tag{13}
\]
This is a rational bound of polynomial logarithmic height. It depends on actual source points and the written feature, not on a first word or an unproved local condition number.

## 4. Compactness of all auxiliary variables

At the strict point \(c\), identity (8), \(S\succeq0\) and \(Q_D\succeq0\) give
\[
 \lambda\bigl((1+U)^e-(1+q(c))^e\bigr)
       +\sum_j\mu_jh_j(c)\le1.
\]
Thus at every searched grade \(U\ge U_0\),
\[
 0\le\lambda\le L_\lambda
 :=\frac1{(1+U_0)^e-(1+q(c))^e},\qquad
 0\le\mu_j\le L_j:=\frac1{h_j(c)}.
 \tag{14}
\]
The denominator in \(L_\lambda\) is positive. Its possibly small size costs polynomially many bits, not a numerical reciprocal loop.

It is also necessary to bound \(S\); a polynomial identity alone does not license an unbounded semidefinite search. Choose a rational \(\tau>0\) small enough that
\[
 y_\alpha=c+\tau\alpha\in B(c,r),
 \qquad \alpha\in\mathbb Z_{\ge0}^d,\quad |\alpha|\le e.
\]
For example \(\tau\le r/(2ed)\) suffices. The \(W\) columns \(v_e(y_\alpha)\) form an invertible matrix \(Z_S\). Indeed the scaled multivariate Newton polynomials of total degree at most \(e\) have a triangular evaluation matrix with diagonal one on this simplex, and are an invertible change of basis from the monomials.

At every such actual point, the right side of (8) is between zero and one. The power difference is nonpositive, as are the subtracted nonnegative mean and multiplier terms. Consequently
\[
 \operatorname{tr}(SZ_SZ_S^t)\le W,\qquad
 0\preceq S\preceq M_SI,\quad
 M_S=\max\{1,W\operatorname{tr}((Z_SZ_S^t)^{-1})\}.
 \tag{15}
\]
All node coordinates, evaluations, inverses and bounds have polynomial height in the charged dimensions and input bits. The bounds (13)–(15) make the full feasible certificate set compact, uniformly over searched grades.

## 5. A rational positive Gram for the radial polynomial

The radial polynomial in (8) has a rational positive definite Gram in the full monomial basis, not just some possibly singular SOS representation.

Take a rational \(LDL^t\) decomposition of \(G\), with positive rational diagonal entries \(d_i\). An invertible rational affine change of variables gives
\[
 q(y)=E+\sum_{i=1}^d d_iw_i^2.
\]
The multinomial identity is
\[
 (1+q(y))^e
 =\sum_{|\alpha|\le e}
   \frac{e!}{(e-|\alpha|)!\prod_i\alpha_i!}
   (1+E)^{e-|\alpha|}
       \left(\prod_i d_i^{\alpha_i}\right)w^{2\alpha}.
 \tag{16}
\]
Every displayed coefficient is positive. Hence this is a positive diagonal Gram on all monomials \(w^\alpha\), \(|\alpha|\le e\). The invertible affine substitution on the full polynomial space converts it to
\[
 (1+q(y))^e=v_e(y)^tCv_e(y),\qquad C=C^t>0,
 \tag{17}
\]
with rational entries. No square roots or growing field compositum are used.

The multinomial coefficients have \(O(e\log(e+1))\) bits, and rational affine substitution has polynomial cost in \(W,d,e,\beta\). Exact matrix inversion or the determinant/trace inequality yields a positive rational lower bound
\[
 c_0\le\lambda_{\min}(C)
\]
with polynomial logarithmic height. For instance one may use
\(\det C/(\operatorname{tr}C)^{W-1}\).

## 6. A strict rational certificate

Choose a rational \(R_F\ge\|F^tF\|_{\rm op}\), and define
\[
 \lambda_0=\frac1{4(1+U_{\max})^e},\qquad
 t=\frac{\lambda_0c_0}{4(1+R_F)},\qquad Q_{D,0}=tI.
 \tag{18}
\]
For \(\mu=0\), the exact identity (8) is represented by
\[
 S_0(U)=\lambda_0C-tF^tF+
             \bigl(1-\lambda_0(1+U)^e\bigr)e_0e_0^t,
 \tag{19}
\]
where \(e_0\) selects the constant monomial. For \(U\le U_{\max}\),
\[
 S_0(U)\succeq \frac{3\lambda_0c_0}{4}I+
                                      \frac34e_0e_0^t>0.
 \tag{20}
\]
This also shows why the full positive Gram in (17) is useful: the certificate is strictly positive in every auxiliary Gram direction.

Every written \(h_j\) of degree at most \(2e\) has an explicit rational symmetric Gram \(H_j\) on \(v_e\). Split each monomial into a product of two monomials of degrees at most \(e\), using half coefficients for off-diagonal entries. The matrix \(H_j\) need not be positive. Choose rational \(\mu_{j,0}>0\) so small that
\[
 \sum_j\mu_{j,0}\|H_j\|_{\rm op}
                      \le\lambda_0c_0/8.
 \tag{21}
\]
Rational absolute-entry norm bounds make this choice explicit with polynomial bits. Subtracting these Gram contributions from (19) preserves strict positivity. The baseline has \(Q_{D,0}>0\), \(S_0>0\), \(\lambda_0>0\), and every \(\mu_{j,0}>0\), and is feasible at every searched grade.

Put
\[
 \ell=t^{D_0},\qquad
 \lambda_*=\ell/M_Q^{D_0-1},\qquad \delta=\lambda_*/8.
 \tag{22}
\]
Compactness gives an attained determinant maximum
\[
 \mathrm{OPT}(U)=\max\det Q_D
\]
with \(\mathrm{OPT}(U)\ge\ell\). At an optimum, the least eigenvalue of \(Q_D\) is at least \(\lambda_*\). Impose the auxiliary bounds
\[
 \delta I\preceq Q_D\preceq2M_QI,\quad
 0\preceq S\preceq2M_SI,\quad
 0\le\lambda\le2L_\lambda,\quad
 0\le\mu_j\le2L_j.
 \tag{23}
\]
They preserve the optimum. The baseline is strictly within every inequality in (23), including the lower bound for \(Q_D\); for \(S\) no positive lower bound is imposed on the unknown optimum.

## 7. The equality space, interior radius and exact cuts

Use exact rational elimination on (6) and the coefficient identities (8). It gives an affine parametrization of the full feasible equality space, with rational coordinate and inverse-coordinate maps of polynomial height. The baseline supplies an actual point in that space. All balls below are relative to this equality space; there is no assertion of interior in the unrestricted collection of all matrices.

The equality coefficients can depend on the queried rational \(U\). Their heights remain polynomial in \(e\) and the original grade bit bound, so fresh elimination at each grade is allowed and fully charged. The raw compact bounds and baseline slack are uniform. No monotonicity of a chosen coordinate basis is needed.

Rational upper bounds for the coordinate maps give an enclosing radius \(R_{\rm out}\), and a baseline radius \(\rho_0>0\) whose relative-coordinate ball satisfies every inequality strictly. Divide each positive baseline gap by twice the appropriate matrix or scalar map norm. All logarithms of these radii have polynomial bounds.

For a rational \(0<\eta\le1/4\), put \(a=\eta/(8D_0)\). Let \(z_*\) denote an unknown full optimal certificate and \(z_0\) the known strict baseline. Convexity puts a ball of radius \(a\rho_0\) around
\[
 z_s=(1-a)z_*+az_0
\]
inside the certificate constraints. If \(C_Q\ge1\) bounds the operator change in \(Q_D\) per coordinate displacement, the smaller radius
\[
 h=\min\{a\rho_0/2,\ a\lambda_*/(2C_Q)\}
 \tag{24}
\]
also gives
\[
 Q_D\succeq(1-3a/2)Q_D^*,\qquad
 \det Q_D\ge(1-3a/2)^{D_0}\mathrm{OPT}(U)
                         >(1-\eta)\mathrm{OPT}(U).
 \tag{25}
\]
The center is not required by the algorithm. Both \(\log R_{\rm out}\) and \(\log(1/h)\) are polynomial in the charged dimensions, written heights and \(\log(1/\eta)\).

All separating queries are rational. Test the affine coordinates, scalar bounds and positive semidefiniteness of \(Q_D,S\) and the upper-bound differences by exact symmetric elimination. A violation supplies a rational negative quadratic witness and hence a rational linear cut. If these pass but \(\det Q_D<b\), every feasible matrix \(X_D\) with determinant at least \(b\) satisfies the rational central cut
\[
 \operatorname{tr}(Q_D^{-1}X_D)\ge D_0.
 \tag{26}
\]
This follows by matrix AM–GM; its normal has zero components on the auxiliary variables. No logarithm or algebraic eigenvector is evaluated.

The established rounded central-cut ellipsoid engine, with a polynomial number of cuts in the relative-coordinate dimension and \(\log(R_{\rm out}/h)\), returns an exact feasible rational certificate or certifies that the target contains no radius-\(h\) ball. Thus a failure at threshold \(b\) implies
\(b>(1-\eta)\mathrm{OPT}(U)\). Bisection on \([\ell,M_Q^{D_0}]\), storing a feasible lower witness, to interval width \(\eta\ell\), yields
\[
 (1-2\eta)\mathrm{OPT}(U)
                   \le\det Q_D\le\mathrm{OPT}(U).
 \tag{27}
\]
The unresolved threshold answers need not be monotone. The maintained witness and the guaranteed-ball implication suffice. The entire metric optimizer has classical cost polynomial in
\[
 W,\ N,\ u,\ m,\ e,\ \beta,\ \log(1/\eta).
 \tag{28}
\]
The written rational \(\eta\) is included in \(\beta\). No numerical inverse of a small baseline radius or eigenvalue is enumerated.

## 8. Product evaluation and complete original readout

Invert the exact compatible ordinary matrix to obtain \(H_D=Q_D^{-1}\), hence one \(K\)-Hermitian metric on the actual module (9). There is no independently approximated collection of local optima. Its ordinary determinant is exactly
\[
 \mathcal D(U)=K_\Lambda/\det Q_D.
 \tag{29}
\]
For a fixed original word \(y\in C_U\), (8) implies \(\Psi_Q(y)\le1\). By arithmetic–geometric mean applied to that same word at all embeddings, the geometric mean of its squared local evaluation operator norms is at most one.

Consequently if \(\mathcal D(U)<1\), the entire strict canonical prefix of squared slopes below one vanishes on every such word. To see the product step, a nonzero evaluation on a semistable constituent of squared slope \(s<1\) gives a rank-one quotient of squared scale at most \(s\). The squared scale of its image is at most this quotient scale times the geometric mean of the squared local operator norms. But the image is a nonzero integral ideal of \(R\), of squared scale at least one. This is impossible. Once an earlier term is killed, evaluation descends to the orthogonal quotient with no increase in its local operator norms; repeat for the complete prefix. Fractional or nonfree coefficient modules do not affect saturated-kernel and determinant identities.

Ordinary determinant below one makes this strict prefix nonzero. Choose a nonzero \(P_0\in\Lambda_g\) from it. The polynomial
\[
 P_0(g(X))
 \tag{30}
\]
is nonzero because \(g\) is nonconstant, and has degree at most \(e=DT\). List every \(K\)-root, invert the exact packing \(Y\), and check actual source membership, all original clauses and \(0<q(y)\le U\). The last condition excludes the original zero even in affine coordinates. Constant polynomials and all false roots are fully paid branches.

The output contains every nonzero original word in the processed cap on the charged canonical-filtration success event and only verified original words. A passing cap has at most \(e\) source words counting zero, not merely \(T\). No additional inverse-feature or unknown-root hit probability is introduced.

## 9. Original grades and total complexity

The certificate class is nested with energy. A certificate at \(U_{\rm large}\) also works at \(U_{\rm small}\le U_{\rm large}\) by adding
\[
 \lambda\bigl((1+U_{\rm large})^e-
                 (1+U_{\rm small})^e\bigr)e_0e_0^t
\]
to \(S\). This is positive semidefinite, and every \(h_j\) remains the same. Therefore
\(\mathcal D_*(U)=K_\Lambda/\mathrm{OPT}(U)\) is nondecreasing, while the computed certificates need not be. Equation (27) gives
\[
 \mathcal D_*(U)\le\mathcal D(U)
                   \le\mathcal D_*(U)/(1-2\eta).
 \tag{31}
\]
Clear original objective denominators in an actual integer source basis, including affine terms and the incumbent, before fixing the positive-grade conditioning. If a first-bearing branch has
\[
 \mathcal D_*(\mu)<1-2\eta,
 \tag{32}
\]
then every queried grade at or below \(\mu\) passes. Empty and tangent grades use their exact direct treatment. The usual integer bisection from index zero to the sentinel one above the incumbent therefore ends at a stored passing cap of grade at least \(\mu\). Only polynomially many bit-length queries are used. There is one final canonical-filtration call per processed branch.

The module cost (10) or its unary acceleration is separate from (28). The final quantum native rank is \(u=T+1\), with the developed bound
\[
 \exp\!\left(O\!\left(u^4\log^2(2N)+u^8\right)\right)
       \operatorname{poly}(\text{acquired heights},
                              \log(1/\delta_{\rm fail})).
 \tag{33}
\]
Classical field-root listing has degree at most \(e\); original inverse checks and all output heights are charged. A bounded written bank multiplies the costs by its actual size and receives a corresponding completeness-error allocation. One passing first-bearing branch recovers the minimum value; a complete global tie list needs the corresponding coverage and passage for every tie.

For \(d,N,m\) polynomially bounded in a main parameter \(n\), fixed \(u\), and \(e=O(\log n)\), both \(W\) and the generic module-acquisition count are \(2^{O(\log^2 n)}\). Hence the whole operation has strict quasipolynomial dependence on \(n\) and a fixed polynomial dependence on the separate original binary height. Increasing \(u\) requires retaining the displayed rank dependence in (33).

## 10. Attribution and limits

The operative [degree-one joint-trace predecessor](JOINT_TRACE_METRICS_ON_ORIGINAL_AFFINE_CAPS.md) has reviewed source SHA256 54f3f15033875df453b087732a4df3fb4353ae28dccd3fb6852d1c96a49591ca. It develops rational compatible coordinates, actual orbit-node conditioning, strict certificate mixing and the determinant optimizer. The holomorphic-source arithmetic and complete composition reader are developed in the [holomorphic-feature extension](HOLOMORPHIC_FEATURE_METRICS_ON_ORIGINAL_CONVEX_CAPS.md), with reviewed source SHA256 1acbc52cd4305f1ddc850460d9ea0a0994c733ddaa0fbb0d209f5665797403c7. The bounded rounded-ellipsoid engine is the one developed in the [polynomial-degree edge-separation proof](POLYNOMIAL_DEGREE_RECTANGLE_METRICS_BY_EXACT_EDGE_SEPARATION.md), with reviewed source SHA256 6bbc499cab47d8c0118f5ef69738d81f4960a4134c19073410b3d64247fae242, from the cited Grötschel–Lovász–Schrijver theorem.

Product-height contraction, mean-to-product AM–GM, SOS Gram representations and semidefinite optimization are established methods, not novelty claims. The explicit composition here supplies the full positive radial Gram, compactness of the auxiliary SOS Gram using actual unisolvent cap nodes, a rational strict point in the exact coefficient-equality space, and all degree/height/readout costs.

When \(e=1\) and there are no added \(h_j\), (8) reduces to the S-lemma certificate, which is exact for the mean bound on a bare affine ellipsoid. For higher degree or caps with added clauses this note asserts only the specified sufficient SOS class. It neither optimizes every valid mean inequality nor proves a universal passing determinant. The actual unbounded coefficient module remains distinct from the finite cap, and the original physical objective is never replaced by the coefficient metric.

