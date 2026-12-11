# Positive dual moments from an automatically bounded SOS Gram

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

The bounded scalar-menu construction can be strengthened by removing its independent upper budget on the SOS Gram. The polynomial identity then supplies an automatic bound for primal computation, while the natural dual has an exact positive semidefinite moment matrix. A fixed structural test point and a separately chosen radial budget force every sufficiently small dual objective to have positive mass and nearly the correct original energy. Both the primal certificate and a near-optimal rational natural dual are acquired from the written source.

This supplies a concrete alternative at every queried original grade: a passing scalar menu, or exact positive normalized moments with an explicit energy allowance. A measured small covariance rank or a measured flat moment matrix then gives an original word or a quantitatively priced valid cut. Neither rank condition, nor a bound on successive cuts, is inferred from the acquisition theorem.

## 1. Original coordinates and the certificate class

Use actual integer coordinates \(z\in\mathbb Z^d\) on a written original rational affine lattice. Its original objective \(q(z)\) is a rational nonnegative quadratic with positive definite quadratic part, including any perpendicular offset. The allowed original words exclude a known coordinate \(z_{\rm forbid}\) when the original zero is forbidden and lies in this source. Additional chamber clauses protect a fixed subset of original words; they need not describe every original competitor.

Let \(U_{\max}\ge0\) be a written incumbent. Choose an integer \(D_q\ge1\) clearing every coefficient of the original \(q\) in these actual coordinates and the incumbent. Put
\[
 \delta=D_q^{-1},\qquad U=j\delta,\qquad
 0\le j\le D_qU_{\max}.
 \tag{1}
\]
The queried grade itself is on this grid. Thus two different original objective values differ by at least \(\delta\). A possible admissible zero objective is tested directly before positive-grade search, as in the ordinary-affine-source adapter.

Fix physical SOS order \(s\ge1\), the full monomial column \(v_s\), and
\[
 W=\binom{d+s}{s},\quad p=\binom{d+2s}{2s},\quad
 A(q)=(1+q)^s,\quad A_U=(1+U)^s.
 \tag{2}
\]
These are ordinary physical polynomial dimensions. They are unrelated to the native module rank of the scalar decoder.

The non-SOS variables \(b\) are those of the public whole-shape scalar-menu processor: a compatible Hermitian feature matrix, a Schur lower scalar \(S\), scalar shape variables and their geometric-mean hypograph variables, a radial multiplier \(\nu\), and independent predicate multipliers \(\mu_j\). Their rational objective is
\[
 \Phi(b)=\operatorname{av}S+2\sum_i\rho_i.
 \tag{3}
\]
The exact rational mean feature polynomial is denoted \(\Psi_b(z)\). The fixed predicates \(h_j(z)\), of degree at most \(2s\), have proved signs on the protected target subset through \(U_{\max}\). First-only exceptions are pooled separately. Their signs on all real points are not required.

Let \(\mathcal B\) retain all structural equalities, positive metric floors, upper metric and shape budgets, geometric-mean hypographs, and independent intervals
\[
 0\le\nu\le B_\nu,\qquad 0\le\mu_j\le B_j.
 \tag{4}
\]
It has no SOS variable. It is compact, convex, and supplied with the rational strict baseline and exact separation contracts of the public processor. All its bounds are fixed before the grade search.

Introduce a symmetric \(W\)-by-\(W\) matrix \(Z\), and impose
\[
 \Psi_b-\nu(A(q)-A_{U_{\max}})
       +\sum_j\mu_jh_j+v_s^tZv_s=1,
 \qquad
 Z_U=Z+\nu(A_{U_{\max}}-A_U)e_0e_0^t\succeq0.
 \tag{5}
\]
There is NO independent upper or lower norm budget on \(Z\). In the variables \(b,Z_U\), this is
\[
 E_U(b,Z_U):=\Psi_b+\nu(A_U-A(q))
                  +\sum_j\mu_jh_j+v_s^tZ_Uv_s=1,
 \qquad Z_U\succeq0.
 \tag{6}
\]
On every protected word with \(q\le U\), these equations imply \(\Psi_b\le1\). A feasible \(\Phi\ge1\) therefore gives the already proved union of unary scalar lists and exact original fibers. This readout is an import, not a consequence of dual moments.

## 2. Fixed baseline, structural comparison and radial budget

The positive radial Gram construction gives a rational matrix
\[
 C\succ0,\qquad v_s^tCv_s=A(q),
 \tag{7}
\]
with a rational positive lower eigenvalue bound of polynomial logarithmic height. An affine positive original quadratic causes no difficulty: \(1+q\) has a positive definite homogenized quadratic Gram, and its multinomial expansion gives (7).

Use the public baseline before imposing any passing gate. In row coordinates it has
\[
 \nu_0=\frac1{4A_{U_{\max}}},\quad
 \widehat Q_0=t_0I,\quad S_0=t_0/2,\quad
 \rho_{i,0}=t_0j_i^-/4,
 \tag{8}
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
 \tag{9}
\]
for a written rational \(\epsilon_0>0\). This baseline and \(\nu_0\) do not depend on the later choice of \(B_\nu\). Its objective \(\Phi_0\) is nonnegative.

Choose the other budgets to contain both this baseline strictly and the following fixed structural point:
\[
 \widehat Q_*=tI,\quad S_*=t/2,\quad
 d_{i,*}=t,\quad \rho_{i,*}=tj_i^-/4,\quad t\ge4.
 \tag{10}
\]
The positive floors are chosen below the baseline margins. The Schur and hypograph constraints at (10) have slack, and
\(\Phi_*:=\Phi(b_*)\ge t/2\ge2\).
This point need not satisfy the polynomial identity. It is used only inside the structural support function.

Let \(H_*\succeq0\) be the rational coefficient Gram for \(\Psi_*\) in \(v_s\). It exists because \(\Psi_*\) is a positive quadratic mean evaluation of actual affine features. Set
\[
 \kappa=2+\operatorname{tr}(C^{-1}H_*)\ge2.
 \tag{11}
\]
The largest eigenvalue of \(C^{-1/2}H_*C^{-1/2}\) is at most its trace. Consequently
\[
 \kappa C-H_*\succeq2C,\qquad
 \kappa A(q)-\Psi_*\ \hbox{is SOS of degree at most }2s.
 \tag{12}
\]
All data in (10)--(12) are fixed before the radial budget. Define
\[
 w_{\min}=\frac1{4\kappa A_{U_{\max}}},\qquad
 B_\nu\ge
 \max\left\{\kappa+1,\ \nu_0+\frac8{\delta w_{\min}}\right\}.
 \tag{13}
\]
This has polynomial logarithmic height in the expanded original data. Its numerical magnitude is not enumerated. The independence of the interval (4) for \(\nu\) is essential below.

## 3. The polynomial identity automatically bounds the SOS Gram

An explicit rational positive definite reference moment matrix suffices. Let
\[
 \mathcal N_s=\{\alpha\in\mathbb Z_{\ge0}^d:|\alpha|\le s\}.
 \tag{14}
\]
There are \(W\) nodes. The evaluation matrix
\(V_{\alpha,\beta}=\alpha^\beta\), for \(\alpha,\beta\in\mathcal N_s\), is invertible. Indeed the multivariate Newton polynomials
\(\prod_i\binom{z_i}{\beta_i}\), ordered by total degree and a compatible refinement, have triangular evaluation matrix with diagonal one on these nodes. Their change of basis from monomials is invertible over \(\mathbb Q\).

Define the rational reference functional and its moment matrix by
\[
 L_{\rm ref}(f)=W^{-1}\sum_{\alpha\in\mathcal N_s}f(\alpha),
 \qquad M_{\rm ref}=W^{-1}V^tV\succ0.
 \tag{15}
\]
Put \(H=\max(1,s)^{2s}\). Every reference moment through degree \(2s\) has absolute value at most \(H\). Since \(V\) is an invertible integer matrix,
\[
 \det M_{\rm ref}\ge W^{-W},\quad
 \operatorname{tr}M_{\rm ref}\le WH,\quad
 \lambda_{\min}(M_{\rm ref})
 \ge\lambda_{\rm ref}:=\frac{W^{-W}}{(WH)^{W-1}}>0.
 \tag{16}
\]
The formula also covers \(W=1\). We only use this reference for finite-dimensional conditioning; its nodes need not be actual cap points.

For a feasible identity, put
\[
 R_U=1-\Psi_b+\nu(A(q)-A_U)-\sum_j\mu_jh_j
       =v_s^tZ_Uv_s.
 \tag{17}
\]
The bounded variables \(b\), their fixed coefficient maps and \(0\le U\le U_{\max}\) supply a rational uniform bound
\(\|\operatorname{coeff}R_U\|_1\le B_R\).
It has polynomial logarithmic height. Thus
\[
 0\le\operatorname{tr}(Z_UM_{\rm ref})
       =L_{\rm ref}(R_U)\le B_RH,\qquad
 \|Z_U\|_{\rm op}\le\operatorname{tr}Z_U
       \le B_RH/\lambda_{\rm ref}.
 \tag{18}
\]
Also \(\|Z\|_{\rm op}\le B_RH/\lambda_{\rm ref}
+B_\nu A_{U_{\max}}\).

For primal numerical optimization one may therefore add the redundant fixed bound
\[
 -M_ZI\preceq Z\preceq M_ZI,\qquad
 M_Z=2\left(1+B_RH/\lambda_{\rm ref}
                         +B_\nu A_{U_{\max}}\right).
 \tag{19}
\]
It excludes no feasible identity at any grade and leaves strict upper-budget room. The original compensated variable \(Z\), rather than \(Z_U\), is bounded, so nesting as \(U\) decreases is preserved.

This is a bound for solving the primal. Its artificially bounded dual is NOT the dual used below. Replacing the natural SOS support by a finite matrix budget would destroy the automatic PSD conclusion.

## 4. The natural dual and strong duality

For a real functional \(\Lambda\) on polynomials through degree \(2s\), let \(w=\Lambda(1)\) and
\[
 M_s(\Lambda)_{\alpha,\beta}=\Lambda(z^{\alpha+\beta}).
 \tag{20}
\]
Dualizing only the coefficient identity (6), with \(Z_U\succeq0\) unbounded, gives the natural dual
\[
 D_U(\Lambda)=
 \begin{cases}
 f_U(\Lambda),&M_s(\Lambda)\succeq0,\\
 +\infty,&\text{otherwise},
 \end{cases}
 \tag{21}
\]
where the everywhere finite function is
\[
 f_U(\Lambda)=w+\sup_{b\in\mathcal B}
 \left[\Phi(b)-\Lambda(\Psi_b)
       +\nu\{\Lambda A(q)-A_Uw\}
       -\sum_j\mu_j\Lambda h_j\right].
 \tag{22}
\]
For PSD \(M_s\), the supremum of \(-\operatorname{tr}(Z_UM_s)\) over \(Z_U\succeq0\) is zero. For a negative quadratic-form direction it is infinite. This proves (21) exactly.

The primal feasible set is compact after the redundant bound (19), and its strict baseline is in the relative interior before imposing the coefficient identity. More explicitly, every coefficient polynomial \(p\) has a symmetric rational Gram \(G_p\) with
\[
 v_s^tG_pv_s=p,\qquad
 \|G_p\|_F\le\|\operatorname{coeff}p\|_2.
 \tag{23}
\]
Choose one monomial split for each coefficient, with half entries off the diagonal; different monomial sums occupy different pairs. Perturbing only \(Z_{U,0}\) by \(G_p\) realizes an entire coefficient ball around \(E_U=1\), without leaving its PSD cone. This is the equality-constraint qualification for finite-dimensional convex strong duality. Equivalently, the concave primal value as a function of the coefficient right side is finite in a neighborhood of 1 and has a supporting hyperplane there. The uniform bound (18), also valid for bounded perturbations of that right side, supplies local compactness. It follows that
\[
 \max\{\Phi:E_U=1\}=\min_\Lambda D_U(\Lambda).
 \tag{24}
\]

Write \(\rho=\epsilon_0/2\). Choosing the perturbation in (23) opposite \(\Lambda\) shows, on the finite cone,
\[
 D_U(\Lambda)\ge\Phi_0+\rho\|\Lambda\|_2.
 \tag{25}
\]
Take a rational \(P_{\max}\ge\max_{\mathcal B}\Phi\). Since \(D_U(0)\le P_{\max}\), the minimum is attained, and every minimizer lies in
\[
 \|\Lambda_*\|<R,\qquad
 R=(P_{\max}-\Phi_0+1)/\rho.
 \tag{26}
\]
The cone extension \(D_U\) is lower semicontinuous and coercive. It is not claimed to be a finite Lipschitz function outside the PSD cone.

## 5. Acquiring an exact rational PSD near-minimizer

The non-SOS support function \(f_U\) IS globally Lipschitz. Its affine slopes are the coefficient vectors of
\[
 1-\Psi_b+\nu(A(q)-A_U)-\sum_j\mu_jh_j.
 \tag{27}
\]
The fixed budgets give a rational bound \(K\ge1\) for their Euclidean norms, uniformly over all grades. Its logarithmic height is polynomial in the expanded data.

We give the interior needed by the bounded rounded-ellipsoid contract. Regard \(L_{\rm ref}\) in (15) as a coefficient vector \(y_{\rm ref}\in\mathbb Q^p\), and put
\[
 \alpha=\frac{R}{8(1+\|y_{\rm ref}\|_1)},\qquad
 \Lambda_G=\alpha L_{\rm ref},\qquad
 b_G=\min\left\{R/8,\frac{\alpha\lambda_{\rm ref}}{2W}\right\}.
 \tag{28}
\]
Then \(\|\Lambda_G\|\le R/8\) and \(M_s(\Lambda_G)\succeq
\alpha\lambda_{\rm ref}I\). A perturbation \(\Delta\Lambda\) changes the moment matrix by operator norm at most \(W\|\Delta\Lambda\|_2\). Therefore the ball of radius \(b_G\) around \(\Lambda_G\) is entirely in the PSD cone and in the norm ball of radius \(R/4\).

For a desired level slack \(a>0\), take
\[
 H_0=1+P_{\max}+|\Phi_0|+KR,\quad
 \eta=\min(1/4,a/(8H_0)),\quad
 \Lambda_\eta=(1-\eta)\Lambda_*+\eta\Lambda_G.
 \tag{29}
\]
Since \(f_U(\Lambda_G)\le P_{\max}+KR/8\) and the optimum is at least \(\Phi_0\), convexity gives
\(f_U(\Lambda_\eta)\le D_*+a/8\).
Convexity of the PSD cone and the ball in (28) give a ball of radius \(\eta b_G\) around \(\Lambda_\eta\) inside that cone. Consequently, for every threshold \(\tau\ge D_*+a\), the exact sublevel inside \(\|\Lambda\|\le2R\) contains a ball of radius
\[
 r_a=\min\{\eta b_G/2,\ a/(8K),\ R/4\}.
 \tag{30}
\]
Its logarithmic reciprocal is polynomial in the expanded data and \(\log(1/a)\). No positive eigenvalue of an unknown optimal moment matrix is assumed.

At a rational query, first separate the outer ball and the exact moment PSD constraint. A rational negative LDL witness gives a linear coefficient cut for the latter. At an accepted PSD point \(\Lambda\), maximize the linear expression in (22) over \(\mathcal B\) to additive error \(\epsilon\), returning an EXACTLY FEASIBLE rational \(b\). The inherited known-ball optimizer applies: \(\mathcal B\) has the structural strict point, and all objective coefficients have the written query height. Its geometric-mean cone separators are rational, and no exact optimum on a thin boundary is required.

Let \(L\) be the value of (22) at this \(b\), and let \(g\) be the coefficient vector (27) for this \(b\). Then
\[
 L\le f_U(\Lambda)\le L+\epsilon.
 \tag{31}
\]
If \(L>\tau\), the exact cut
\[
 g\cdot(\Lambda'-\Lambda)\le\tau-L<0
 \tag{32}
\]
contains every natural-dual point with \(D_U(\Lambda')\le\tau\).
For \(g=0\) the level is empty. Otherwise its weaker central cut suffices. If \(L\le\tau\), return an approximate YES with an exact rational PSD point satisfying \(D_U(\Lambda)\le\tau+\epsilon\).

Using (30), a fixed rounded-ellipsoid clock with no YES implies \(D_*>\tau-a\). Run the robust threshold bisection with \(a=\epsilon=\varepsilon/16\), initial bounds \(\Phi_0,P_{\max}\), and stored witness \(\Lambda=0\). A YES replaces the upper bound by \(\min(\mathrm{UB},\tau+\epsilon)\); a timed NO replaces the lower bound by \(\max(\mathrm{LB},\tau-a)\). The interval width is at most half its previous width plus \(\varepsilon/16\). Stopping at width \(\varepsilon/2\) returns an exact rational PSD functional with
\[
 D_U(\Lambda)\le D_*+\varepsilon/2.
 \tag{33}
\]
The stored upper bound is a sound certificate of this objective estimate; the support maximum need not be evaluated exactly.

All inner and outer queries, cuts and endpoints are rational. Rounded ellipsoid arithmetic bounds the query heights; the inner objective and accuracy then have polynomial written heights. The complete cost is a fixed polynomial in \(p,W\), the structural dimensions, coefficient and budget bit lengths, and \(\log(1/\varepsilon)\). All false threshold calls use the same finite clocks. This is the bounded-dual acquisition engine applied to the natural PSD cone, with the interior (28)--(30) supplied explicitly.

## 6. Small dual objective forces positive normalized moments

Suppose the acquired functional has a certified upper bound
\[
 D_U(\Lambda)\le5/4.
 \tag{34}
\]
Its moment matrix is exactly PSD, so \(w\ge0\). Test (22) at the fixed point (10), with \(\nu=\kappa\) and all \(\mu_j=0\). Equations (12) and PSD positivity give
\[
 D_U(\Lambda)\ge
 \Phi_*+(1-\kappa A_U)w.
 \tag{35}
\]
Since \(\Phi_*\ge2\), \(\kappa\ge2\), and \(A_U\ge1\),
\[
 w\ge\frac{3}{4(\kappa A_U-1)}
       \ge \frac1{4\kappa A_{U_{\max}}}=w_{\min}>0.
 \tag{36}
\]
Thus \(\ell=\Lambda/w\) is an exactly normalized positive truncated moment functional. PSD alone would not imply \(w>0\); (35) is the needed additional argument.

The full Lagrangian expression at the actual strict primal baseline equals \(\Phi_0\), because \(E_U=1\). Now hold its \(Z_{U,0}\) and all other variables fixed and vary only \(\nu\) upward in its independent interval. This is legal in the unbounded structural support; it does not require the perturbed coefficient identity. It gives
\[
 D_U(\Lambda)\ge
 \Phi_0+(B_\nu-\nu_0)
          [\,\Lambda A(q)-A_Uw\,]_+.
 \tag{37}
\]
The fixed \(Z_{U,0}\) contributes a nonpositive term to the full support, which is allowed; equivalently one may use it as a lower test before eliminating the SOS supremum. With (34), \(\Phi_0\ge0\), (36), and (13),
\[
 \ell A(q)\le A_U+
 \frac{5}{4(B_\nu-\nu_0)w_{\min}}
 \le A_U+5\delta/32
 < A_U+\delta/4.
 \tag{38}
\]
There is no circular dependence: \(Q_*,\kappa,w_{\min},\nu_0\) are fixed before \(B_\nu\), and the baseline uses the same \(\nu_0\).

## 7. Truncated Jensen and the original energy allowance

The required Jensen inequality follows inside the available truncated degree. Since \(q\) is a globally nonnegative quadratic, it is SOS, and \(\ell(q)\ge0\). Put
\[
 T=1+q,\qquad a=1+\ell(q)\ge1.
 \tag{39}
\]
For \(s\ge2\), the exact identity
\[
 T^s-a^s-sa^{s-1}(T-a)
  =(T-a)^2\sum_{j=0}^{s-2}(j+1)a^jT^{s-2-j}
 \tag{40}
\]
is SOS of degree at most \(2s\). Indeed \(T\) and every nonnegative integer power of \(T\) are SOS, and all scalar coefficients on the right are nonnegative. Applying \(\ell\), with \(\ell(T-a)=0\), gives
\[
 \ell((1+q)^s)\ge(1+\ell q)^s.
 \tag{41}
\]
For \(s=1\) this is equality. No representing measure, moment extension or univariate integral representation is used.

The derivative of \((1+x)^s\) is at least one for \(x\ge0\). Combining (38)--(41) therefore yields
\[
 \ell(q)\le U+\delta/4.
 \tag{42}
\]
The weaker \(\delta/4\) margin is retained for later use. The functional and all its first/second moments are exact rationals.

## 8. A source-only primal-or-moment operation

The primal with the redundant bound (19) has exactly the natural primal optimum, and the same uniform strict baseline. Its known-ball optimizer returns a feasible rational certificate within any fixed additive accuracy. Take accuracy at most \(1/16\). If its exact \(\Phi\ge1\), run the established scalar-menu readout when that trial is selected for readout.

Otherwise the primal optimum is less than \(1+1/16\). By (24), acquiring a natural dual within \(1/16\) produces a certified bound below \(9/8<5/4\). Equations (36) and (42) then apply. This gives, on every paid trial, either a passing actual menu or an exact rational functional satisfying
\[
 \ell(1)=1,\qquad M_s(\ell)\succeq0,\qquad
 \ell(q)\le U+\delta/4.
 \tag{43}
\]
No separate numerical rank reconstruction is part of this assertion. A rational matrix can have full rank even when it is close to a singular matrix.

All source preparation, actual ideals, row data and any prior quantum calls retain their original costs. The two convex optimizations and moment tests added here are deterministic classical. The scalar decoder remains the established unary quantum operation; ordinary small-dimensional fiber CVP has its independently priced cost.

## 9. Measured low rank gives a word or a valid cut

Form the exact covariance
\(\Sigma_{ij}=\ell(z_iz_j)-\ell(z_i)\ell(z_j)\succeq0\).
When its rank is \(k\) within the paid ordinary-CVP dimension limit, the complete low-rank alternative applies with the following grid refinement.

Acquire the saturated integer row lattice of \(\ker_{\mathbb Q}\Sigma\), with basis \(T_0\), and put \(m=\ell(z)\). If any component \(a\) of \(T_0m\) is nonintegral, its zero-variance reading gives
\[
 \ell((t z-\lfloor a\rfloor)(t z-\lfloor a\rfloor-1))
       =(a-\lfloor a\rfloor)(a-\lfloor a\rfloor-1)<0.
 \tag{44}
\]
This is a valid original integer-word cut. Otherwise \(a=T_0m\) is integral and primitivity gives the actual nonempty affine fiber
\[
 C=\{z\in\mathbb Z^d:T_0z=a\}.
 \tag{45}
\]
Minimize the ORIGINAL objective on it, excluding \(z_{\rm forbid}\) when necessary, using the exact ordinary rank-\(k\) CVP contract. For an excluded minimizer, nonzero parity-coset CVPs and exact tie checks keep cost \(2^{O(k)}\); homogeneous SVP is used only when the original objective is centered at that point.

If its allowed minimum \(\mu_C\le U\), return the verified original minimizers. If \(\mu_C>U\), (1) gives \(\mu_C\ge U+\delta\). The globally valid polynomial
\[
 h_C=q-\mu_C+\max(1,\mu_C)\|T_0z-a\|^2
 \tag{46}
\]
then satisfies
\[
 \ell(h_C)=\ell(q)-\mu_C\le-3\delta/4.
 \tag{47}
\]
Validity holds inside \(C\) by its exact original minimum, and outside \(C\) because its integer residual has squared norm at least one and \(q\ge0\).

A rank-zero fiber containing only the forbidden original zero instead uses
\(\|T_0z-a\|^2-1\), with expectation \(-1\). All these are actual original-coordinate cuts. Their validity does not presume that (45) contains an unknown first. At \(U=\mu\), a returned original word is a first; at a larger grade it is an actual competitor.

The one-step cost is \(2^{O(k)}\) times a fixed polynomial in the written source and moment bits. For \(k=O(\log^2(2d))\), this is strict quasipolynomial. Every false and forbidden-point case is included.

## 10. Measured flatness and the integer-gap terminal

There is a separate terminal when
\[
 \operatorname{rank}M_s(\ell)
       =\operatorname{rank}M_{s-1}(\ell).
 \tag{48}
\]
The already proved flat-moment reader extracts all positive real atoms by exact multiplication-algebra and real-root methods, in polynomial cost in the expanded dimensions and written heights. The moment theorem and extraction are explicit imports. Flatness is tested exactly, not inferred from a singleton chamber.

For clarity, in the full original affine source with at most one forbidden original zero, (43) and the grade grid give a complete additional alternative. If an atom is nonintegral in an ORIGINAL coordinate, its integer-gap polynomial is negative there. The degree-\((s-1)\) interpolation space separates the atoms; the corresponding rational localizer is indefinite. Exact rational LDL therefore supplies a polynomial \(p\) with
\[
 \ell\!\left(p^2(z_i-a)(z_i-a-1)\right)<0,\quad
 \deg p\le s-1,
 \tag{49}
\]
for an integer \(a\). The polynomial is valid on every original integer word. If an atom equals the forbidden zero, use the same construction with the quadratic
\(\|z-z_{\rm forbid}\|^2-1\), which is nonnegative on every allowed original word and negative at that atom.

If neither case occurs, all positive atoms are allowed original integer words. They cannot all have objective greater than \(U\): the grid would give every objective at least \(U+\delta\), contradicting (42). Thus an original atom through \(U\) is obtained and verified. Auxiliary chamber membership can be discarded for this competitor because the original source and metric are preserved. If the original problem has additional admissibility restrictions, their actual checks and sufficiently deep support localizers must also be included; one does not infer them from scalar moment inequalities.

One need not isolate atoms merely to find a bad gap. The reviewed all-integer localizer oracle separates every matrix
\[
 \ell\!\left(v_{s-1}v_{s-1}^t
                (z_i-a)(z_i-a-1)\right)\succeq0,
 \qquad a\in\mathbb Z,
 \tag{50}
\]
in polynomial written time by a univariate matrix-polynomial inertia partition. It applies even without flatness and returns an exact rational negative square multiplier. It scans no numerical integer interval. Nonflat positive moments need not represent actual words, and passing (50) does not change that fact.

## 11. Pricing cuts, repeated grades and the remaining scope

For any returned valid cut \(h\) with \(\Lambda(h)<0\), normalize
\(\widetilde h=h/(-\Lambda h)\). Add an independent multiplier in \([0,2]\). In the NATURAL dual (22) its exact contribution is
\[
 2[-\Lambda\widetilde h]_+=2
 \tag{51}
\]
at the old functional. Thus that particular witness can no longer certify an objective at most \(5/4\). This prices the removal of one functional; it does not prove that the next optimum has smaller covariance rank or is flat.

Old primal certificates remain feasible at new multiplier zero. A strict baseline persists by choosing a small positive new multiplier and subtracting its coefficient Gram from \(Z_0\). The degree is at most \(2s\), so the physical monomial dimension does not grow. Updated cut heights, automatic \(M_Z\), coercivity margins and optimization clocks are all charged. The fixed comparison point uses zero cut multipliers, so \(\kappa,w_{\min}\) and the chosen radial budget need not depend on the new cuts. The baseline keeps the same \(\nu_0\).

The cuts (44), (46), (49) are valid on all allowed original words and can be frozen across later grades. Predicates valid only on a retained first subset retain their separately recorded exceptions and target scope. All budgets and the compensation in (5) stay fixed during an original-grade search. Passing primal objectives are monotone in the exact nested class; approximate output metrics need not be.

For a prescribed portfolio, total cost is the sum of the expanded classical optimization costs and the paid source preparation, scalar lists and original CVP calls. In particular \(s=O(\log d)\), quasipolynomially many written cuts and trials, and the stated polynomial-logarithmic budget heights give quasipolynomial expanded work with a fixed original-bit exponent. A potentially long adaptive sequence has no asserted bound. Confidence is allocated to all inherited randomized or quantum preparation/readout calls; the new rational convex and algebraic operations themselves are deterministic.

The positive conclusion is source-only acquisition of (43), together with an actual word-or-cut operation whenever measured low rank, flatness or a negative localizer provides one. There is no theorem that every failed primal produces such a useful structure, and no universal original-minimum recovery claim.

## 12. Dependencies and attribution

The natural unbounded-Gram modification, quantitative positive-mass test and radial-budget normalization are developed here. The finite support-function search uses the robust bounded-dual engine, with its exact cuts, approximate YES, timed NO and rounded arithmetic, rather than assuming access to an exact SDP optimum.

The operative sources are:

* [Bounded conjugate scalar menus and input affine-move banks](BOUNDED_CONJUGATE_SCALAR_MENUS_AND_INPUT_AFFINE_MOVE_BANKS.md), including the ordinary affine-source adapter and entire-shape appendix; reviewed bytes SHA256 f88da4f61a3bc255dc12a322e44886f24c7ac348d3678b0e8a6392eaef953d5f.
* [Low-rank dual moments and original fiber cuts](LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md), developed from the reviewed v2 source SHA256 1859ad77caba455cd5c305a5f8ff28a57ffefb48787e86018ca4f562da314b9a; repository copy SHA256 c48a5d1351aa512b3e1e7adbb7bc8562883662bfc93b2c878bcc6159ba5c7e70. Sections 1--7 supply the exact fiber, nonzero-CVP and finite-budget cut operations; Section 8 supplies the bounded-dual acquisition engine.
* [Exact integer-gap separation and flat original-word readout](EXACT_INTEGER_GAP_SEPARATION_AND_FLAT_ORIGINAL_WORD_READOUT.md), developed from the reviewed source SHA256 00ed3c69394b9fe9881c5cd48b020d27f87588591b206b9a6a418115cbc3701d; repository copy SHA256 69d937843fb7a344267ad146e773a9d66c8023fc07d28737b6bc8b5405fe7230. This records the full flat-extension hypotheses, exact atom and localizer algorithms, primary moment-theorem attribution, and the complete integer-index gap separator.
