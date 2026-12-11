# Conjugate-lag innovation and rational original-fiber readout

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. The operation acts on the acquired rational moments themselves. It neither replaces them by an arbitrary real Gram completion nor assumes that a singular or small-innovation outcome occurs universally.

## 1. Actual coordinates, moments, and the lag field

Let \(K=\mathbb Q(\zeta_{2N})\), with \(N\ge4\) dyadic, \(R=\mathbb Z[\zeta_{2N}]\), \(\sigma(\zeta)=\zeta^5\), and \(E=\mathbb Q(i)\). The order of \(\sigma\) is \(f=N/2\), and its fixed field is \(E\). Fix \(1\le h\le f\).

Use the actual supplied affine source
\[
 x(y)=x_0+S y\in K,\qquad y\in\mathbb Z^d,
 \tag{1}
\]
where \(S\) is an injective rational \(N\)-by-\(d\) power-coordinate matrix. The unary ideal case has \(d=N\); the proof also permits an attained rational affine subspace of smaller rank. Its original objective \(q(y)\) is a globally nonnegative rational positive-definite affine quadratic. The original domain is this affine lattice, with at most its known forbidden original zero removed. Further ORIGINAL constraints require their own constrained-fiber solver. Auxiliary chamber restrictions may be dropped when finding an original competitor.

Suppose an exact normalized rational order-one functional \(\ell\) is acquired, with
\[
 m=\ell(y),\quad \Sigma=\ell(yy^{\mathsf T})-mm^{\mathsf T}\succeq0,
 \quad \ell(1)=1.
 \tag{2}
\]
For an original grid grade \(U\), let \(\delta>0\) be its known rational grade spacing, so \(q(\mathbb Z^d)\subseteq\delta\mathbb Z\) and \(U\in\delta\mathbb Z\). In the natural-SOS application,
\[
                         \ell(q)\le U+\delta/4.
 \tag{3}
\]
The exact PSD and energy hypotheses are checked or supplied by that proved construction; they are not consequences of arbitrary bounded-dual multipliers.

Write \(\xi=x-\ell(x)=S(y-m)\). Define the actual field elements
\[
 c_j=\ell(\xi\overline{\sigma^j\xi}),\quad 0\le j<h,
 \qquad c_{-j}=\sigma^{-j}(\overline{c_j}).
 \tag{4}
\]
All are computed by rational linear algebra and exact field arithmetic. Rational original moment coordinates commute with the Galois action. Consequently the orbit Gram is
\[
 G_{ab}=\ell(\sigma^a\xi\overline{\sigma^b\xi})
       =\sigma^a(c_{b-a}),\quad 0\le a,b<h.
 \tag{5}
\]
It is Hermitian and PSD at every embedding. This follows directly by applying any complex linear form to the images of the rational PSD covariance, and does not require a representing measure. All conjugate means are already determined by \(\ell(x)\).

## 2. A singular orbit Gram forces actual small covariance rank

For any nonzero \(b=(b_0,\ldots,b_{h-1})^{\mathsf T}\in K^h\), set
\[
 D_b=\sum_{j=0}^{h-1}\overline{b_j}\sigma^j.
 \tag{6}
\]
This is a rational \(E\)-linear endomorphism of \(K\), and its ordinary rational matrix is explicitly computable. If its largest nonzero tap is \(l\), then
\[
                  \dim_{\mathbb Q}\ker D_b\le2l\le2(h-1).
 \tag{7}
\]
Here is the elementary difference-operator proof. An order-zero nonzero operator has no kernel. If an order-\(l\) operator has a nonzero solution \(z\), substitute \(x=zu\). Its coefficients then sum to zero, so the resulting operator factors on the right through \(\sigma-1\), with a nonzero order-\((l-1)\) operator remaining. Induction bounds that latter kernel over \(E\) by \(l-1\), and \(\ker(\sigma-1)=E\) adds at most one. The condition \(l<f\) ensures the original nonzero tap list is not the zero endomorphism. This is the same Moore-kernel argument used in the published conjugate-fiber theorem.

Let \(B_b\) be the rational ordinary matrix of \(D_bS\). With the canonical power-coordinate norm \(q_0(z)=N^{-1}\operatorname{Tr}(z\bar z)\), which is ordinary Euclidean norm in this basis,
\[
 \operatorname{tr}(B_b\Sigma B_b^{\mathsf T})
   =\ell(q_0(D_b\xi))=\operatorname{av}(b^*Gb).
 \tag{8}
\]
If \(G\) is singular over \(K\), exact field elimination supplies a nonzero \(b\in\ker G\). Equation (8) is zero. A PSD matrix with zero trace is zero, so
\[
 B_b\Sigma B_b^{\mathsf T}=0,
 \quad\operatorname{im}\Sigma\subseteq\ker B_b,
 \quad\operatorname{rank}\Sigma\le\dim\ker B_b\le2(h-1).
 \tag{9}
\]
The image inclusion is over the ORIGINAL rational coordinates. It also follows from the squared Frobenius norm of \(B_b\Sigma^{1/2}\). It is not a statement about an unrelated low-rank completion.

Thus a singular lag Gram provides an unconditional bounded operation: acquire the primitive integer kernel rows of \(\Sigma\) and invoke the complete original low-rank word-or-cut terminal, at cost \(2^{O(h)}\) times polynomial written arithmetic. Alternatively the operator rows themselves provide the fiber as below. All earlier observable constraints and moment positivity are untouched.

## 3. A finite bank of exact innovation operators

If \(G\) is nonsingular, it is positive definite at every embedding. Its leading principal matrices \(G^{(j)}\), on indices \(0,\ldots,j-1\), are invertible over \(K\). For \(j\ge1\), write \(g_j=G_{[0,j-1],j}\), and define the column
\[
 b^{(j)}=(- (G^{(j)})^{-1}g_j,\ 1,\ 0,\ldots,0)^{\mathsf T};
 \quad b^{(0)}=e_0.
 \tag{10}
\]
The exact LDL innovation is
\[
 \omega_j=(b^{(j)})^*G b^{(j)}
 =G_{jj}-g_j^*(G^{(j)})^{-1}g_j>0,
 \tag{11}
\]
with \(\omega_0=G_{00}\). Each \(\omega_j\in K^+\) is totally positive. The operator \(D_j=D_{b^{(j)}}\) has highest tap \(\sigma^j\) with coefficient one. It therefore has original kernel dimension at most \(2j\), whether its prediction error is large or small.

This is a bank of exactly \(h\) source-and-moment-derived rational operators. No favorable LDL row, singular-value threshold, center, or original word is supplied. Field inverses and all denominators have polynomial written height in \(N,h\) and the original moment/source bits. No numerical reciprocal of an innovation is enumerated.

## 4. The integral projection price and the robust gate

For any bank operator, or the singular operator of Section 2, set \(B=D_bS\) in ordinary coordinates and \(k=\dim\ker B\le2(h-1)\). Acquire a basis \(T\) of the saturated integer row lattice
\[
             \operatorname{row}_{\mathbb Q}(B)\cap\mathbb Z^d.
 \tag{12}
\]
It has \(d-k\) rows. Saturation implies its Smith factors are all one, so
\[
                     T\mathbb Z^d=\mathbb Z^{d-k}.
 \tag{13}
\]
Find a rational matrix \(C\) with \(T=CB\), by an exact pivot solve, and put \(\kappa=\|C\|_F^2\). No unpriced pseudoinverse or irrational orthogonal chart is used. For \(\nu=\operatorname{av}(b^*Gb)\), positivity gives
\[
 \operatorname{tr}(T\Sigma T^{\mathsf T})\le\kappa\nu.
 \tag{14}
\]
Indeed \(B\Sigma B^{\mathsf T}\succeq0\), and \(C^*C\preceq\|C\|_F^2I\). The potentially large \(\kappa\) is the exact price of the original integral projection and is included in the measured test. For a rank-zero row space, use the empty \(T\), \(\kappa=0\), and the entire small-dimensional original source directly.

Choose \(a\in\mathbb Z^{d-k}\) by coordinatewise nearest-integer rounding of \(Tm\), with a fixed exact tie convention. Compute
\[
 E_T=\operatorname{tr}(T\Sigma T^{\mathsf T})+\|Tm-a\|^2
     =\ell(\|Ty-a\|^2).
 \tag{15}
\]
It is an exact rational. The sufficient upper bound
\[
                         E_T\le\kappa\nu+\|Tm-a\|^2
 \tag{16}
\]
uses only the lag innovation, the priced operator/source map, and the mean. One may always use the sharper exact value (15). Small innovation alone, without the denominator factor and the fractional mean term, is not claimed sufficient.

Put \(A=U+\delta>0\). The recognized robust gate is
\[
                         \ell(q)+A E_T<A.
 \tag{17}
\]
Under (3), \(E_T<3\delta/[4(U+\delta)]\) is sufficient. The actual fiber
\[
                   C_a=\{y\in\mathbb Z^d:Ty=a\}
 \tag{18}
\]
is nonempty by (13) and has ordinary rank \(k\). Compute its exact original minimum, respecting the forbidden-zero convention, in \(2^{O(k)}\) polynomial-bit time. If it has an allowed word through \(U\), return those original minimizers and ties. They are firsts at \(U=\mu\); at a larger grade they are verified competitors.

If no allowed fiber word is through \(U\), every allowed point of the fiber has grade at least \(A\). The polynomial
\[
                 h(y)=q(y)-A+A\|Ty-a\|^2
 \tag{19}
\]
is nonnegative on all allowed original integer points: use that grade bound inside the fiber, and the integer residual norm at least one outside. This also covers a rank-zero fiber containing only the forbidden point, because there are then no allowed points inside it. Equation (17) proves \(\ell(h)<0\). The cut has physical degree two and polynomial written height.

For clarity, the exact nonzero-aware fiber contract is not an unstated homogeneous SVP shortcut. For a shifted objective, first run CVP. If the excluded point is a closest point and all closest points are excluded, translate it to zero and solve the nonzero cosets modulo twice the fiber lattice. Strict midpoint convexity shows a least allowed point cannot belong to the doubled lattice. This takes \(2^k-1\) additional CVPs, including all ties. If the objective is centered at excluded zero, homogeneous SVP is also valid.

In the singular case, (9) makes the variance term zero. If a component of \(Tm\) is nonintegral, its zero-variance adjacent-integer gap is immediately a valid negative cut. Otherwise \(a=Tm\), \(E_T=0\), and (3) makes (17) automatic. Thus the singular-orbit-Gram conclusion supplies a complete original word-or-cut operation with no extra small-error promise.

## 5. Costs, retained source, and exact limitation

All steps up to fiber CVP are deterministic rational/field arithmetic, exact PSD or rank tests, saturation and integer normal forms. Their bit cost is polynomial in the written source, moment, \(N\) and \(h\) data, with a fixed original-height exponent. Kernel and pivot denominators, \(\kappa\), the nearest-mean test, and every rejected innovation row are included. There are at most \(h\) operators. The full additional cost is
\[
                    h\,2^{O(h)}\operatorname{poly}(N,d,\text{written height}).
 \tag{20}
\]
For \(h=O(\log^2(2N))\), this is strict quasipolynomial. No native-\(h\) quantum canonical call, new quantum state, or additional Fourier sampling is required. The original source preparation and moment acquisition keep their separately paid confidence and clocks. Rational rank/variance tests do not add probability of failure.

The operation uses the acquired covariance and leaves every prior moment observable unchanged; only a valid new original predicate may be returned. Normalizing that predicate and inserting an independent bounded multiplier uses the already proved exact dual-penalty and baseline-update contracts. There is no claim that an inserted cut forces the next orbit Gram to be singular or an innovation to satisfy (17).

The current theorem therefore adds a specific source-computable criterion to the low-rank terminal: singularity of a small FIELD orbit Gram already forces small actual ORIGINAL covariance rank, and its exact LDL rows provide a paid finite portfolio of robust original fibers when it is nonsingular. A local complex Gram factorization alone would not provide this conclusion. Uniformly small innovation, a low-rank rational completion for arbitrary lag data, and a bounded number of refinements remain separate questions.

### Operative predecessors

The difference-operator kernel bound and original-coordinate fiber scope are in the published [small conjugate fibers](../dyadic-single-row/SMALL_PHYSICAL_FIBERS_OF_LAST_QUOTIENTS_OF_CONJUGATE_READINGS.md). Actual packing and the union of unary original fibers are developed in [bounded conjugate scalar menus](BOUNDED_CONJUGATE_SCALAR_MENUS_AND_INPUT_AFFINE_MOVE_BANKS.md).

The complete primitive-kernel fiber and bounded cut accounting are in [low-rank dual moments](LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md); the source-acquired hypotheses (2)--(3) are provided by [positive natural dual moments](POSITIVE_DUAL_MOMENTS_FROM_AN_AUTOMATIC_SOS_GRAM_BOUND.md). The robust gate (17) is the degree-two specialization of the previously derived integral-feature variance/fiber cut, not a new generic integer-gap principle.

This proof was written analytically. No mathematical programs, tests, builds, repository writes or Git mutations were used.
