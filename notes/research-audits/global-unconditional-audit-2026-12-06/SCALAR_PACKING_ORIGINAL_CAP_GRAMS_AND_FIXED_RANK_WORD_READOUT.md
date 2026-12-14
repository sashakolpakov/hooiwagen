# Scalar packing, original-cap Grams and fixed-rank word readout

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

The original-cap metric construction extends from unary ideals to every fixed-rank rational marked lattice. The packing image need not be an ideal in the larger field. What must be a module over its ring of integers is the lattice of polynomial COEFFICIENTS, and output integrality gives exactly that module.

The same construction applies to an arbitrary ordinary rational positive lattice, without a source mark. It acquires a compatible reference metric and the full global integral coefficient module, then gives a complete original-word reader whenever the measured strict prefix test is nonzero. It does not prove that test passes on every input. The cap and its rational energy bound are written inputs; no scan through an unknown binary-high minimum grade is inferred.

## 1. An injective rational scalar packing

Begin with ordinary physical dimension \(d\ge2\), a full lattice
\[
 L=B\mathbb Z^d\subset\mathbb Q^d,\qquad B\in\mathrm{GL}_d(\mathbb Q),
 \]
and its unchanged positive rational quadratic form
\[
 q(x)=x^{\mathsf T}Gx.
 \]
The source can already be an exactly acquired first-preserving sublattice or a compact reading chart, provided its word inverse and original objective are retained. The probability and cost of acquiring that chart remain separately charged.

Choose a power of two \(N\ge d\), let
\[
 K'=\mathbb Q(\eta),\qquad \eta=\zeta_{2N},\qquad
 R'=\mathbb Z[\eta],
 \]
and supply \(d\) rationally independent elements
\(\kappa_1,\ldots,\kappa_d\in K'\). Put
\[
 Y(x)=\sum_{i=1}^d\kappa_i x_i,\quad
 W=Y(\mathbb Q^d),\quad V=Y(L).                           \tag{1}
\]
The elements \(\kappa_i=\eta^{i-1}\) always suffice. All coordinates, maps and inverse restrictions in (1) are exact rational linear algebra in the power basis of \(K'\). On physical real variables, use the same polynomial expression: each embedding acts on the field coefficients and fixes the real coordinate variables. Only at rational physical points is the packed value itself asserted to belong to \(K'\).

The additive lattice \(V\) has ordinary rank \(d\) and spans \(W\), but \(W\) can be a proper rational subspace of \(K'\), and \(V\) need not be stable under \(R'\). We do not take its \(R'\)-span, saturate it to an ideal, or add lattice points to it. The original form remains \(q\) on the \(d\) physical coordinates; it is not replaced by the coefficient norm of \(Y(x)\).

Here is the fixed-native-rank version. Suppose the original marked field is
\(K=\mathbb Q(\zeta_{2n})\), and the source has native rank \(r\), so \(d=rn\). Use an exact \(K\)-linear chart into \(K^r\), for example an acquired compact frame with its rational inverse. Choose \(M\) to be the least power of two at least \(r\), put \(N=Mn\), and take
\[
 \eta^M=\zeta_{2n},\qquad
 Y(x_0,\ldots,x_{r-1})=\sum_{j=0}^{r-1}\eta^j x_j.        \tag{2}
\]
Writing \(x_j=\sum_{i=0}^{n-1}x_{ji}\zeta_{2n}^i\), this is
\[
 Y(x)=\sum_{j<r,\ i<n}x_{ji}\eta^{j+Mi}.                 \tag{3}
\]
The exponents are distinct and lie below \(N\). Thus (2) is injective, with a literal coefficient extraction inverse on its image. It preserves the sum of coefficient squared norms in this chart, though the decoder always uses the exact ORIGINAL rational form. At fixed \(r\), the relative extension degree \(M<2r\) is fixed, and \(d\le N<2d\).

An exact field chart does not itself require a shortest word. If only the rational marked action is given, select a vector outside the previously selected \(K\)-span and append its \(n\) scalar rotations until a \(K\)-basis is obtained. Irreducibility of \(X^n+1\) makes each newly selected orbit independent of the previous span. Gaussian elimination produces the rational chart and its inverse in polynomial bit time. A compact-frame construction is optional extra preprocessing with its stated advantages and cost, rather than an unmentioned prerequisite for (1).

For an ordinary rank-\(d\) rational lattice with no mark, choose \(N\) to be the least power of two at least \(d\), use its actual ordinary basis as the physical coordinates, and take the monomial packing in (1). Thus again \(d\le N<2d\). Rank one can be solved directly by its two signed basis vectors and does not require this construction.

## 2. Scalar powers have no hidden formal dependence

Fix a numerical degree \(T\ge0\), and write
\[
 \mathcal P_T=\operatorname{span}_{K'}\{1,Y,\ldots,Y^T\}.
                                                               \tag{4}
\]
This is a space of polynomials in the \(d\) PHYSICAL real variables with coefficients in \(K'\), not functions only on an unprovided finite shell.

Its dimension over \(K'\) is exactly \(u=T+1\). To see this, choose a rational direction \(v\in\mathbb Q^d\) with \(Y(v)\ne0\). If
\(\sum_{j=0}^T a_jY(x)^j\) vanishes formally, restrict to \(x=t v\). The resulting polynomial
\[
 \sum_{j=0}^T a_jY(v)^j t^j
 \]
is zero, so every \(a_j=0\). The same proof holds after every field embedding, since a nonzero field element has no zero conjugate.

This argument is unaffected by \(d<N\). A minimal polynomial satisfied by the constant \(\eta\) is not an identity satisfied by the variable \(Y(x)\). Likewise, the fact that a single complex embedding maps the physical space into at most two real dimensions does not make the powers of its nonconstant linear form dependent.

Consequently, on any body with nonempty interior in the \(d\)-dimensional physical space, the volume Gram of (4) is positive definite at every embedding. The body is not thickened to dimension \(N\).

## 3. The actual coefficient lattice over \(R'\)

Define
\[
 \Lambda_T=\left\{(a_0,\ldots,a_T)\in(K')^{T+1}:
          \sum_{j=0}^T a_j v^j\in R'\text{ for every }v\in V\right\}.
                                                               \tag{5}
\]
Although \(V\) need not be an \(R'\)-module, \(\Lambda_T\) is one: multiplication of a polynomial by \(c\in R'\) multiplies all its values by \(c\), preserving their integrality. This uses only the output ring, not invariance of the input.

It is a full lattice of native rank \(T+1\). Choose an integer \(D>0\) clearing the power-basis denominators of an ordinary basis of \(V\). Then \(Dv\in R'\) for all \(v\in V\), so
\[
 \bigoplus_{j=0}^T D^jR'\subseteq\Lambda_T.               \tag{6}
\]
For the opposite discreteness bound, choose any nonzero \(v_1\in V\). Evaluation at \(0,v_1,2v_1,\ldots,Tv_1\) is an invertible Vandermonde matrix \(E_0\) over \(K'\). Therefore
\[
 \Lambda_T\subseteq E_0^{-1}(R')^{T+1}.                  \tag{7}
\]
The inclusions prove fullness and discreteness without factorization or ideal closure of \(V\).

The full lattice (5) is acquired exactly. Let \(b_1,\ldots,b_d\) be the actual ordinary basis of \(L\), and put \(v_i=Y(b_i)\). For \(P\in K'[X]\) of degree at most \(T\),
\[
 F(z)=P\!\left(\sum_{i=1}^d v_i z_i\right)
 \]
has total physical degree at most \(T\). The multivariate Newton identity gives
\[
 F(z)=\sum_{|\alpha|\le T}(\Delta^\alpha F)(0)
                      \prod_i\binom{z_i}{\alpha_i}.      \tag{8}
\]
Every difference coefficient uses only values at nonnegative integer
\(\beta\) with \(|\beta|\le T\), and every displayed binomial is an integer on all of \(\mathbb Z\), including negative arguments. Hence
\[
 P(V)\subseteq R'
 \quad\Longleftrightarrow\quad
 P\!\left(\sum_i\beta_i v_i\right)\in R'
       \text{ for all }\beta\in\mathbb Z_{\ge0}^d,\ |\beta|\le T.
                                                               \tag{9}
\]
There are \(m_T=\binom{d+T}{T}\) such points. They are actual source words; they are not assumed short or in the cap.

Form their \(m_T\)-by-\((T+1)\) evaluation matrix \(E\). It has full column rank: the Vandermonde points above are among the simplex evaluations, by choosing \(v_1\) as one basis vector. Select an invertible row minor \(E_0\), put \(b=E_0a\), and compute
\[
 b\in(R')^{T+1},\qquad EE_0^{-1}b\in(R')^{m_T}.          \tag{10}
\]
Express multiplication and the entries in the integral power basis of \(R'\), clear a common rational denominator, and use integer HNF or Smith form for these congruences. Pull the resulting full kernel back by \(E_0^{-1}\). This returns an actual ordinary basis of \(\Lambda_T\), its integral scalar action by \(\eta\), and exact polynomial lifts.

No enumeration of a denominator quotient is used. The module acquired is integral on ALL of the additive source \(V\), not merely on an unknown finite cap or minimum shell.

## 4. A compatible metric on the unchanged physical energy cap

Supply a positive-sided rational box \(\mathcal B\subset\mathbb R^d\), a rational \(U\), and rational confidence \(0<\delta_{\rm met}<1/2\). The body is
\[
 C=\{x\in\mathcal B:q(x)\le U\}.                         \tag{11}
\]
Any extra original chamber or congruence filters remain in the final decoder. For protection, the desired original word must actually lie in the written reference body.

Use exact rational convex QP to minimize \(q\) on \(\mathcal B\). If the minimum exceeds \(U\), discard the branch. If it equals \(U\), strict convexity makes \(C\) one rational point; test that point in \(L\), discard zero as an SVP candidate, and apply all original filters. If the minimum is below \(U\), the explicit midpoint construction from the finite-volume predecessor gives a rational inner ball of radius \(r_0>0\) and a rational outer bound, with polynomial logarithmic height.

For a positive-volume branch, put
\[
 A=\binom{d+T}{T}^{\!2}.
 \]
The convex-body polynomial inequality gives, for every embedding \(\sigma:K'\hookrightarrow\mathbb C\), every \(x\in C\), and every scalar polynomial \(P(X)\in K'[X]\) of degree at most \(T\),
\[
 |\sigma(P(Y(x)))|^2
       \le A\,\mathbb E_C|\sigma(P(Y))|^2.                \tag{12}
\]
Its physical dimension is \(d\), not \(N\).

Apply the finite rational volume-sampling construction to the features \(1,Y,\ldots,Y^T\). The only field-count change from its dyadic-unary statement is that the simultaneous concentration union uses \(N\) embeddings. More explicitly, choose cells of diameter at most
\(r_0/(1024T^2A)\) when \(T\ge1\), and let \(h\) be their fixed binary traversal depth. Use relative volume accuracy
\[
 \epsilon_{\rm vol}=\frac{1}{2^{14}A\max(1,h)}
 \]
at each positive child, and the sample count
\[
 s=\left\lceil 2^{14}A
      \left[1+\left\lceil\log_2\frac{8N(T+1)}{\delta_{\rm met}}
                    \right\rceil\right]\right\rceil.    \tag{13}
\]
Each of at most \(2sh\) adaptive volume calls receives failure allowance
\(\delta_{\rm met}/(16s\max(1,h))\). A constant feature bank \(T=0\) is handled directly.

The proof of that construction depends only on convexity in \(\mathbb R^d\), physical polynomial degree, the number of local matrix coordinates, and the number of embeddings. It never uses \(R'\)-stability of the source. In detail, real directional Markov bounds give a relative cell-representative perturbation at most \(1/256\). An analysis-only correction of inaccurate volume estimates gives independent auxiliary samples with finite-law TV error at most \(1/(1024A)\). This changes normalized covariance by at most \(1/512\). Matrix Chernoff with (13), followed by the adaptive-failure union bound, supplies the same simultaneous relative comparison. Finite dyadic coins and all volume precision and conditioning costs remain paid.

For each actual rational sample \(y\in C\), its packed value \(Y(y)\) lies exactly in \(K'\). Form its field outer-product matrix, average the samples, and multiply by \(4/3\):
\[
 \widehat H_{ij}=\frac1s\sum_{\ell=1}^s
       \overline{Y(y_\ell)^i}Y(y_\ell)^j,\qquad
 H_+=\frac43\widehat H,\quad 0\le i,j\le T.              \tag{14}
\]
This is ONE exactly written \(K'\)-Hermitian matrix. With probability at least \(1-\delta_{\rm met}\), at every embedding,
\[
 H_{C,\sigma}\preceq\sigma(H_+)
                   \preceq\tfrac53 H_{C,\sigma},         \tag{15}
\]
where \(H_{C,\sigma}\) is the true volume Gram. That true Gram need not belong to \(K'\). Exact field arithmetic of (14) must not be confused with a deterministic certificate of the probabilistic comparison (15).

Check positivity of the rational trace Gram of \(H_+\) exactly and discard a nonpositive result. This does not certify (15); its failure budget is charged to the complete algorithm. If only a rational rectangle is used, product moments instead give its exact true field Gram deterministically, with the rectangular point factor and without volume-sampling error. No comparison between that rectangle metric and the energy-cap metric is assumed.

## 5. Why canonical filtration is legitimate in the larger field

Equip the ACTUAL coefficient module \(\Lambda_T\) with the normalized trace metric of \(H_+\). Multiplication of coefficient vectors by \(\eta\) is integral on this module and is isometric, because \(\eta\bar\eta=1\). Thus the required marked-lattice input for canonical filtration is supplied at native rank \(T+1\) over the degree-\(N\) dyadic field, regardless of whether the source \(V\) had that action.

If the algorithmic interface is stated over the maximal real subfield, restrict scalars to \((K')^+\), obtaining native rank \(2(T+1)\). Uniqueness and isometry invariance of canonical filtration make every term stable under \(\eta\), so its span and the recovered coefficient terms are \(K'\)-linear. This fixed factor in native rank is absorbed in the bound below.

For every original word \(x\in L\cap C\), evaluation is an \(R'\)-linear map
\[
 \operatorname{ev}_x:\Lambda_T\longrightarrow R',
 \qquad a\longmapsto\sum_j a_jY(x)^j.                   \tag{16}
\]
It is linear in the coefficients, not in the source word. Its integrality follows from (5). On event (15), (12) makes its squared operator norm at each embedding at most \(A\).

Compute the complete canonical prefix whose squared constituent slopes are strictly below \(1/A\). Every polynomial in this prefix vanishes at every \(x\in L\cap C\). To justify the full-prefix statement, first rescale the metric by \(A\). On its first semistable term a nonzero evaluation would give a rank-one quotient of squared scale below 1, since the saturated kernel has slope at least the semistable slope. The contracted nonzero image is an integral ideal of \(R'\), whose scale in the canonical coefficient metric is at least 1. This is impossible. Evaluation therefore descends through that term with no increase in quotient operator norm; repeat for each constituent slope below the cutoff.

This uses actual kernels and image ideals, so no freeness assumption on the coefficient module or its terms is required. The source word is never multiplied by an arbitrary element of \(R'\). The source's failure to be an ideal therefore creates no gap in this argument.

## 6. Complete original-word decoding

If the prefix is zero, the branch supplies no polynomial. Otherwise choose any nonzero lifted coefficient vector and form its exact polynomial \(P(X)\in K'[X]\). Formal independence in §2 guarantees that this polynomial is not formally zero.

A nonzero constant has no roots and gives no candidate. In every other case factor \(P\) over \(K'\) by the standard unconditional classical number-field factorization algorithm. Retain its distinct linear roots \(z\in K'\); there are at most \(T\).

For every such root perform the following exact tests:

1. Solve \(Y(x)=z\) in the written rational image \(W\). Reject if \(z\notin W\). Injectivity gives at most one rational physical vector \(x\).
2. Test \(B^{-1}x\in\mathbb Z^d\), or the equivalent actual-source HNF membership. Discard \(x=0\) for SVP.
3. Check (11), the exact half-open chamber if present, and all supplied original filters. Compute its unchanged rational objective \(q(x)\), and apply the retained word inverse to the original input.

Every retained candidate is an actual original word. On the declared metric and filtration correctness events, every nonzero original word in \(L\cap C\) that satisfies the final filters is among these candidates. There is no root-hit probability: the entire finite field-root list is read. Roots outside the packed subspace, nonintegral roots, roots outside the body, repeated roots and empty branches all have the same paid handling.

For a paid family of bodies, compare the original costs of all genuine nonzero candidates. If one branch contains an original minimum and has a nonzero passing prefix, the least returned cost is the original minimum. This is a CONDITIONAL completeness statement with an unconditional, input-built acquisition and decoding procedure; it does not establish the passing premise.

**A determinant test when evaluation loses rank.** More generally let \(H_z\) be the pullback of the original output Gram under an integral, coefficient-linear evaluation at \(z\), and let \(H=\ell H_z>0\). Acquire its first canonical semistable section \(S\), of ordinary dimension \(m\) and squared slope \(s\). Check the common zeros on the cap first, for instance by factoring one nonzero unary polynomial and testing every root in the original source. For a surviving first \(z\), the evaluation image has positive ordinary rank \(d\). Semistability bounds the squared determinant scale of the quotient by the saturated kernel above by \(s\). The image has minimum at least \(q(z)\), so its squared determinant scale is at least \(q(z)/\gamma_d\), where \(\gamma_d\) is the Hermite constant. The ratio of these determinants is the product of the nonzero generalized eigenvalues, with the scales raised to power \(d\). Hence
\[
 \operatorname{tr}(H_S^{-1}H_{z,S})\ \ge\ d\,q(z)/(\gamma_d s).
\]
For \(c_0\le\min_d d/\gamma_d\), if \(ms<c_0\ell q\), choose rational \(a\) with \(s/c_0\le a<\ell q/m\). The row \(a\operatorname{tr}(H_S^{-1}H_{z,S})-q(z)\ge0\) separates the query from the firsts. Replacing \(q(z)\) by a certified lower bound on the original minimum gives a whole-cap test with its own strict comparison. The cost includes the coefficient rank, Gram acquisition and all common-zero checks.

The distinction between coefficient tests matters even at an exact shell. On a norm-one unitary ideal \(I\) in the [large-profile-denominator family](../dyadic-single-row/AFFORDABLE_PROFILE_DENOMINATOR_AT_FULL_SCALE.md), take a first \(x\), \(\lambda^2=(\mu-1)/\mu\), and multiply each conjugate pair of embeddings of \(\lambda x\) by independent conjugate circle phases. The real law lies on \(q=\mu-1\). Phase orthogonality splits every holomorphic coefficient module \(\bigoplus_{j=0}^h I^{1-j}T^j\) into unary blocks of squared scale \((\lambda^2[I:Rx]^{2/n})^j\). The constant block has minimum \(\mu\), the linear block has minimum \(\mu-1\), and every higher block has minimum greater than \(\mu-1\) on these classes. Increasing the holomorphic degree produces no strict shortening.

The linear and quadratic coefficient Grams already give the mean \(m_0=\ell(z\bar z)\) and normalized trace of \(\ell((z\bar z)^2)\) by trace pairing. Here \(m_0=\lambda^2 x\bar x\) and the measured trace variance is zero. All original norm profiles are integral. If \(m_0\) were integral, \(x\bar x/\mu\) would be totally positive integral of normalized trace one, hence equal to one by AM–GM, contradicting the nontrivial profile denominator of these classes. In the orthogonal dyadic integral basis of the real subfield the squared lengths are \(d_0=1\), \(d_j=2\) otherwise. The adjacent-integer gaps force trace variance at least \(\sum_j d_j\{m_{0,j}\}(1-\{m_{0,j}\})>0\). This quartic inequality separates the same real query using its existing Grams. The example concerns the stated holomorphic family on this real law.

## 7. Costs and the word-count limitation

Let \(\beta\) include the actual source/chart and its inverse, the original rational metric, packing coefficients, box endpoints, energy cap, and all written parameters. The field degree is \(N\), the physical dimension is \(d\), and the coefficient native rank is \(T+1\). Keep these three parameters distinct.

The complete classical work for packing, simplex acquisition, exact normal forms, finite volume sampling, field Grams and finite root inversion is bounded by
\[
 (d+N+T+1)^{O(T+1)}
       \operatorname{poly}(\beta,\log(1/\delta_{\rm met})).
                                                               \tag{17}
\]
The exponent on the original binary height is fixed. Powers of a denominator have \(O(T)\) times its bit height; simplex cardinality and exact matrix sizes are explicitly charged. The volume primitive pays polynomial numerical inverse relative accuracy, and its dependence on inner radius or slack is through their binary logarithms. Field factoring is polynomial in \(N\), numerical degree and the acquired coefficient height.

The generic canonical-filtration clock is separately
\[
 \exp\!\left(O((T+1)^4\log^2(2N)+(T+1)^8)\right)
             \operatorname{poly}(\text{acquired height},
                                  \log(1/\delta_{\rm fil})),    \tag{18}
\]
with the inherited certified correct-output/recognized-failure interface amplified to a written failure allowance \(\delta_{\rm fil}\). Its failure allowance, the metric budget, any earlier source-chart budget, and the number of bodies are all included in a global union bound. A bounded adaptive portfolio allocates those allowances before each call or by a summable schedule. No numerical grade scan is hidden in these clocks.

For fixed \(T\), fixed source native rank \(r\), and \(N=Mn=O_r(n)\), the full procedure has strict \(2^{O_{r,T}(\log^2(2n))}\operatorname{poly}(\beta)\) cost. For an ordinary rank-\(d\) input with \(N<2d\), it has strict \(2^{O_T(\log^2(2d))}\operatorname{poly}(\beta)\) cost. No source mark is needed in the latter result; the coefficient module has the new mark. At \(T=O(\log d)\), the classical part remains strict quasipolynomial, but (18) has a larger generic rank dependence and must not be suppressed.

There is an elementary necessary condition for this particular scalar terminal. If a nonzero degree-at-most-\(T\) prefix polynomial vanishes on all actual words in \(L\cap C\), then
\[
                            |L\cap C|\le T.              \tag{19}
\]
Packing is injective, so these words give distinct field roots. The count includes zero if it belongs to the reference body, even though zero is discarded by the final SVP reader.

In a marked source, a root-invariant cap containing one nonzero word contains its \(2n\) distinct scalar rotations. Consequently it cannot have a passing nonzero scalar prefix of degree below \(2n\); if it also contains zero, degree at least \(2n+1\) is necessary. Supplied chamber inequalities can break this orbit count. The unary singleton-chamber construction is relevant at its actual first grade, but it neither identifies that grade nor says that a larger incumbent cap contains at most \(T\) words. Singleton occupancy alone also does not force the determinant gate to pass.

Thus the all-input statement proved here is actual metric acquisition, actual integral coefficient-module acquisition and a completely priced field-root/original-word terminal for every written body. It is not an all-input exact-SVP theorem.

## 8. Operative sources and provenance

- The full [finite-volume construction](FINITE_VOLUME_SAMPLING_AND_COMPATIBLE_POLYNOMIAL_GRAMS_ON_ORIGINAL_CAPS.md) has reviewed source-draft SHA256 c795a12f50d769235ebfe383b114b2d747ce7f98a1f6bcd326f28a5d858691d8. It supplies exact rational convex QP, the finite volume-to-sample interface, relative perturbation, adaptive estimator coupling, and all-site matrix concentration. The extension above explicitly replaces physical dimension and embedding count by \(d\) and \(N\), respectively.
- The whole-source simplex argument is the published [integer-valued polynomial image acquisition](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md). Its use does not require ideal invariance of the input additive lattice.
- [Compact canonical frames and joint Fourier equations](../../advent-2026-working/COMPACT_CANONICAL_FRAMES_AND_JOINT_FOURIER_EQUATIONS.md) supplies the optional fixed-rank compact physical chart. [Exact canonical filtrations](../../advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) supplies the coefficient-filtration algorithm with its rank, height and failure contract.
- The classical field-root interface is recorded in [one homogeneous relation and exact original readout](ONE_HOMOGENEOUS_RELATION_AND_EXACT_ORIGINAL_READOUT.md); here its standard number-field polynomial factorization is followed by a simpler injective rational packing inverse.
- The separately reviewed [unary singleton refinement](BIASED_INTEGRAL_ISOLATION_AND_SINGLETON_FIRST_SHELL_CHAMBERS.md) has source-draft SHA256 6021dfb71c5d7d0ca8a9acd68aa59d573eae7035b3496459625a1065cefc3048. It is not used as a supplier of an unknown first grade, a passing cap metric, or a higher-rank singleton chamber.

The scalar-packing construction uses a fixed-relative-degree dyadic extension for a fixed-rank marked source. This proof separates the additive source from its output-integral coefficient module and retains the actual original objective.
