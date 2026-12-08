# Exact interval bounds on a negacyclic path

Alexander Kolpakov

The path compiler has polynomial written size and an exact compact endpoint cost. Neither fact supplies an interval minimum in quasipolynomial time. This audit prices the strongest bank of small-coordinate interval bounds, including its adaptive positive semidefinite weights. It also records which proposed shortcuts fail and which interval-count question remains open. No new numerical experiments were run.

## The complete prefix can be eliminated

Use the cyclic coefficient lattice
\[
 V=\mathbb Z^D+\mathbb Z u/Q,\qquad D=rn,
\]
with odd \(Q>1\) and every coordinate of \(u\) a unit modulo \(Q\). Rescale the label so that \(u_{D-1}=1\bmod Q\). In the path basis (2), let \(a_i=u_i/u_{i+1}\bmod Q\) and \(A_i=\prod_{j=i}^{D-2}a_j\), with \(A_{D-1}=1\). The integral prefix columns form a unimodular basis of \(\mathbb Z^{D-1}\). Thus fixing the last path coordinate \(t\in\mathbb Z\) leaves independent integer translates in every preceding physical coordinate. Its exact least squared cost is
\[
 E(t)=\frac{t^2}{Q^2}+
       \sum_{i<D-1}\operatorname{dist}(A_i t/Q,\mathbb Z)^2.       \tag{1}
\]
A minimizing prefix follows by rounding and triangular substitution, in polynomial bit time. The products have polynomial bit length, and for integer \(t\) they can be reduced modulo \(Q\) in the distance terms. At \(t=0\), the unconstrained answer is zero; the least nonzero prefix has cost one. Centering \(t\bmod Q\) suffices for every nonzero label, so exact SVP compares one with the least value of (1) on \(0<|t|\le(Q-1)/2\).

Within a track the \(a_i\)'s are the same residue \(\xi^{-1}\). Track order introduces only \(r-1\) bridges. This compresses the coefficients of (1), but its minimization is precisely the original cyclic-label selection problem. The earlier homogeneous-cycle lower envelope likewise prices a transfer on a stored state set without bounding its size. [Path compiler](POLYNOMIAL_BIT_PATH_CHARTS.md) · [Cyclic reduction](SAME_RANK_CYCLIC_CUBE.md) · [Homogeneous cycle](../../HOMOGENEOUS_INTEGER_CYCLE.md)

## Every named small window has an exact bit-cost

Write \(r_i(t)=\operatorname{center}_Q(A_i t)\), including \(r_{D-1}(t)=t\) on the centered range. Fix a nonempty integer interval \(I=[L,U]\) in that range, a coordinate set \(T\) of size at most \(k\), and a rational \(Y_T\succeq0\). The exact local quantity is
\[
 m_T(I,Y_T)=\min_{t\in I\cap\mathbb Z}
                  Q^{-2}r_T(t)^{\mathsf T}Y_T r_T(t).             \tag{2}
\]
Introduce integers \(z_i\) for \(i\in T\), put \(r_i=A_i t-Qz_i\), and impose
\[
 L\le t\le U,\qquad -(Q-1)\le2r_i\le Q-1.                       \tag{3}
\]
These linear inequalities force the actual centered residues. They are essential when \(Y_T\) has cross terms: freely minimizing over all integer lifts need not select the coordinatewise centered lift. Representatives \(A_i\bmod Q\) and centered \(t\) give \(|z_i|\le Q\), so add this redundant explicit bound if desired.

The objective is a convex quadratic in at most \(k+1\) integer variables. Clearing rational denominators preserves convexity and costs polynomially many bits. Bounded quasiconvex integer minimization therefore computes (2), and an attaining endpoint, in
\[
                   2^{O(k\log(k+1))}\operatorname{poly}(\beta), \tag{4}
\]
where \(\beta\) includes all written coefficients, interval endpoints and \(Y_T\). This is a classical operation, not a supplied local oracle. Empty integer intervals are detected before calling it. Excluding label zero splits an interval into at most two. [Hildebrand and Köppe, Theorem 1.1](https://arxiv.org/pdf/1006.4661#page=2)

For all \(k\le\operatorname{polylog}D\), (4) is quasipolynomial in dimension with a fixed polynomial dependence on the written heights. Taking \(T\) to be all coordinates instead leaves growing-dimensional integer optimization and does not prove the target bound.

## The entire adaptive PSD bank is also priced

Let \(\mathcal T\) be all nonempty coordinate sets of size at most \(k\), and let \(M=|\mathcal T|\le D^{O(k)}\). Denote extraction to \(T\) by \(E_T\). On a named nonempty interval maximize
\[
 \sum_{T\in\mathcal T} b_T
\]
subject to
\[
 Y_T\succeq0,\qquad
 \sum_T E_T^{\mathsf T}Y_TE_T\preceq I_D,\qquad
 b_T\le Q^{-2}r_T(t)^{\mathsf T}Y_Tr_T(t)\quad(t\in I\cap\mathbb Z).
                                                                    \tag{5}
\]
A feasible point is a valid lower bound on the full centered score throughout \(I\). Every window may choose its own minimizing endpoint in (2); (5) does not require these endpoints to agree.

This convex optimization has an exact separation oracle. First test all PSD constraints by rational symmetric elimination. Once those tests pass, call (2) for each \(T\); a violating endpoint supplies one rational linear inequality in the entries of \(Y_T,b_T\). No enumeration of the interval or of its wraparound cells is used.

For completeness, the additive-accuracy price does not assume a well-conditioned optimum. The shared budget gives \(\|Y_T\|_{\rm op}\le1\). Restrict \(b_T\) to \([-1,k+1]\); this loses no optimum, since every local cost is nonnegative and at most \(k/4\). The objective optimum lies in \([0,D/4]\), by comparison with any one endpoint. A rational strict interior point is
\[
                 Y_T=(4M)^{-1}I,\qquad b_T=-1/2 .
\]
The shared PSD slack is at least \(3I/4\), and every local inequality has slack at least \(1/2\). Mix any optimum with this point using weight
\(\theta=\min\{1/2,\varepsilon/[4(D+M+1)]\}\).
The objective loss is less than \(\varepsilon/4\). Entry perturbations of size \(\delta\) alter a local matrix by operator norm at most \(k\delta\), the shared matrix by at most \(Mk\delta\), a local inequality by at most \((1+k^2/4)\delta\), and the objective by at most \(M\delta\). Consequently
\[
 \delta\le\min\{\theta/[32M(k+1)^2],\,\varepsilon/(8M)\}
\]
gives a known feasible ball whose objective stays within \(\varepsilon\) of the optimum. Standard bounded ellipsoid optimization with this inner-radius bound yields a verified rational bank and an additive-\(O(\varepsilon)\) optimum bound. All failed separation tests are charged. Its cost is
\[
 D^{O(k)}2^{O(k\log(k+1))}
             \operatorname{poly}(\beta,\log(2+1/\varepsilon)).          \tag{6}
\]
The same separation and interior-slack method already appears for support floors; here exact interval optimization replaces explicit local label lists. This is a cost refinement of that method, not a new unrestricted SVP theorem. Exact equality at the limiting SDP optimum is not claimed decidable by a fixed precision; use a strict grade margin. [Existing PSD-bank search](OVERLAPPING_PAIR_SUPPORT_CERTIFICATES.md)

## A uniform width bound, with its limited consequence

Put \(\Lambda=\lambda_1(V^\#)\), in length units. Let \(S\) exclude the terminal coordinate and have \(k\) entries. The projection \(\Gamma\) of \(V\) to \(S\cup\{D-1\}\) is a full rational lattice: it contains \(\mathbb Z^{k+1}\) and lies in \(Q^{-1}\mathbb Z^{k+1}\). Its dual is \(V^\#\) intersected with that coordinate plane. Hence \(\lambda_1(\Gamma^\#)\ge\Lambda\), and Euclidean transference bounds its covering radius by
\[
                             R=(k+1)/(2\Lambda).
\]
For any physical terminal interval \(J\subset(-1/2,1/2)\) of width greater than \(2R\), apply covering at the vector whose selected coordinates are zero and whose terminal coordinate is the midpoint of \(J\). The resulting projected lattice point has terminal in \(J\) and selected squared cost at most \(R^2\). Centering its selected coordinates cannot increase that cost. If \(0\notin J\), its label is nonzero. The corresponding integer interval is \(QJ\cap\mathbb Z\), including the appropriate open-endpoint adjustment.

It follows for disjoint groups \(S_a\), each of size at most \(k\), that whenever \(J\) is this wide their exact separate minima obey
\[
       \sum_a m_{S_a}(I_J,I_{|S_a|})
                   \le\sum_a\frac{(|S_a|+1)^2}{4\Lambda^2}.          \tag{7}
\]
Here \(I_J=\{t\in\mathbb Z:t/Q\in J\}\) and \(I_{|S_a|}\) is the identity matrix. The terminal contribution may be added as its exact minimum over \(Q^{-1}\mathbb Z\cap J\). The witnesses in (7) can differ between groups. The argument grants the true \(\Lambda\) only for analysis; an algorithm using its value must compute a certified lower bound at a charged cost.

There is also a bound for the fully overlapping PSD bank (5). Let \(c\) be the midpoint of \(J\), let \(w=c e_{D-1}\), and put \(R=(k+1)/(2\Lambda)\). For every \(T\), apply covering to \(T\cup\{D-1\}\) at the corresponding projection of \(w\). Its witness has centered selected coordinates \(E_Tw+\delta_T\), with \(\|\delta_T\|\le R\), and an endpoint in \(J\). These endpoints may differ. The triangle inequality in the direct sum of the spaces acted on by \(Y_T^{1/2}\) gives
\[
 \sum_T m_T(I_J,Y_T)
 \le \left(
       \sqrt{\sum_T (E_Tw)^{\mathsf T}Y_T E_Tw}
       +\sqrt{\sum_T\delta_T^{\mathsf T}Y_T\delta_T}
      \right)^2
 \le \left(|c|+R\sqrt D\right)^2.                               \tag{8}
\]
Here the shared PSD budget bounds the first square root by \(|c|\), and
\(\sum_T\|Y_T\|_{\rm op}\le\sum_T\operatorname{tr}Y_T\le D\)
bounds the second. This applies to every adaptive choice in (5) on such a broad interval.

On scaled high-minimum selfdual inputs these estimates explain why broad intervals can survive even the optimized bank at an empty cap. At a squared cap \(C\), only the terminal range \(|t/Q|\le\sqrt C\) can matter. Its elementary resolution scale is \(O(1+\Lambda\sqrt C/(k+1))\). For \(V=F^{-1}L\), \(\|F/s-I\|\le\rho<1\), selfdual \(L\), and \(C=B/[s^2(1-\rho)^2]\), one has
\(\Lambda\sqrt C\le[(1+\rho)/(1-\rho)]\sqrt{\mu(L)B}\).
This scale is polynomial for polynomial \(B\); no such statement is made for arbitrary binary \(B\). A grid at that scale is not a sufficient certificate: neither (7) nor (8) bounds the further adaptive refinements needed to finish. In particular, they give no exponential interval-count bound by themselves.

The common affine-lattice-guard theorem does not automatically apply to (5): its arithmetic floors range over a coset, whereas (2) conditions them on an additional real address interval. Replacing that interval by separate endpoint equalities can introduce an enormous union. [Affine-guard theorem and its scope](AFFINE_GUARD_FLOORS.md)

## A calibrated obstruction in the original generator order

The separate construction in [Cyclic interval window cost](CYCLIC_INTERVAL_WINDOW_COST.md) proves an exponential count for precisely the independently minimized PSD bank, at a cap below the true minimum. Its intervals use the original compiler generator \(F^{-1}1\). The local optimizer and bank construction (2)–(6) apply to this ordering too: use the original numerator residues rather than the unit-terminal normalization.

Here is the independent proof check. On the source cube, take \(m=(2n)!\), \(Y=2/(1-X)=\sum_{i<n}X^i\), and \(W=1-m+mY\). The written basis \(W,X,\ldots,X^{n-1}\) is unimodular and permits this \(W\) as the compiler's first local and cyclic choice. For \(F=s+W\) with the stated large admissible scale, the transformed source axes are exactly the first shell; their common squared cost \(\mu(V)\) lies between \((s+\|W\|)^{-2}\) and \((s-\|W\|)^{-2}\). This is an actual calibrated cap, and its value is computable from the displayed axes.

The coefficients of \(Y^j\), as functions of the site index, have degree \(j-1\) and leading coefficient \(2^{j-1}/(j-1)!\), by discrete antidifferentiation of \((1-X)Y^j=2Y^{j-1}\). On any \(b\le h\) distinct sites this gives the displayed nonzero Vandermonde determinant. It divides the common integer \(M\) specified in the primary, so Cramer's rule interpolates every \(M\)-divisible source word on those sites by an integral polynomial \(P_T(W)\) of degree at most \(b\). The primary's constants bound both its coefficient sum and the norm of the source difference, uniformly over all site sets.

The addresses
\[
 k_z=M\sum_{j=h+1}^{n-1}d_j s^j,\qquad
 0\le d_j\le\lfloor\sqrt s\rfloor,
\]
are distinct, separated by at least \(Ms^{h+1}\), and lie below \(Q/4\). In any interval containing three, select a middle address. For each window \(T\), its own interpolant changes that address by at most \(K\sqrt s\,s^h<s^{h+1}/4\). Its witness therefore remains in the same interval and has nonzero label. The selected source coefficients vanish. Applying \(F^{-1}-I/s\) bounds each selected physical coefficient by \(1/(500ns)\), already in the centered range. Every window score is consequently at most its trace times \(1/(250000ns^2)\). Summing the PSD trace budget gives less than \(\mu(V)/100\), independently of the number or adaptive choice of windows.

Thus an interval certified empty through \(\mu(V)/2\) contains at most two of these addresses. Their number is
\((1+\lfloor\sqrt s\rfloor)^{n-h-1}-1\), proving the stated
\(\Omega(s^{(n-h-1)/2})\) interval count. The argument grants exact local minima and the optimal bank, so the priced procedure (6) does not evade it.

This is an obstruction to that complete interval certificate on an easily recognized cube source. It is not an SVP lower bound. Nor may it silently be transferred to the normalized terminal order used in (1): multiplication by a unit modulo \(Q\) permutes labels but need not preserve consecutive intervals. The primary now supplies the separate normalized-terminal argument audited next. Arbitrary adaptive reordering and enforcing one common endpoint across windows require other arguments. No numerical replay of this construction was needed.

## Source constraints escape both separate-window constructions

In normalized terminal order, the same accepted cube pencil has \(|W_{0j}|=m\) for every \(j\ne0\). For many integers \(l\), each source word \(-l\operatorname{sign}(W_{0j})e_j\) has a centered physical representative whose terminal lies within \(m/(4s^2)\) of \(lm/s^2\). Any window with at most \(n-2\) coordinates can omit such a \(j\). Its own witness then has small window norm by \(F^{-1}-I/s\). The disjoint cores and trace budget prove the normalized-order separate-window count without changing the original-order argument. The Neumann error, strict centering and cap calibration pass independent check.

There is a valid stronger cut on that very family. At compiled cap \(b=(s-\|W\|)^{-2}\), one actual source coordinate must satisfy
\[
 y_0\in\mathbb Z,\qquad
 |y_0-st/Q|\le \|e_0^{\mathsf T}W\|\sqrt b.
\]
On the long displayed range, \(st/Q\) lies strictly between the error bound and \(1/4\), with error below \(1/4\). No integer \(y_0\) works. One cut removes all but \(O(\sqrt n)\) of the cores. This does not contradict their window-floor lower bounds.

The original-order family also admits a full-source digit test. With the public Krylov matrix \(C=[e,We,\ldots,W^{D-1}e]\), let \(\Delta=|\det C|\), \(A_0=\Delta C^{-1}\), and \(\delta=d_L\Delta\), where \(d_L=[\mathbb Z^D:L]\). For \(x\in L\), its original label satisfies
\[
 \delta k\equiv \sum_{i=0}^{D-1}(A_0x)_i(-s)^i\pmod Q.
\]
The factor \(d_L\) is necessary because the prescribed generator is \(F^{-1}d_Le\). With the checked scale inequalities the centered residue is the literal evaluation, and its balanced digits are exactly the bounded integer readings \(A_0x\). The highest nonzero digit restricts the possible magnitude to one of \(D\) bands. These bands reject the whole earlier exponential family using \(O(D)\) original-order intervals.

More generally, split an interval of integer span \(w_I\) at the wraps of multiplication by \(\delta\), and guess its high radix prefix leaving \(t\) low digits unknown. The stated number of wrap-prefix trials is
\(O(1+\delta w_I/Q+\delta w_I/s^t)\).
Fixing the \(D-t\) high readings, retaining the congruence modulo \(\delta\), and imposing the interval inequalities leaves a translated source lattice of rank at most \(t\). Bounded convex integer minimization prices the genuine source-constrained optimum at \(2^{O(t\log(2+t))}\operatorname{poly}(\beta)\) per trial. This operation includes rejected prefixes and does not assume that a minimum-bearing interval has already been found. Its trial count, not only the per-trial cost, is needed for any global guarantee. [Both cuts and exact prefix completion](CYCLIC_INTERVAL_WINDOW_COST.md#source-digits-that-certify-whole-original-label-intervals)

## Few common readings still leave many actual labels

The common-reading procedure retains compatibility rather than adding independent window minima. Choose \(h\) independent dual rows \(A_i\in V^\#\), and let \(e\) be the unit terminal coordinate. For each integer tuple \(a=Av\), Hermite form gives exactly the possible integers \(t=Qe^{\mathsf T}v\) and their stride. Orthogonal projection onto
\(U=\operatorname{span}_{\mathbb R}(A_1,\ldots,A_h,e)\)
gives the true real minimum subject to both \(Av=a\) and the terminal value. Each surviving terminal can be completed by coordinate rounding.

That rounding may change \(Av=a\). It is exact at the terminal label, not necessarily on the prescribed \(a\)-fiber. It lowers the norm and remains a valid word of \(V\), so global SVP coverage is preserved. Every true shortest word is considered in its own reading branch.

There is an intrinsic lower bound on the advertised box-times-stride price. Write \(A'\) for \(A\) with the terminal column deleted, and choose a representative \(u\) with \(u_e=1\). Since \(A\in V^\#\subset\mathbb Z^D\), \(c=Au/Q\) is integral. The exact image relation is
\[
                          a=A'z+ct,\qquad z\in\mathbb Z^{D-1}.
\]
If \(e\) is outside the row space, \(A'\) has full row rank and the terminal stride is the order of \(c\) in \(\mathbb Z^h/A'\mathbb Z^{D-1}\). Hence
\[
 d_A\le \gcd(\text{maximal minors of }A')
       \le \operatorname{vol}(A')
       =\|\operatorname{proj}_{\ker A}e\|\operatorname{vol}(A).
\]
The reading-width product is at least \(b^{h/2}\prod_i\|A_i\|\), while the terminal factor is at least \(2Q\sqrt b/\operatorname{vol}(A)\). Their product is at least \(2Qb^{(h+1)/2}\). If \(e\) lies in the row space, the saturated dual row lattice intersects \(\mathbb Re\) in \(Q\mathbb Ze\) and its coordinate projection is integral. Its covolume is at least \(Q\); the singleton-terminal width product is at least \(Qb^{h/2}\). For \(b\le1/4\) this also implies \(2Qb^{(h+1)/2}\). These bounds allow arbitrary input-selected rows and heights.

More importantly, the problem is not just an inflated product bound. Put \(d=\dim U\), \(K=\operatorname{proj}_U\mathbb Z^D\), and \(\Gamma=\operatorname{proj}_U V\). These are full lattices in the rational space \(U\). The terminal coordinate makes \(V/\mathbb Z^D\to\Gamma/K\) injective, so \([\Gamma:K]=Q\). An independent set of projected coordinate axes generates a sublattice of \(K\) whose Gram–Schmidt lengths are at most one. Thus \(\rho(K)\le\sqrt d/2\).

For \(0<b\le d\), scaling the Voronoi cell of \(K\) by \(\sqrt{b/d}\) gives a subset of the radius-\(\sqrt b/2\) torus ball of Haar measure at least \((b/d)^{d/2}\). Average a translate of this ball against the \(Q\) points of \(\Gamma/K\). One translate contains at least \(\lceil Q(b/d)^{d/2}\rceil\) distinct labels. Subtract one hit from the others. Consequently at least
\[
                  \left\lceil Q(b/d)^{d/2}\right\rceil-1           \tag{9}
\]
distinct nonzero labels have projected representatives of squared norm at most \(b\). Each representative lifts to an actual \(v\in V\), giving integral readings \(Av\), exact HNF membership, and a common real completion through the cap. For \(b<1/4\) its terminal is already centered. The unit terminal prevents collisions. Restricting to one sign loses at most a factor of two.

At \(b=\mu(V)/2\), every one of these labels fails full-word repricing. For the near-scalar compiler, \(Q\) grows as \(s^D/d_L\), while \(b\) is of order \(\mu(L)/s^2\). For a small fixed row-space dimension, (9) has the factor \(s^{D-d}\). Thus large legal scales defeat explicit completion even after caching duplicate labels and choosing the rows from the full Gram. The primary has an independent interval-pigeonhole proof with the same exponent. This count concerns one row-space test, not arbitrary intersections or implicit processing. [Common-reading procedure and survivor count](CYCLIC_INTERVAL_WINDOW_COST.md#how-many-distinct-terminal-labels-pass-common-readings)

## Simultaneous survival on high-minimum inputs

The primary extends the last distinction to many reached low-rank tests on genuinely high-normalized-minimum inputs. The Gaussian is a mathematical counting measure; its preparation is not assumed. Write \(g=Q^{-2/D}\), assume \(\mu(V)/g\ge\alpha D\) for fixed \(\alpha>0\), \(\mu(V)<1/4\), and put \(b=\mu(V)/2\), \(\sigma=2^{1/D}\sqrt g\).

Poisson summation gives total Gaussian mass at least two, so zero has probability at most \(1/2\). The linear Gaussian moment bound gives centered-cube failure probability at most \(2D e^{-\pi/(4\sigma^2)}=o(1)\). A half-net in any rank-\(k\) test space \(U\) gives
\[
 \Pr\{\|\operatorname{proj}_U X\|^2>b\}
                   \le5^k e^{-\pi b/(4\sigma^2)}.
\]
For every surviving centered \(X\), all tests use the same genuine word and label: \(A_iX\) are integral, their combined HNF conditions hold, and the projections satisfy their respective cap inequalities. A centered nonzero label has probability at most \(e^{-\pi\mu(V)/\sigma^2}/2\).

It follows that a complete exclusion using \(M\) realized test spaces of rank at most \(k\) and \(P\) individually repriced labels or sign pairs must satisfy
\[
 M5^k e^{-\pi b/(4\sigma^2)}
       +P e^{-\pi\mu(V)/\sigma^2}\ge 1/2-o(1).                 \tag{10}
\]
For \(k=o(D)\), this requires exponentially many tests or individual labels. Fixing the input, algorithmic coins and realized transcript before drawing the counting variable \(X\) justifies the statement for interval-dependent adaptive tests. It does not treat an implicitly described program selecting exponentially many different spaces as a single realized test.

This checks the stronger compatibility claim, not a general convex or quantum lower bound. A large-trace sum with a common physical word, nonlinear integer completion, implicit batch processing, and winner-only selection remain outside (10). The source high-minimum property and the Gaussian moment method are established priors; the refinement here is survival of the same centered label through the actual common-reading tests. [Primary statement and scope](CYCLIC_INTERVAL_WINDOW_COST.md#interval-dependent-common-readings-at-high-normalized-minimum) · [Earlier Gaussian certificate method](CONVEX_CERTIFICATE_COST.md)

## Two shortcuts that do not close the interval search

A positive definite Stieltjes path Gram need not have the discrete convexity required by standard proximity scaling. With even \(a\ge2\),
\[
                    q(x,y)=2(x-ay)^2+y^2
\]
has such a Gram. The values at \(0,(a,1)\) sum to one, while the values at the two componentwise rounded midpoints sum to \(a^2+1\). Positive diagonal rescaling can make the real matrix diagonally dominant but changes the integer grids. For quadratics with nonpositive cross terms, the relevant \(L^\natural\)-convex criterion includes diagonal dominance in the actual integer coordinates. [Moriguchi, Murota, Tamura and Tardella, Propositions 7.3–7.4](https://arxiv.org/pdf/1708.04579#page=24)

Nor is the scalar score unimodal. For even \(a\ge8\), \(Q=a^2+1\), \(\xi=a\), the numerator score at \(t=ja\), \(1\le j\le\lfloor a/4\rfloor\), is the squared length of \((ja,-j)\). Each adjacent label adds or subtracts \((1,a)\) without wrap. These two vectors are orthogonal, so both adjacent scores exceed it by exactly \(Q\). There are \(\Omega(\sqrt Q)\) strict local minima. This is an exact algebraic control, not an experiment or a hardness example: the Gaussian ideal in dimension two is principal and Gauss reduction solves it in polynomial bit time.

## Work and remaining question

Independent readers checked the path basis, endpoint elimination, convex-window formulation, literature scope and the transference calculation. No fresh inputs, numerical replays or quantum subroutines were run. The successful calculation is an actual algorithm for the best bound (5) on a supplied interval. The unsuccessful inferences were a universal small label alphabet, unimodality, and automatic applicability of discrete-convex scaling.

Separate-window certificates now have calibrated counterexamples in both label orders, and source cuts bypass those particular examples. Few common readings have a stronger actual-survivor bound; (10) also covers many reached low-rank necessary tests on high-minimum sources. No quasipolynomial guarantee has been established for the remaining full physical-energy coupling or implicit integer completion. The unrestricted exact-SVP target remains open, and the published manuscripts were not edited.

