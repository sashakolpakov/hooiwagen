# A true shortest profile can have exponentially many distinct allocation states

Alexander Kolpakov

This audits the binary allocation example accompanying the [covariance and ideal-twist analysis](COVARIANCE_MINIMUM_AND_IDEAL_TWISTS.md). It concerns the precise equality-merging operation in [WITTPIC_ALLOCATION](../../WITTPIC_ALLOCATION.md), not a lower bound for all algorithms.

## Input, normalization, and unique successful allocation

Let \(R=\mathbb Z[\zeta_{2n}]\), let \(p\equiv1\pmod{2n}\) be prime, and put
\[
t=\left\lfloor\frac{n}{8\log_2 p}\right\rfloor.
\]
Choose \(t\) distinct conjugate pairs \(P_i,\bar P_i\) over \(p\). For a binary mask \(b\in\{0,1\}^t\), define
\[
A_b=\prod_{i=1}^t P_i^{b_i}\bar P_i^{1-b_i},\qquad I_b=A_b^{-1}.
\]
Then \(NA_b=p^t\le2^{n/8}<2^{n/4}\). Every element of \(I_b\) has denominator ideal dividing \(A_b\). The [small-denominator theorem](../../SMALL_DENOMINATOR_SVP.md) therefore says that its entire coefficient ball through squared norm one consists of zero and the \(2n\) roots of unity. Its squared minimum is one, with a single root orbit, and the shortest Hermitian profile is \(h=1\).

This is a normalized rational metric. An integral input uses \(q=pq_0\), because
\[
pI_b\bar I_b=\frac{pR}{A_b\bar A_b}\subseteq R.
\]
Its raw shortest profile and squared minimum are both \(p\). Normalizing by the known factor \(p\) gives the preceding \(h=1\) description. The allocation ideal is unchanged in either convention:
\[
D=\frac{(h)}{\alpha I_b\bar I_b}
  =A_b\bar A_b=\prod_{i=1}^t P_i\bar P_i.
\]

All its \(2^t\) conjugate allocations are \(A_c\), \(c\in\{0,1\}^t\). A successful global factor for allocation \(c\) would generate \(A_cI_b=A_cA_b^{-1}\) and have absolute square one in the normalized metric. Its denominator ideal has norm \(p^{\operatorname{dist}(b,c)}\le p^t<2^{n/4}\). The denominator theorem makes this factor a root of unity. Its principal ideal is then \(R\), so \(A_c=A_b\), and \(c=b\). The successful allocation is unique; its generators are the \(2n\) roots, not a unique vector.

For a phase-changed chart \(I'=zI_b\) with metric multiplier \(\alpha'=\alpha/(z\bar z)\), the same allocation ideal \(D\) and the same unique successful allocation persist. Its successful factors become \(z\) times the roots. A literal coefficient presentation reveals \(A_b=I_b^{-1}\); this is not a hidden-mask lower bound.

## Every prefix survives polarized-class merging

Put \(C_j=[(P_j/\bar P_j,1)]\) in the polarized class group. At level \(i\), the merging algorithm stores the classes
\[
U_c=\prod_{j=1}^i (P_j/\bar P_j)^{c_j},\qquad c\in\{0,1\}^i.
\]
If two such classes agree, their quotient has a generator \(z\) with \(z\bar z=1\). The quotient has exponents \(c_j-c'_j\in\{-1,0,1\}\) at \(P_j\), with opposite exponents at its conjugate. Its denominator therefore contains exactly one prime per differing pair, not two, and has norm
\[
p^{\operatorname{dist}(c,c')}\le p^i\le p^t<2^{n/4}.
\]
Again \(z\) must be a root. Distinctness of the prime pairs then forces \(c=c'\). Consequently the exact reachable-prefix list in WITTPIC_ALLOCATION has **exactly \(2^i\) states at every level**. No equal-class merge occurs. This conclusion already holds when the supplied profile is certified to be an actual shortest profile of the input.

For polynomial-size split \(p\), the last list has size \(\exp(\Theta(n/\log n))\), which is superquasipolynomial. This is a lower bound on materializing that particular list. It does not exclude target-dependent pruning, symbolic processing, a different search rule, or direct use of the input ideal.

## A necessary first-minimum condition does not remove these states

For a genuine factor \(x\in I\) with profile \(h=\alpha x\bar x\), set \(B=(x)I^{-1}\). Multiplication by \(x\) is an isometry
\[
(B^{-1},q_h)\longrightarrow(I,q_\alpha),\qquad a\longmapsto xa.
\]
Therefore a necessary condition for an allocation \(B\) to represent a shortest word is that \(1\) be shortest in its own lattice \((B^{-1},q_h)\).

In the example above **every** allocation \(B=A_c\) passes this exact condition: each overideal \(A_c^{-1}\) has the same root shell and minimum one in the normalized metric. Thus even an exact certificate that each candidate twist has the proposed minimum does not select which twist is globally equivalent to the original input. The missing condition is the prescribed global polarized class, not a different local norm or individual minimum.

## Relation to existing positive algorithms

These inputs are already within the old low-energy solver. In the integral normalization their determinant scale in squared units is
\[
g=p^{1-2t/n},\qquad \mu/g=p^{2t/n}\le2^{1/4}.
\]
This is strictly within the existing [trace-bound exact-SVP range](../../TRACE_BOUND_EXACT_SVP.md), even with the coefficient chart hidden by a marked isometry. Their low-denominator structure also gives the supplied-coordinate solution directly.

The example consequently proves an operation-specific failure of class-list merging on true shortest profiles. It supplies neither a hard family for exact SVP nor a reason to enumerate those allocations in an effective solver.

## The same failure at a growing normalized minimum

The preceding example lies within the old trace range. There is also a version whose normalized minimum grows, while retaining an explicit lower-field origin.

Let \(m\) be dyadic and let \(U=A/\bar A\) be a fractional ideal of \(R_m\), with coefficient squared minimum
\[
E=\mu(U)=\Theta(m).
\]
Such polynomial-height ideals exist by the [ideal-class minimum theorem](../../IDEAL_CLASS_MINIMUM.md). Choose a shortest \(w\in U\), put \(B_w=(w)U^{-1}\subseteq R_m\), and extend to degree \(n=m^4\), with \(e=n/m\). The construction in this paragraph uses \(w\); the cited existence theorem does not supply a quasipolynomial algorithm to find it on arbitrary \(U\).

Choose a prime \(p\equiv1\pmod{2n}\) of polynomial size in \(n\), with \(p\nmid NB_w\). This exclusion is compatible with polynomial-size primes. Indeed,
\[
NB_w=|N_{K_m/\mathbb Q}w|\le E^{m/2},
\]
so at most \(O(m\log m)\) rational primes are excluded. One may obtain more than this many distinct polynomial-size split primes by using distinct auxiliary CRT residue classes and the least-prime bound, then test their gcds with \(NB_w\). This is the same prime-supply argument used in the [prescribed-norm output construction](../../PRESCRIBED_NORM_LIST_OUTPUT.md). Given \(U,w\), these ideal operations and the resulting descriptions have polynomial bit size. Finding the initial shortest \(w\) remains a separate task.

Set
\[
t=\left\lfloor\frac{n}{8mE^2\log_2p}\right\rfloor.
\]
Choose \(t\) distinct conjugate pairs above \(p\) in \(R_n\). Write \(A_b\) for the product selecting one prime from each pair according to a binary mask \(b\), and put
\[
I_b=UR_n\,A_b^{-1}.
\]

### The entire shortest shell is unchanged

Suppose \(x\in I_b\) and \(q_n(x)\le E\). Since \(U\bar U=R_m\) and \(\bar w\in\bar U\), one has
\[
x\bar w\in A_b^{-1}.
\]
At every base embedding, \(|\sigma(w)|^2\le mE\). Multiplication by \(\bar w\) on the extended coefficient space consequently has squared operator norm at most \(mE\), and
\[
q_n(x\bar w)\le mE^2.
\]
Its denominator ideal divides \(A_b\), with
\[
\log_2 NA_b=t\log_2p\le\frac{n}{8mE^2}.
\]
If \(x\bar w\) were nonintegral, the [sharp inverse-log denominator theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md) would give
\[
q_n(x\bar w)\log_2 H(x\bar w)\ge n/4,
\]
contradicting the upper bound \(n/8\). Therefore \(x\bar w\in R_n\).

The ideal \(U\bar w=\bar B_w\) is a unit ideal at every prime above \(p\). Thus at each added prime, integrality of \(x\bar w\) restores the valuation required for \(x\in UR_n\). At all other primes, membership in \(I_b\) already imposes that valuation. Hence \(x\in UR_n\).

Conversely \(UR_n\subseteq I_b\). Their complete closed balls through squared length \(E\) are therefore identical. The coefficient decomposition of \(UR_n\) is an orthogonal sum of \(e\) copies of \(U\), so its minimum remains \(E\), and each shortest word occupies exactly one lower-field coefficient block. This conclusion holds for every mask.

### Allocation uniqueness and prefix size

The profile \(h=w\bar w\) is an actual shortest profile for every \(I_b\). Its allocation ideal is
\[
D=(h)A_b\bar A_b.
\]
The support over \(p\) is disjoint from the base factor \((h)=B_w\bar B_wR_n\). Fixing the base allocation \(B_wR_n\), the \(2^t\) added-prime allocations are
\[
B_c=B_wR_n\,A_c,\qquad c\in\{0,1\}^t.
\]
If a global factor \(x\in I_b\) has \(x\bar x=h\), then \(q_n(x)=E\), so the preceding argument places it in \(UR_n\). Its base cofactor \((x)(UR_n)^{-1}\) is integral and has product with its conjugate equal to \((h)\); it has no support over \(p\). Consequently the added-prime part of its cofactor in \(I_b\) is exactly \(A_b\). There is one successful added-prime orientation, even if the base profile admits several allocations. In the displayed slice with base allocation fixed to \(B_wR_n\), only \(c=b\) succeeds.

Every binary prefix of the added-prime factors remains in a distinct polarized class. The ratio of two length-\(i\) prefixes has denominator norm
\[
p^{\operatorname{dist}(c,c')}\le p^i\le p^t
\le2^{n/(8mE^2)}<2^{n/4}.
\]
A norm-one generator would therefore be a root, forcing identical prefixes. The equality-merging list for these factors has exactly \(2^i\) states; including other base-allocation branches cannot reduce this lower bound.

The exact candidate-twist minimum test still removes none of them. Multiplication by \(w\) identifies
\[
(B_c^{-1},q_h)\simeq(I_c,q_0).
\]
Every \(I_c\) has minimum \(E=q_h(1)\), by the same denominator argument. Thus \(1\) is genuinely shortest in every candidate twist, although only the original orientation globally factors in the original input.

### Integral scale, size, and the available lower-field operation

The integral input metric may again be \(pq_0\), since
\[
pI_b\bar I_b=p(A_b\bar A_b)^{-1}\subseteq R_n.
\]
Its raw minimum and profile are \(pE\) and \(ph\); \(E,h\) denote their normalization by \(p\). Its squared determinant scale is \(g=p^{1-2t/n}\), so
\[
\mu/g=E\,p^{2t/n}=\Theta(m)=\Theta(n^{1/4}).
\]
For polynomial-size split \(p\) and \(E=\Theta(m)\), one has \(t=\Theta(m/\log n)\). The materialized allocation list has size \(\exp(\Theta(n^{1/4}/\log n))\), outside quasipolynomial time. The source ideal, shortest witness, extension, added ideals and compiled integral Gram admit polynomial written length. This is an existence and verification statement, not a claimed efficient supplier of \(U\)'s shortest witness.

In literal coefficient coordinates the lower-field origin can be acquired cheaply. For all sufficiently large \(m\), \(t<e=n/m\). No fiber of the \(e\) primes above a base prime can therefore be fully selected. Membership at an unselected prime in each fiber proves
\[
I_b\cap K_m=U,\qquad
\bigcap_{\sigma\in\operatorname{Gal}(K_n/K_m)}\sigma I_b=UR_n.
\]
These intersections are computable by integer linear algebra. Thus the example must not be presented as an obstruction to acquiring any minimum-bearing lower-field lattice: \(U\) is such a lattice in the supplied chart. Its generic exact SVP cost is still \(2^{O(m)}\) times polynomial bit overhead, not quasipolynomial in \(n=m^4\). An arbitrary unknown scalar phase does not preserve the literal intersection with \(K_m\).

The stronger construction isolates a failure of explicit polarized-class allocation even for a growing true minimum. It does not settle the cost of solving the acquired base lattice, selecting the original class collectively, or recognizing an equivalent lower-field origin in an arbitrary presentation.

## Realized families at one first profile

There is a quantitative distinction between counting locally possible allocations and moving among actual shortest words. Fix a nonzero physical vector and \(s\) written nonroot scalars \(u_j\) with \(u_j\bar u_j=1\). Suppose a fraction \(p>0\) of their fair Boolean products give lattice words and one feasible corner minimizes on its native line. Then
\[
 s\le p^{-2}\left(1+\frac{9\log^2 n}{\log^2(1.23)}\right).
\]
Rebase the cube at that corner \(x\), and put \(C=\{a:ax\in L\}^{-1}\). The Hermite bound on this line gives \(NC\le n^{n/2}\). Each switch has odd denominator ideal of norm at least \(1.23^n\), since its coefficient squared norm is one. For each moving conjugate prime pair take one place \(P\), put \(a_{Pj}=v_P(u_j)\) and \(e_P=v_P(C)+v_{\bar P}(C)\). Feasibility confines the valuation sum to an interval of length \(e_P\), and \(\sum e_P\log NP\le\log NC\). [Odd-denominator bound](../../DENOMINATOR_SHELL_REFINEMENT.md)

At most \(p^{-2}\) columns exceed some interval width. Indeed, in the maximum norm scaled by those widths (use width \(1/2\) at an unmoving coordinate of width zero), those columns have norm greater than the box diameter; Kleitman's vector Littlewood–Offord inequality applies after conditioning on the others. For the remaining columns \(G\), the probability of any translated interval of width \(e_P>0\) is at most \(6e_P/\|a_{P,G}\|_2\) when that row is nonzero. To see this, majorize the interval indicator by \((\sin(v/2)/(v/2))^2/0.97\), with \(v\) the centered sum divided by \(e_P\). Its triangular Fourier transform is supported on \([-1,1]\); the fair-bit characteristic function there is bounded by \(\exp(-t^2\|a_{P,G}\|_2^2/(8e_P^2))\). Sum the concentration inequalities with weights \(\log NP\) and use the triangle inequality in column space to get \(p\sqrt{|G|}\,n\log(1.23)\le6\log NC\). If every corner of a full progression of side lengths \(l_j+1\) is feasible, select the most negative endpoint separately at each place. Then \(\prod_j\operatorname{den}(u_j)^{l_j}\mid C\), giving only polynomially many labeled corners. [Leader–Radcliffe, Theorem A](https://www.math.unl.edu/~aradcliffe1/Papers/LittlewoodOfford.pdf)

On the canonical unitary input \(I\bar I=R\), a named realized first profile \(h=x\bar x\) allows a descent that can change the desired profile. For a nonzero class-neutral step on conjugate prime pairs, compute a generator \(u\) with \(u\bar u=1\). A principal unitary ideal has such a generator here because every totally positive unit in the real dyadic subfield is a square. Try its signed-root associates, requiring \(u\equiv1\bmod (1-\zeta)^{n/2-b}\), where \(b=v_{1-\zeta}(x)-v_{1-\zeta}(I)<n/2\) is determined by \(h\). If the actual allocation has a feasible neighbor in either direction of this step, all four profiles
\[
 h_\eta=h|1+\eta u|^2/2,\qquad \eta\in\{1,-1,i,-i\},
\]
are first profiles. At the dyadic place the congruence makes \((1+\eta u)x/(1+i)\) integral relative to \(I\); elsewhere the divisor is a unit. Opposite grades average to the first grade. Reversing the step permutes the profiles. At every embedding the product of their ratios to \(h\) is \(|1-u^4|^2/16\le1/4\), so one norm drops by at least \(2^{[K^+:\mathbb Q]/2}\). Starting at \(1\le N_{K^+}h\le n^{[K^+:\mathbb Q]}\) allows at most \(2\log_2 n\) such descents. Boundary allocations with neither neighbor still require separate testing. [Allocation arithmetic](../../ALLOCATION_BRANCH_WIDTH.md) · [Real unit signatures](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md#explicit-shapes)

Two other original tests retain these limits. On an integral unimodular unary input, expand the physical profile in \(1,\zeta^j+\zeta^{-j}\) with grade \(b\) and correlation digits \(u_j\). At a first of grade \(b\le g\le n\), the digits are primitive and \(|2u_j|\le b\) by testing \((1\pm\zeta^j)x\). Local norm compatibility tests every stratum \(0\le k<[K^+:\mathbb Q]\): with \(\pi=(1-\zeta)(1-\bar\zeta)\) the physical profile equals the known polarization unit times \(\pi^k\) modulo \(\pi^{k+2}\) in the real completion (degree one can be treated directly). The unit-image formula follows from \(N(a+b\zeta)=a^2+(\zeta+\bar\zeta)ab+b^2\) and successive correction by unit norms. For fixed \(b,k\), this is a prescribed power-basis parity prefix. At the last stratum also check the grade digit modulo four. In characteristic two let \(t=\zeta+\zeta^{-1}\) and \(C_j=\zeta^j+\zeta^{-j}\). For dyadic \(B\), \(C_B=t^B\) and \(C_{B+j}=t^BC_j+C_{B-j}\). Recursive low/high splits therefore combine disjoint pairs of parity digits; retain the least separable price for each parity and gcd with \(b\). The resulting tree flow gives the exact convex hull of these tests and the trace-square \(b^2+2\sum_{j>0}u_j^2\) in polynomial time for \(g\le n\). A surviving convex combination with at most \([K^+:\mathbb Q]+2\) named profiles still requires separate global realization. [Searching physical profile values](AFFINE_HERMITIAN_PROFILE_SEARCH.md)

For a tested scalar chart \(J=I/c\) over a standard lower field \(E\) of degree \(e\), let \(t=n/e\). Average the physical metric weight \(\alpha c\bar c\) over the embedding fibers to obtain a sum of orthogonal packet grades. The averaged and physical *mean* prices agree at a query with totally positive mean profile \(m\) satisfying \(m/(c\bar c)\in E\). Compute \(U=\sum_{\sigma\in\mathrm{Gal}(K/E)}\sigma J=(1-\zeta)^a B R\), \(0\le a<t\), by contraction and verification. A shortest lower word \(b_0\in U\cap E\) has averaged grade at most twice the packet minimum \(\nu=\mu(B)\), since \((1+i)B\subset U\cap E\). The \(N_s=2^s\binom ts\) signed sums of \(s\) different rotations of \(b_0\) occupy at most \(D_b=[b_0R:b_0R\cap J]\) residues. Their mean physical squared length is \(s q(cb_0)\). Summing squared distances from the barycenters yields a nonzero difference in \(J\) through \(2N_ssq(cb_0)/(N_s-D_b)\) if \(N_s>D_b\). For \(N_s\ge2D_b\) this is at most \(8s\nu\). Solve the original intersections on at most \(\min(t,8s)\) packets. At a named first with equal averaged and physical price this finds an original first; at a trial cap below every such intersection, the remaining words have averaged price above the cap. Fields and scalars can be tried by the ratio list and Hilbert 90 when \([U:J]^{2/n}\) is bounded: \(y=c/\sigma c\) has \(y\bar y=m/\sigma m\) and finite ideal distance at most \([U:J]^2\) from \(I/\sigma I\). For fixed normalized distance, \(s=O(\log n)\), \(es=O(\log^2 n)\), these original solves and the chart acquisition have quasipolynomial cost. [Pure packet minima](PURE_PACKET_MINIMA_FROM_THE_PROFILE_OF_A_CUBIC_HYPERPLANE.md) · [Polarized interval search](POLARIZED_IDEAL_INTERVALS_FROM_TRACE_PROFILES.md)
