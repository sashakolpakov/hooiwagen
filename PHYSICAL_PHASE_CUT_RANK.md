# Contracting the half-ball Fourier masks on physical digits

At an integral trial cap \(1\le B\le\mu\), let \(X\) be the nonzero physical coefficient ball through \(B\) or one of its exact grades. Allow physical digit pins, including arbitrary prefixes. Let \(U\) be the coefficient ball through \(R=\lceil B/2\rceil\), \(N=|U|\), \(h_i=\omega^i\bmod p\), and \(\sigma(x)=\sum h_ix_i\bmod p\). Write \(P_t(x)=N^{-1}\sum_{u\in U}e_p(t\sigma(x)\sigma(u))\). Two independent slopes already give inverse-polynomial native mass in the normalized state. Three give rounding to exact counts with bounded error when the ball exceeds polynomial size. [Half-ball estimate](QUADRATIC_PHASE_ALLOCATION_TEST.md#three-ordinary-half-ball-responses-suffice)

## A tree on physical digits

For any written \(r\) slopes, expand the squared responses on \(x\) into \(2r\) light words \(u_j,v_j\). Put all \((2r+1)n\) physical digits in \(z\). Make a symmetric rational interaction matrix \(A\) by giving the edge \((x_i,u_{jl})\) the coefficient \(\operatorname{center}_p(t_jh_i h_l)/p\) and giving the edge \((x_i,v_{jl})\) its negative. Other entries are zero. Write \(Q(z)=\sum_{i<j}A_{ij}z_iz_j\) in any total order of all digits. Then
\[
 N^{-2r}\!\sum_{x\in X,\,u_j,v_j\in U} \exp(2\pi i Q(z))
       =\sum_{x\in X}\prod_j |P_{t_j}(x)|^2 .
\]
The left side sums \(x\) and the auxiliary copies on one set of leaves. Each integral word has \(\|x\|_1\le\|x\|^2\), and the centered coefficients have magnitude at most \(1/2\). Hence \(|Q(z)|\le rBR\), independent of \(p\). An integer shift of an edge coefficient preserves the exponential. For a different written lift use a certified bound \(L\ge\sup|Q|\), such as \(2rBR\max |A_{ij}|\) when the lift has the same bipartite edge support.

Choose \(D=O(1+L+\log(|X|+1)+\log(1/\epsilon))\). Taylor's formula on the real line bounds the error through degree \(D\) by \((2\pi L)^{D+1}/(D+1)!\). With sufficiently large absolute constants in \(D\) this is at most \(\epsilon/\max(1,|X|)\). The normalization \(N^{-2r}\) cancels the number of light tuples, so the final sum has absolute error at most \(\epsilon\). One may use \(N^2\) as a common upper bound on \(|X|\) for all pins. It remains to compute exact rational powers of \(Q\) through degree \(D\).

At a node \(S\) of a binary tree on digits, use the rational matrix \(A_{S,\bar S}\). Choose independent actual columns \(C_S\) spanning its columns, and put \(b_S=C_S^Tz_S\). In each tuple of partial energies of the main and light words store every sum of \(Q_S^a b_S^\nu\) with \(2a+|\nu|\le2D\). Here \(Q_S\) sums the internal edges. At leaves these are bounded one-digit sums. At a join \(S=P\sqcup T\), the restriction of every external column to a child belongs to that child's column space. Thus \(b_S\) is a known linear function of \(b_P,b_T\). The cross block satisfies \(A_{P,T}=C_P M C_T^T\) for a computable rational \(M\), because its columns and transposed rows belong to the respective column spaces. Consequently
\[
 Q_S=Q_P+Q_T+b_P^T M b_T.
\]
Assigning weights \(2,1\) to \(Q_P,b_P\), and similarly to the other child, preserves weighted degree under both substitutions. Expand the resulting polynomial and use products of stored child moments on compatible grades. At the root this gives the moments of \(Q\) with the original restrictions. Pins only change the corresponding leaf summation. They leave the internal bases and tree valid.

Let \(k=\max_{S}\operatorname{rank}_{\mathbb Q}A_{S,\bar S}\). The polynomial expansions have at most \((2D+1)^{O(k+1)}\) monomials, using ordinary dense multivariate multiplication in at most \(2k+2\) variables. The grade join costs \((B+1)^{O(r+1)}\). The total bit cost is
\[
 (2D+2)^{O(k+1)}(B+1)^{O(r+1)}\operatorname{poly}(n,r,\log p,D,\text{written lift bit size}).
\]
For the original centered lifts all raw moments have denominators dividing \(p^{2D}\). Word counts and degree-\(2D\) physical powers bound their numerator bit lengths by a polynomial in the indicated data. Cramer's rule supplies common denominators from the local basis minors for the joining substitutions. Taking their powers through degree \(2D\) still costs polynomially many bits. Certified rational approximations to the Taylor coefficients use polynomial working precision including the bit sizes of the exact moment terms.

## Choosing the tree

For symmetric \(A\), \(\rho(S)=\operatorname{rank} A_{S,\bar S}\) is an integer-valued symmetric submodular function of the physical sites. Indeed in the linear matroid represented by \([I\mid A]\), take both corresponding columns for every site in \(S\). The resulting rank is \(|S|+\rho(S)\). Subtracting \(|S|\) from this submodular rank function proves the claim. Singletons have rank at most one, and \(\rho(\varnothing)=0\). Rational elimination is an exact value oracle. The Oum–Seymour algorithm either certifies that no branch decomposition of width \(k\) exists or finds one of width at most \(3k+1\) in polynomially many rank-oracle calls. Root an edge of its tree to obtain the binary joins above. [Oum and Seymour, Approximating clique-width and branch-width](https://web.math.princeton.edu/~pds/papers/rankwidth/paper.pdf)

Korhonen and Oum give the exact alternative for a normalized symmetric integer submodular value oracle. Their algorithm finds a width-\(k\) decomposition or detects \(\mathrm{bw}>k\) in \(2^{O(k^2)}\gamma v^6\log v\) time for \(v\) leaves and rank-oracle cost \(\gamma\). This is quasipolynomial even when \(k\) is polylogarithmic. [Korhonen and Oum, Branch-width of connectivity functions is fixed-parameter tractable](https://arxiv.org/abs/2601.04756)

Thus a written lift with polynomial cap and phase bound and with polylogarithmic optimum cut rank gives a quasipolynomial contraction, including every physical prefix. The proof also permits quasipolynomial cap and phase bound at these ranks. The optimization works separately on a written menu of slopes and lifts. A rule that rejects slopes according to their ranks must account for its induced slope distribution when using the half-ball estimate. No all-prime upper bound on the physical cut rank of a suitable bank is established here.

## Independent lifts on the sibling blocks

A rooted balanced tree permits a separate integral change of lift at each sibling join. Give each unordered pair of leaves its coefficient at their lowest common ancestor. Suppose every sibling cross matrix can be lifted with rational rank at most \(s\), and the entry magnitudes are bounded by \(M\). The entries assigned at different joins are disjoint. At a cut of depth \(h\), the exterior is the disjoint union of the other sibling at each ancestor. The cross matrix to each of those siblings is a restriction of that ancestor's lifted block. Horizontal concatenation therefore gives cut rank at most \(hs\). A depth-\(O(\log n)\) tree with such independently chosen lifts has a quasipolynomial price for \(s,\log(M+2)\) polylogarithmic, constant \(r\), and polynomial \(B\). Zero entries outside the original bipartite support may be kept zero, or the phase magnitude may be bounded by \(M(\sum|z_i|)^2\) if the lifts introduce integer terms there. These are sufficient tests on written lifts. Arbitrary large rank-one unwrapped lifts require their actual magnitude in the Taylor degree.

## A necessary condition when a conductor block is kept intact

Suppose that on opposite sides of a proposed cut there are a full lane of \(d\) main coordinates \(I=\{i_0+\ell n/d:0\le\ell<d\}\) (allow signed negacyclic indices) and a set \(J\) of sites in a single light word with nonzero slope. Let \(U_J\) be all integer words supported on \(J\) of energy at most \(R\). For **every** written lift with entries bounded by \(M\),
\[
 \frac{|U_J|}{2n+1}\ \le\
 \left(1+2MR\sqrt d\,p^{1/d}\right)^{\operatorname{rank}_{\mathbb Q}A_{I,J}} .
\]
To see this, every \(A_{I,J}u\) lies in the projected dual lattice
\[
 \Lambda_I=\mathbb Z^d+\mathbb Z(1,\kappa,\ldots,\kappa^{d-1})/p,
 \qquad \kappa=\omega^{n/d}\pmod p ,
\]
up to the coordinate signs. All vectors have norm at most \(MR\sqrt d\). Distinct syndromes give distinct vectors because the first coordinate modulo \(\mathbb Z\) retains a nonzero multiple of the syndrome. The half-ball bound gives at least \(|U_J|/(2n+1)\) distinct syndromes. For any nonzero \(v\in\Lambda_I\), its \(d\) negacyclic rotations are linearly independent over \(\mathbb Q\) since \(X^d+1\) is irreducible. All belong to \(\Lambda_I\), whose determinant is \(1/p\). Hadamard's inequality gives \(\|v\|^d\ge 1/p\), including for \(d=1\). Balls of radius \(p^{-1/d}/2\) about distinct vectors are disjoint in their common real span. Comparing volumes proves the bound.

For example, if \(B=\Theta(n)\), \(p=2^{\Theta(n)}\), \(d\ge n/\operatorname{polylog} n\) and the opposite light sites contain a positive fraction of \(n\), their ternary words of fixed sufficiently small positive weight fraction already give \(\log |U_J|=\Omega(n)\). Consequently the cut rank exceeds every fixed power of \(\log n\) for quasipolynomial \(M\). The same conclusion holds for \(|J|\ge n/\operatorname{polylog} n\), using words on that many sites and the corresponding weaker numerator. In particular a procedure that completes one whole pure main conductor lane before coupling it to the auxiliary letters cannot invoke a small physical cut rank on that edge. The inequality tests a specific arrangement of leaves. A tree interleaving those letters can avoid the edge. A separate typical-prime argument bounds every ordering of the unrestricted physical carrier. [Dense physical width](DENSE_PHYSICAL_PHASE_WIDTH.md)

## Exact dyadic interactions alongside the quadratic moments

A split \(A\equiv H+K/2^s\bmod\mathbb Z\) entry by entry lets the two parts use different representations. Take symmetric \(K\) over \(\mathbb Z/2^s\) with zero diagonal and a symmetric rational lift \(H\) with bounded real phase on the source. Only the \(H\)-phase needs Taylor approximation. Also carry the finite label \(K_{\bar S,S}z_S\bmod 2^s\), compressing its image by Smith form. Weight each partial moment with the unit complex phase from the \(K\)-edges internal to the node. Across a join \(P,T\), the missing phase \(e_{2^s}(z_P^T K_{P,T}z_T)\) depends only on the two finite labels. Any Smith representatives of their preimages give the same phase. Each parent label is the sum of the restricted child labels. Enumerating label pairs costs at most \(2^{2g}\) per join if every edge has \(\log_2|\operatorname{im}K_{\bar S,S}|\le g\). Labels and representatives use polynomial bit operations besides enumeration. Complex arithmetic can use rational enclosures. Partial-word counts and powers of the coefficient bounds give a bound on the absolute size of every true partial moment. The join expansions have rational coefficients of polynomial bit height by the minor bounds above. Bounding the number of terms times the maximum coefficient times one plus the maximum child moment bounds the logarithmic precision loss per join up to a polynomial factor, using the product error inequality. Over the tree one can sum these losses over all nodes. This permits polynomial guard bits without arithmetic in the degree-\(2^{s-1}\) cyclotomic field.

A single integer connectivity function for choosing the tree is
\[
 f(S)=\operatorname{rank}_{\mathbb Q}H_{S,\bar S}+\log_2|\operatorname{im}K_{\bar S,S}|.
\]
Indeed the subgroup generated by the corresponding pairs of columns from \([I\mid K]\) has order \(2^{s|S|}|\operatorname{im}K_{\bar S,S}|\). The log order of a subgroup generated by a set of columns is submodular by the product and intersection formula for finite abelian groups. Transposition preserves the order of a matrix image modulo \(2^s\) by Smith form, proving symmetry. The exact Korhonen–Oum algorithm therefore applies also to this combined width. This admits a large-modulus finite term with affordable interface images even when the real cut ranks of its centered entries are large. The split \(H,K\) and the price of obtaining it must still be supplied by the input construction.

## Acquiring a bounded rank-one lift on an entire sibling rectangle

Suppose all residues on a nonempty rectangle have form \(h_i c_j\bmod p\), with each factor nonzero. Given a cap \(M\), decide whether there are integers \(W_{ij}\equiv h_i c_j\bmod p\) with \(|W_{ij}|\le pM\) forming a rank-one matrix over \(\mathbb Q\). The input need not supply a row multiplier or list of possible divisors. Individual valid entries belong to a list of at most \(H=\lceil 2M+2\rceil\) consecutive lifts spaced by \(p\). Empty lists rule out the rectangle.

Fix a pivot row and column, numbered zero. Try each value \(d\) in the pivot list. It is a \(p\)-unit. Every rank-one integral matrix factors \(W=ab^T\) with integral vectors, by primitive reduction of its column direction. Consequently \(a_0 b_0=d\).

* For \(|a_0|\le H\), try all nonzero signed choices dividing \(d\). For each, \(b_0=d/a_0\), and the rank-one residues determine \(a_i\) and \(b_j\) uniquely modulo \(p\) through the pivot column and row. Use the least-absolute representatives of all factors and verify their outer product. Coordinatewise reduction cannot increase an absolute product of a feasible factorization. The new pivot may differ from \(d\), which is harmless because every entry is checked against the original list.
* For \(|a_0|>H\), form \(|d|\) and all \(\gcd(|d|,w)\) for every candidate pivot-row entry \(w\) across all columns. Refine this list to a pairwise coprime basis: whenever two distinct remaining elements \(a,b>1\) have \(g=\gcd(a,b)>1\), replace them by \(g,a/g,b/g\), dropping ones and duplicates. Every original integer remains a product of basis elements throughout. The sum of logarithms of the distinct entries drops by at least \(\log 2\) each time, giving a polynomial bit cost. At termination gcds of any collection of the original integers are products of basis elements, since their exponent minima in a pairwise coprime basis give the gcd.
* In a feasible factorization the true \(g_*=\gcd(|d|,W_{00},W_{01},\ldots)\) is such a product, and \(g_*\ge |a_0|>H\). Multiply factors of \(g_*\) until the product first exceeds \(H\). The preceding product \(s_0\) is a positive integer at most \(H\), so the resulting \(g=s_0b\) consists of this integer and one additional basis element \(b\). Try \(1\le s_0\le H\) against every final basis element \(b\), requiring \(g>H\) and \(g\mid |d|\). All final basis elements divide \(|d|\) and are pairwise coprime, so there are at most \(H\log_2 |d|\) trials. For the true choice, \(g\mid W_{0j}\) for every \(j\). Since \(p\) is invertible modulo \(g\) and the lift indices form an interval of length less than \(g\), every pivot row value is now unique or absent. Require the pivot to equal \(d\). For each other row independently try the allowed first entry \(w\). Accept any \(w\) such that \(w W_{0j}/d\) is integral and satisfies the cap for all \(j\). Its residue is automatically correct by cancellation modulo \(p\). These tests construct a valid matrix whenever the guessed subproduct came from a feasible solution.

Thus a rectangle can be solved deterministically in \(\operatorname{poly}(n,H,\log p)\) bit operations. This is quasipolynomial for quasipolynomial \(H\) in input length. Only gcds of the written candidates are used, even when \(|d|\) has too many divisors to list.

At a written tree join, break the cross block into its main-to-light rectangles for each signed copy in either direction. There are at most \(4r\) rectangles. The algorithm can acquire every bounded rank-one lift of the required kind in the sense of finding one if it exists for each rectangle. They occupy disjoint entries. On a balanced tree of depth \(O(\log((2r+1)n))\), successful tests therefore construct a bounded global lift of cut rank \(O(r\log((2r+1)n))\). A supplied slope bank and any written menu of such trees can be tried using only the input data. Success density of suitable slopes and existence of a covered hierarchy remain separate conditions.

## A window from one low-rank rectangle

This step can still apply when a different edge has exceeded its width budget. Take any nonempty main set \(I\) opposite a set \(J\) of auxiliary digits from one copy with nonzero slope. For an exact bounded lift \(A_{I,J}\) let \(k\) be its rational rank, \(M\) its largest absolute entry, \(P_0=MR\sqrt{|I|}\), and \(S_0=|U_J|/(2n+1)\). This argument allows arbitrary \(I\), without any field-coordinate closure.

The rational column lattice \(\mathcal L=A_{I,J}\mathbb Z^J\) is discrete of rank \(k\). It contains at least \(S_0\) distinct points in radius \(P_0\), by distinctness of different syndromes on the light \(J\)-ball. If \(S_0>1\), disjoint balls of radius \(\lambda_1(\mathcal L)/2\) give
\[
 \lambda_1(\mathcal L)\le \frac{2P_0}{S_0^{1/k}-1}.
\]
Computing a basis by HNF and applying ordinary LLL therefore constructs a nonzero column-lattice vector \(v\) with squared coefficient norm bounded by the square of \(2^{(k-1)/2}\,2P_0/(S_0^{1/k}-1)\). The test can use its actual norm, and it does not require listing the \(S_0\) points.

Every \(v\) has \(v\equiv \lambda h_I/p\bmod\mathbb Z^I\). The value \(\lambda\in\mathbb F_p\) is computable from any coordinate. If \(\|v\|<1/(2\sqrt B)\), it is a \(p\)-unit because an integral nonzero vector has norm at least one. Every native \(x\) through \(B\) now satisfies
\[
 \frac{\operatorname{center}_p(\lambda\,\sigma_{I^c}(x))}{p}
        =-\langle v,x_I\rangle,\qquad
 \left|\frac{\operatorname{center}_p(\lambda\,\sigma_{I^c}(x))}{p}\right|
        \le\sqrt B\,\|v\|.
\]
The congruence holds by native membership and the size test makes the centered lift unique. This selects a narrow complementary interval and also prices the exact unwrapped value from the \(I\)-digits of any proposed path. The interval is valid simultaneously for the full native ball. With linear-size \(J\) at \(B=\Theta(n)\), \(\log S_0=\Omega(n)\), so the obtained relative width is at most \(\sqrt B\,P_0\exp(-\Omega(n/k)+O(k))\). The interval can still contain exponentially many prime residues. A total bound on their subsequent joint search needs separate evidence.

### All low-rank coordinates at once

The \(k\) directions together select a considerably smaller set of complementary labels. Take an LLL basis \(b_i\) of \(\mathcal L\), with Gram–Schmidt lengths \(d_i\) and associated prime multipliers \(\lambda_i\). Slicing the ball from the last Gram–Schmidt coordinate backward gives \(S_0\le\prod_i(1+2P_0/d_i)\). The LLL conditions imply \(\|b_i\|\le2^{k/2}d_i\). Set \(m_i=\lfloor1/(6k\sqrt B\|b_i\|)\rfloor\). Then
\[
 V_0=\prod_i(1+m_i)\ \ge\
 \frac{S_0}{(1+12\,2^{k/2} kP_0\sqrt B)^k}.
\]
Every sum \(\sum_i c_i b_i\) with \(0\le c_i\le m_i\) has norm at most \(1/(6\sqrt B)\). Differences of two distinct such sums are nonzero and shorter than one, hence nonintegral. Their corresponding prime multipliers \(\sum_i c_i\lambda_i\) therefore form a set of exactly \(V_0\) distinct residues. Select as admissible complementary labels the \(s\in\mathbb F_p\) satisfying
\[
 \|\lambda_i s/p\|_{\mathbb R/\mathbb Z}\le\sqrt B\|b_i\|\qquad(m_i>0).
\]
This includes every native complementary label by the preceding argument. For any accepted \(s\), the character at \(s\) of every one of the \(V_0\) residues has real part at least \(1/2\), by the triangle inequality for circle distance. Parseval on \(\mathbb F_p\) gives at most \(4p/V_0\) accepted residues. No progression is expanded. Use a single integer \(0\le s<p\) and at most \(k\) integer wrap variables in linear inequalities, with exact integer cutoffs from the squared rational norms. Binary interval splitting with fixed-dimensional integer feasibility enumerates the accepted residues with \(2^{\operatorname{poly}(k)}\operatorname{poly}(\text{bits})\) delay.

There is also an exact construction listing physical affine slices. Let \(W=\operatorname{span}_{\mathbb R}\mathcal L\) and \(K=W\cap\mathbb Z^I\). This is a primitive lattice in \(W\). All projections of physical words in \(I\) lie in \(K^*=\pi_W\mathbb Z^I\): an integral functional on \(K\) extends to the ambient integer lattice since \(K\) is primitive. Compute \(K\) and \(K^*\) from a rational basis of \(W\). The residue multiplier on \(\mathcal L\) maps onto \(\mathbb F_p\), and its kernel is \(\mathcal L\cap\mathbb Z^I\). Hence \(\det K\le p\det\mathcal L\). The lattice \(\mathcal L\) contains \(k\) independent columns of norm at most \(M\sqrt{|I|}\). Rounding coordinates in that subbasis gives covering radius at most \(kM\sqrt{|I|}/2\). The Voronoi cells around its \(S_0\) or more stored image points are disjoint in volume and fit in the ball of radius \((R+k/2)M\sqrt{|I|}\). This bounds \(\det\mathcal L\) from above. Similarly \(K^*\) has covering radius at most \(\sqrt{|I|}/2\) by rounding in \(\mathbb Z^I\) and projecting. Writing \(\mathcal V_k(s)\) for the real \(k\)-dimensional ball volume of radius \(s\), the number of eligible projections is bounded by
\[
 |K^*\cap \mathcal B_W(\sqrt B)|\le
 \frac p{S_0}\,
 \mathcal V_k\big((R+k/2)M\sqrt{|I|}\big)\,
 \mathcal V_k\big(\sqrt B+\sqrt{|I|}/2\big).
\]
This lists an explicit superset of all actual physical projections, before choosing any raw label. The ball may contain projected vectors whose shortest integral lift exceeds \(B\). Each \(w\) determines \(\sigma_I(x)\) for every actual lift \(\pi_Wx=w\), using \(p\langle v_0,w\rangle/\lambda_0\bmod p\) for any original nonzero-slope column \(v_0\) and its multiplier \(\lambda_0\). For enumeration use basis coefficients of \(K^*\), rational quadratic ball constraints and binary interval pins, bisecting the coefficient boxes and testing feasibility before entering a branch. The basis, inverse bounds and initial finite boxes have polynomial bit size by exact rational linear algebra. Fixed-dimensional convex quadratic integer feasibility gives \(2^{\operatorname{poly}(k)}\operatorname{poly}(\text{bits})\) delay. Thus at \(S_0\ge p/\mathrm{QP}\) and quasipolynomial parameters with polylogarithmic \(k\), all projected slices and all corresponding native targets have quasipolynomial total price, even when the rest of the tree has large cut rank. [Fixed-dimensional quasiconvex integer optimization](https://arxiv.org/abs/1006.4661)

A direct uncertainty bound holds for arbitrary key sets \(T_I,T_J\) actually attained at the two caps \(B,R\). Select one representative per key for the proof only. The matrix of characters \(e_p(t s s')\) on \(T_I\times T_J\) is a submatrix of the prime Fourier matrix. Its squared Frobenius norm is \(|T_I||T_J|\) and its operator norm is at most \(\sqrt p\). On the representatives its entries are exponentials of a scalar product of \(k\)-dimensional lifts with phase magnitude at most \(2\pi MBR\). Taylor degree \(d=O(1+MBR)\) gives uniform error \(1/2\) and matrix rank at most \(\binom{k+d}{k}\) by the multinomial theorem. The least squared error at that rank is the sum of the omitted squared singular values. Therefore \(|T_I||T_J|\le(4p/3)\binom{k+d}{k}\). The preceding lattice construction finds the projected windows themselves.

### Filling the dual projection with several independent auxiliary copies

For one fixed prospective cut take sets \(J_j\) on the auxiliary copies for independent uniform slopes \(t_j\), all opposite the chosen main sites \(I\). Use one copy of either sign per slope. Let \(N_j\) be the number of light words supported on \(J_j\). Consider the sum of their signed syndromes weighted by the slopes. Two independent tuples with the same original syndrome in every coordinate have probability at most \(\prod_j(2n+1)/N_j\). Conditional on tuples with some discrepancy, random slopes make equality of the two sums have probability exactly \(1/p\). Thus the expected collision probability of the resulting sum distribution is at most \(p^{-1}+\prod_j(2n+1)/N_j\). If \(\prod_j N_j/(2n+1)^r\ge p\), Markov gives collision probability at most \(8/p\) with probability at least \(3/4\). Every distribution with that collision probability has support of size at least \(p/8\).

Use the joined rectangle of columns from the \(J_j\), with the actual signed slopes. Every different sum from this support gives a distinct column-lattice vector of norm at most \(rRM\sqrt{|I|}\). Therefore one can replace \(S_0\) by \(p/8\) and \(R\) by \(rR\) in the volume proof on this event. At least one slope is nonzero whenever the support exceeds one. The algorithm computes the primitive projection lattice and its determinant directly, so the projection cap to attempt can be checked on the selected bank before enumeration. This gives quasipolynomially many affine slices whenever this joint rectangle has bounded height and polylogarithmic rank on the favorable bank.

The support probability is for fixed subsets \(I,J_j\); an adaptively selected cut requires its own argument or the measured determinant. Moreover the explicit list bound forces the number of different main-side labels itself to be quasipolynomial when it applies. On an unrestricted dense main half, even its light ball already contradicts this combination. The conclusion is relevant on restricted physical domains or smaller live blocks and does not supply such a restriction.
