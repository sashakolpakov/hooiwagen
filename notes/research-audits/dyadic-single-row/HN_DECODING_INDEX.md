# The index needed for determinant-radius decoding

Let \(R=\mathbb Z[\zeta_{2n}]\), where \(n\) is a power of two. The input is a positive rational Gram matrix \(G\) and an integral isometry \(J\) with \(J^n=-1\), defining a lattice \(L\) of ring rank \(r\) and Euclidean dimension \(D=nr\). Write \(S\) for the input bit length and \(\lambda=\lambda_1(L)\) for the shortest **length**. The algorithm below returns one exact shortest vector with probability at least \(2/3\). It accepts arbitrary marked inputs, including nonfree modules.

Write \(\nu_i\) for the increasing normalized covolumes of the semistable quotients of the canonical filtration of \(L\), and \(D_i=nr_i\) for their dimensions. For fixed \(r\) the expected running time is at most
\[
  2^{O_r((n\log(2n))^{8/9})}\operatorname{poly}(S)
  \prod_i\max\{1,\lambda/\nu_i\}^{D_i/2}.                         \tag{1}
\]
In rank one, with \(\kappa=\lambda^2/(\det G)^{1/n}\), the product is \(\kappa^{n/4}\). The radius at which to search, the relevant sublattice, and the coset containing the answer are all obtained from the input. The index estimate underlying (1) also gives a limit on the method at large \(\kappa\).

## An index theorem

Use length units throughout, so \(\operatorname{nd}(B)=\operatorname{covol}(B)^{1/\operatorname{rank}_{\mathbb Z} B}\). Write \(\operatorname{nd}_{\min}(B)\) for its minimum over all nonzero Euclidean sublattices. Let \(0=L_0\subset L_1\subset\cdots\subset L_s=L\) be the canonical filtration and \(Q_i=L_i/L_{i-1}\) with the orthogonal quotient metric. Thus \(\operatorname{nd}_{\min}(Q_i)=\operatorname{nd}(Q_i)=\nu_i\). Uniqueness of the filtration makes every term \(J\)-stable. Corollary 9.9 computes the saturated terms in integral coordinates with a checkable certificate. [Galactic, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L387)

**Proposition.** For \(u>0\), put \(P(u)=\prod_i\max(1,u/\nu_i)^{D_i}\). Every full-rank sublattice \(M'\subset L\) with \(\operatorname{nd}_{\min}(M')\ge u\) has \([L:M']\ge P(u)\). From the filtration one can construct an \(R\)-submodule \(M\subseteq L\) satisfying
\[
            \operatorname{nd}_{\min}(M)\ge u,\qquad
            P(u)\le [L:M]\le 2^rP(u).                            \tag{2}
\]

For the lower bound let \(L_j\) be the last prefix whose quotient slopes are strictly below \(u\). The finite group \(L_j/(L_j\cap M')\) injects into \(L/M'\). Its order is the covolume of \(L_j\cap M'\) divided by \(\prod_{i\le j}\nu_i^{D_i}\). The numerator is at least \(u^{\sum_{i\le j}D_i}\), giving the claim. An empty prefix gives the bound one. This proof allows \(M'\) to be an ordinary integral sublattice without any module structure.

For the construction, each \(Q_i\) is torsion-free over the Dedekind ring \(R\), hence projective. Choose an integral \(R\)-linear section \(s_i:Q_i\to L_i\) of the quotient. Put
\[
  \pi=1-\zeta_{2n},\qquad
  t_i=\max\{0,\lceil n\log_2(u/\nu_i)\rceil\},\qquad
  M=\bigoplus_i s_i(\pi^{t_i}Q_i).                               \tag{3}
\]
The direct sum is algebraic. Its real prefixes coincide with those of \(L\), so their orthogonal quotient metrics are precisely the original ones.

If \(Q\) is a semistable marked module, then \(\pi^tQ\) is semistable with normalized determinant \(2^{t/n}\operatorname{nd}(Q)\). Indeed, the first canonical term of \(\pi^tQ\) is \(J\)-stable. Pulling it back under \(\pi^t\) gives a sublattice of \(Q\) whose rational span is a \(K=\mathbb Q(\zeta_{2n})\)-space. On any such space of field dimension \(h\), the absolute rational determinant of \(\pi^t\) is \(2^{th}\), since \(N_{K/\mathbb Q}\pi=2\). Thus the first canonical term has normalized determinant at least \(2^{t/n}\operatorname{nd}(Q)\), exactly the normalized determinant of the whole module. This also explains why the argument applies to arbitrary invariant metrics.

For a sublattice \(B\subset M\), intersect \(B\) with the successive real prefixes. Its successive quotients project to sublattices of \(\pi^{t_i}Q_i\). The covolume of \(B\) is **at least** the product of the covolumes of these projected sublattices. In the determinant decomposition for \(B\), one projects off the preceding span of \(B\). Projecting also off the larger preceding span of \(L\) can only decrease the resulting volume. Each nonzero factor is at least \(u\) to its rank, proving the first part of (2). Finally,
\[
                      [L:M]=2^{\sum_i r_i t_i}.
\]
Rounding each positive exponent in (3) upward costs a factor of at most \(2^{r_i}\). This proves (2).

For example, take \(n=4\) and \(R\oplus R\) with the ordinary coefficient length in the first lane and four times that length in the second. At \(u=2\), (3) gives \(2R\oplus R\), of index \(16=P(2)\). Multiplying both lanes by two would give index \(256\).

## Computing the submodule and its shifts

Smith or Hermite normal form on consecutive saturated inclusions gives integral bases of the quotients, the integral quotient maps \(p_i\), and their actions \(J_i\). A section is an integer matrix \(X\) satisfying \(p_iX=1\) and \(J_{L_i}X=XJ_i\). This is an ordinary system of linear Diophantine equations. Projectivity proves consistency, and integer normal form gives a solution of polynomial bit length. Torsion-freeness here follows from saturation over \(\mathbb Z\), because every nonzero scalar in \(R\) divides a nonzero integer. Thus (3) can be computed without finding a free basis or a generator for an ideal class.

The input-size bound can also be seen directly for the filtration. A prefix of dimension \(d\) has covolume at most \(\operatorname{covol}(L)^{d/D}\), by monotonicity of the slopes. The smallest eigenvalue of the written \(G\) is at least \(2^{-\operatorname{poly}(S)}\). Consequently the ordinary integral Plücker coordinates of each prefix have polynomial bit length. These bound the entries of its column Hermite basis by the pivot minors and Cramer's rule. The quotient Gram matrices are obtained by rational orthogonal projection. Their determinants give \(\nu_i^{2D_i}\) exactly.

In the radius search below \(t_i=O(n\log(2D))\) for \(1<\gamma\le2\), and powers of \(I-J\) have polynomial bit length. Compute a basis matrix \(A\) for \(M\) in the basis of \(L\). The decoder receives \(A^tGA,A^{-1}JA\). Smith form indexes \(L/M\) by mixed-radix digits and returns a representative \(w\) from its index in time polynomial in the input and \(\log [L:M]\). In the new basis the target for the coset \(w+M\) is \(-A^{-1}w\). All representatives and targets have polynomial bit length, and their circuits can be evaluated from the index without storing a table of cosets.

## Searching for one shortest vector

At trial length \(a\), take \(u=\gamma a\) in (3), with rational \(\gamma>1\), and put \(H=[L:M]\). The Galactic list decoder at the target \(-A^{-1}w\) returns a genuine list covering radius at least \(\operatorname{nd}_{\min}(M)/\gamma\), or a recognizable failure. Its bounded-time success probability is at least \(1/2\) on each written input. On a successful call the list therefore contains every \(z\) with \(\|w+Az\|\le a\). Scan the list for a nonzero such vector and check its length in the original Gram matrix. The same call can instead apply any smaller cutoff. [Galactic, Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414) · [Definition 9.8, bounded runtime and recognized failure](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean#L136)

Prepare a uniform index in a power of two \(H'\) with \(H\le H'<2H\) (use \(H'=1\) for \(H=1\)). Invalid indices reject. Compute the representative, run the decoder coherently and flag an explicitly verified witness. A nonempty ball has flag probability at least \(1/(2H')\), and an empty ball has probability zero. Amplify the preparation itself, with its computation history retained so it can be reversed. Mixing an unamplified trial with a uniformly random number of Grover iterations up to \(C\sqrt H\) gives constant success for every nonempty ball. Indeed for initial probability \(p\le1/2\), writing \(\theta=\arcsin\sqrt p\), the average of \(\sin^2((2j+1)\theta)\) over \(m\) successive iterations differs from \(1/2\) by at most \(1/(2m\sin(2\theta))\). The unamplified trial handles \(p>1/2\). A measured candidate is always checked again. This avoids the need to precompute a deterministic answer on every coset. [Brassard, Høyer, Mosca and Tapp](https://arxiv.org/abs/quant-ph/0005055)

For explicit accounting, let \(T\) bound the work of a single decoder call over all padded targets. Its bounded computation can be purified by deferring measurements, controlled on the index and reversed with its work registers. Even simulation by a scan of the used storage has cost \(T^{O(1)}\operatorname{poly}(S)\) per call. No coherent random access to an array of \(H\) answers is assumed. If the gate model needs synthesis, an entire trial with \(O(\sqrt H)\) calls uses \(O(\log H+\log T+\log(S+2)+\log(1/\epsilon))\) bits of gate precision for total error at most \(\epsilon\), by the circuit hybrid bound. In particular \(\log H=O(D\log(2D))\) at the radii used below. The verifier uses exact classical arithmetic.

The value \(\lambda\) need not be supplied. Start with \(a_j=\nu_1 2^{j/n}\) for \(j=0,1,\ldots\). The first canonical term and Minkowski's cube bound give
\[
                   \nu_1\le\lambda\le\sqrt{D_1}\,\nu_1 .
\]
Stop after obtaining an actual witness. At the first \(j\) with \(a_j\ge\sqrt{D_1}\nu_1\), repeat there until one is found. All tests on radii and all ceilings in (3) use exact rational powers after raising to a common multiple of \(2D_i\) and \(2D_1\). There are \(O(n\log(2D))\) distinct trial levels.

The first feasible level \(j_*\) has \(a_{j_*}\le 2^{1/n}\lambda\). Increasing \(j\) by one raises each \(t_i\) by at most one, hence raises \(H\) by at most \(2^r\). Reduce the probability of missing a feasible ball at a level below \(2^{-r/2-2}\) by independent repetitions. The probability of running \(k\) levels beyond \(j_*\) then decays faster than \(2^{-kr/2}\). Thus the expected work, including a final procedure of cost proportional to \(\sqrt H\), is bounded by a polynomial factor times its cost at \(j_*\). This argument is needed for an input-sensitive **expected** time bound when previous feasible levels may be missed.

Keep the submodule at the accepted level. Clear a common denominator of \(G\) and binary-search the integer energy between zero and that of the verified witness. At each smaller energy use the same coset search and filter. There are polynomially many queries in the input bits. Amplification makes the total probability of any mistaken decision less than \(1/3\), including a final search returning a vector of the optimal energy. In a zero-error version, visit all \(H\) classes and repeat each recognized failure until a complete list is returned. It can stop at the first truly feasible level and reports the whole first shell. Its cost has \(H\) in place of \(\sqrt H\).

## The uniform bounds and their scope

For \(\gamma=1+\delta\), \(0<\delta\le1\), the published auxiliary rank \(k_*\) is \(O(r+1+\delta^{-1}\log(e/\delta))\). Its log running time, apart from a polynomial in the written bit length, is \(O(k_*^4\log^2(2n)+k_*^8)\). Combining (2) with the first feasible level bounds the index factor by \(2^{O(r)}\gamma^{D/2}\prod_i\max(1,\lambda/\nu_i)^{D_i/2}\) after taking its square root. At fixed \(r,\gamma\) the remaining work is \(n^{O_{r,\gamma}(\log n)}\operatorname{poly}(S)\). For (1), choose rational \(\delta\) within a constant factor of \(\min(1/2,n^{-1/9}(\log(2n))^{8/9})\). For example use \(\min(1/2,\lceil(n\lceil\log_2(2n)\rceil)^{8/9}\rceil/n)\), with integer-root rounding. Then \(k_*=O_r((n\log(2n))^{1/9})\) and both the log decoder cost and \(D\log\gamma\) are \(O_r((n\log(2n))^{8/9})\). [Uniform rank and step bounds](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean#L47)

Chen, Chung and Lai already searched scalar cosets using a BDD oracle. Aggarwal, Chen, Kumar and Shen's Theorem 6.1 obtains an \(\alpha^{-D/2+o(D)}\)-type quantum search cost for a shortest-length-relative BDD oracle over its stated parameter range, using spherical caps. Their general SVP algorithm includes the cost of BDD preprocessing. Here the per-coset procedure is the published determinant-radius list decoder for marked modules. The filtration and dyadic powers yield the nearly least index for that guarantee even when the successive slopes differ. The proposition bounds the index of a single certified decoding sublattice. It implies no lower bound on the time to search a structured collection of its labels, or on algorithms with other decoding guarantees. [Chen, Chung and Lai](https://arxiv.org/abs/1709.00378) · [Aggarwal, Chen, Kumar and Shen, Theorems 2.4 and 6.1](https://arxiv.org/html/2002.07955v6#S6)

The unary exponent also has a direct spherical interpretation. For a fixed word of length \(a\) and \(0<b<a\), a random center on the sphere of radius \(\sqrt{a^2-b^2}\) comes within \(b\) of the word on a cap of angle \(\arcsin(b/a)\). Its probability is at least \(cD^{-1/2}(b/a)^{D-1}\) for \(D\ge2\). This follows by integrating the spherical density proportional to \(\sin^{D-2}\theta\) and inserting a factor of \(\cos\theta\) to get a lower bound. With \(b=\nu_1/\gamma\), this gives the same leading unary exponent under amplitude amplification. Formula (2) additionally gives finite, rationally indexed shifts and covers unequal slopes.

At \(\kappa=2\) the unary bound is \(2^{n/4+o(n)}\operatorname{poly}(S)\) with no supplied Hermitian value. The earlier near-two subexponential result starts from a prescribed value \(x\bar x\) and exploits its known prime allocations. Near the determinant, the existing unary trace/line algorithm already gives a stronger quasipolynomial bound through \(\kappa=1.733615\). At the other end there are unary integral unimodular inputs with \(\kappa=\Theta(n)\); their required index in (2) is \(n^{n/2}e^{O(n)}\) for a global guaranteed radius reaching a shortest vector. One may run a general exact SVP algorithm alongside this search there. The unrestricted quasipolynomial objective remains open. [Prescribed-norm transition](../../NORM_COMPLETION_TRANSITION.md) · [Unary trace/line bound](../../HYBRID_TRACE_LINE_SVP.md) · [Canonical high-minimum inputs](../../IDEAL_CLASS_MINIMUM.md)

Even all ties together give little probability to a uniform coset label on these last inputs. At the exact cutoff \(\lambda\) there are at most \(3^D\) lattice points, by packing disjoint open balls of radius \(\lambda/2\) around them inside the ball of radius \(3\lambda/2\). At most \(3^D\) labels can therefore accept. Starting from uniform labels, the flag probability \(p\) is at most \(3^D/H\) even with a perfect per-label decoder. After \(j\) ordinary amplitude-amplification iterations it is at most \((2j+1)^2p\). On the cited unary inputs this particular procedure needs \(n^{n/4}e^{-O(n)}\) iterations for constant success. A structured preparation that places more mass on the relevant labels is a different algorithm.


## Joining two lists at a shared center

Let \(M_1+M_2=L\) be full-rank submodules, \(M=M_1\cap M_2\), and \(h_i=[L:M_i]\). At \(t\) retain \(x_i\in M_i\) with \(t-x_i\in K_i\) in a physical ellipsoid, and test their differences in the original metric. For fixed \(w\in L\), every representing pair \(w=x_1-x_2\) is a translate of one pair by the diagonal copy of \(M\). Integrating its translated indicators over a fundamental region gives the exact expected number of matching pairs for a Haar-uniform center on \(V/M\),
\[
 \mathbb E N_w(t)=\operatorname{vol}(K_1\cap(K_2-w))/\operatorname{covol}(M).
\]
If list \(i\) is filtered in metric \(A_i^{\mathsf T} A_i\) at radius \(\operatorname{nd}_{\min}(A_iM_i)/\gamma\), the physical volume of \(K_i\) is at most \(V_D\operatorname{covol}(M_i)/\gamma^D\), where \(V_D\) is the unit ball volume. Taking the whole lattice in the definition of \(\operatorname{nd}_{\min}\) cancels \(|\det A_i|\). Since \([M_i:M]=h_{3-i}\), the smaller volume and the \(3^D\) bound on kissing number give
\[
 \Pr[\text{a shortest difference}]\le 3^D V_D/(\gamma^D\max(h_1,h_2)).
\]
Already \(3^DV_D=\exp[-\tfrac12D\log D+O(D)]\). Both metrics may use the full input if chosen before the fresh center. A center density bounded by \(K\) relative to Haar costs a factor \(K\). This estimate concerns continuous centers and the specified windows.

For a discrete or continuous center law invariant under translation by \(L/M\), suppose each list has a uniform cardinality bound \(b_i\). Then \(\Pr[N_w(t)>0]\le\min(b_1/h_2,b_2/h_1)\). Average first over shifts \(z\in M_1/M\) of a given center. Each first-list point \(x\) translates along with the center, and exactly one shift puts \(x+z-w\) in \(M_2\), because \(M_1/M\to L/M_2\) is a bijection. Checking the second window can only reduce the count. Exchanging sides proves the other bound. This permits the center modulo \(L\) to depend on the full input.

In the original metric on both sides, a shortest difference requires \(r_1+r_2\ge\lambda\) for every center. In the unary case \(r_i\le\operatorname{nd}(L)h_i^{1/D}/\gamma\). At least one index must therefore reach \((\gamma\lambda/(2\operatorname{nd}(L)))^D\). Splitting the single-decoder index into two roughly equal multiplicative factors fails this condition when \(\lambda/\operatorname{nd}(L)\) grows. Different anisotropic metrics can permit overlap then. The volume estimate continues to price a uniform center. Choosing a particular center and compatible words jointly from the input remains open.

There is an input-computable way to avoid paying for an empty first list. Sample \(a\) uniformly from \(M_1/M\) by Smith form, choose \(e\in K_1\), and set \(t=a+e\). The first point \(a\) is known. For fixed \(w\) the candidate \(a-w\) belongs to \(M_2\) for exactly one of the \(h_2\) first labels. For any independent error law supported on \(K_1\), the probability of recovering \(w\) through this designated point is exactly \(\Pr[e+w\in K_2]/h_2\) with ideal complete lists. This statement applies to rational errors, even the deterministic choice zero. Uniform continuous errors give the intersection fraction \(\operatorname{vol}(K_1\cap(K_2-w))/\operatorname{vol}(K_1)\). Choosing the error after seeing the label still leaves the \(1/h_2\) necessary residue probability. Other first-list points need their own accounting. The continuous uniform-center volume penalty disappears for this procedure, while input-correlated selection of the winning residue remains the outstanding step.
