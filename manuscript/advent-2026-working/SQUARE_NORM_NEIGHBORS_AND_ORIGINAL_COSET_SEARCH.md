# Square-norm neighbors and exact original-coset search

**Alexander Kolpakov — Advent 2026**

**Working manuscript companion — 10 December 2026.**

The preceding chapter constructs integral neighbors and computes their ordinary orthogonal factors. This chapter explains how to use a neighbor without losing the original lattice problem. The essential point is to process both finite quotients: the original lattice modulo its intersection with the neighbor, and the neighbor modulo that same intersection. A shortest vector of the neighbor need not be an original vector, and an original shortest vector need not belong to the neighbor. Neither difficulty requires a minimum-retention assumption when both quotients are affordable.

We then construct a polynomial-size family of unimodular neighbors from the input. Every neighbor has an explicit unit direction. The exact algorithm has quasipolynomial cost when at least one acquired neighbor has only polylogarithmic-dimensional orthogonal factors. This is a measured sufficient condition, not a theorem that all inputs satisfy it.

## 1. Two lattices in the same rational metric space

Let \(L\) and \(E\) be full lattices in the same positive definite rational inner-product space. Write \(q(x)=b(x,x)\), and put

\[
 C=L\cap E,\qquad a=[L:C],\qquad b_0=[E:C].
 \tag{1}
\]

The subscript in \(b_0\) distinguishes the index from the inner product. Rational HNF computes the actual intersection and both finite quotient groups. All norms below use the original inner product. Suppose a verified orthogonal direct sum is supplied:

\[
 E=E_1\perp\cdots\perp E_m,
 \qquad R=\max_i\operatorname{rank}E_i.
 \tag{2}
\]

The factors need not be indecomposable. Let \(A=E/C\), and let \(\rho:E\to A\) be the quotient map. For each factor define

\[
 K_i=E_i\cap C,\qquad A_i=\rho(E_i).
\]

The lattice \(K_i\) has full rank in \(E_i\), with index \(|A_i|\le b_0\). Compute a representative \(z_i(\alpha)\in E_i\) for each \(\alpha\in A_i\). Also choose representatives \(\ell_1,\ldots,\ell_a\) of \(L/C\), taking one representative to be zero.

**Theorem 1 (exact search through a commensurable orthogonal lattice).** Given the data above, exact closest-vector search in \(L\), for any rational target \(t\), and exact shortest-nonzero-vector search in \(L\), have deterministic cost

\[
 \operatorname{poly}(a,b_0,m,\beta,\operatorname{bits}(t))\,2^{O(R)}.
 \tag{3}
\]

Here \(\beta\) includes the written bases, Gram and coordinate maps; the exponent on their bit length is absolute. There is no assumption that a shortest vector of \(L\) lies in \(E\).

**Proof.** Fix an outer representative \(\ell_j\), and project \(t-\ell_j\) orthogonally onto each factor, obtaining \(t_i\). For every attained residue \(\alpha\in A_i\), compute

\[
 d_i(j,\alpha;t)
   =\min_{k\in K_i}q\bigl(t_i-z_i(\alpha)-k\bigr).
 \tag{4}
\]

This is one ordinary exact CVP in rank at most \(R\). Store an actual minimizing vector \(u_i=z_i(\alpha)+k\), not only its distance.

Orthogonality gives the exact identity

\[
 \operatorname{dist}(t,L)^2
   =\min_{1\le j\le a}\ 
      \min_{\alpha_1+\cdots+\alpha_m=0\text{ in }A}
          \sum_{i=1}^m d_i(j,\alpha_i;t).
 \tag{5}
\]

Indeed the zero residue condition says precisely that \(\sum_i u_i\in C\), so \(\ell_j+\sum_i u_i\) belongs to the original lattice. Conversely every original vector lies in exactly one outer coset and has a unique orthogonal component decomposition in that coset. A dynamic program over the accumulated element of \(A\) computes the inner minimum. It has \(b_0\) states and at most \(m b_0^2\) transitions for each \(j\). Predecessor pointers recover an actual closest vector of \(L\).

For SVP set \(t=0\). A nonzero outer coset cannot produce the zero vector. In the zero outer coset, add a Boolean state recording whether a nonzero component was selected. For a nonzero residue every component representative is nonzero. At residue zero retain two alternatives: the zero vector and a shortest nonzero vector of \(K_i\). The latter requires one SVP call. Orthogonality makes the total vector nonzero exactly when at least one component is nonzero. Selecting the terminal state with zero total residue and a nonzero component therefore gives exact SVP.

There are at most \(a m b_0\) CVP calls, at most \(m\) additional SVP calls, and \(O(a m b_0^2)\) transitions. Exact rank-\(r\) SVP and CVP take \(2^{O(r)}\) times a polynomial in the basis and target bit lengths. This proves (3). In particular a large numerical target distance does not cause a numerical scan. \(\square\)

This theorem is finite-group dynamic programming on actual lattice cosets. It neither prepares a normalized shell state nor assumes knowledge of a shell. Only one least-cost representative per component residue is needed; exponentially many tied words need not be listed.

## 2. A primitive square-norm direction

Now assume \(L\) is integral unimodular of rank \(N\). Suppose \(u\in L\) is primitive and

\[
 q(u)=s^2,\qquad s\in\mathbb Z_{>0}.
\]

Unimodularity and primitivity imply that \(b(u,L)=\mathbb Z\). Choose \(v\in L\) with \(b(u,v)=1\), and set

\[
 B=L\cap u^\perp,\quad z=v-u/s^2,\quad
 M=B+\mathbb Z(sz),\quad E=\mathbb Z(u/s)\perp M.
 \tag{6}
\]

**Proposition 2.** The lattice \(E\) is integral unimodular, and

\[
 T=L\cap E=B+\mathbb Z(sv),\qquad
 [L:T]=[E:T]=s.
 \tag{7}
\]

Both quotients are cyclic; \(v\) generates \(L/T\), and \(u/s\) generates \(E/T\).

**Proof.** The vector \(z\) is in the metric dual \(B^\#\). Its class modulo \(B\) has order exactly \(s^2\): if \(nz\in B\), then \((n/s^2)u\in L\), so primitivity forces \(s^2\mid n\). Since \([L:\mathbb Zu+B]=s^2\), taking Gram determinants gives \(\det\operatorname{Gram}(B)=s^2\). Thus \(z\) generates the whole discriminant group \(B^\#/B\).

The extension \(M/B\) has order \(s\). It is integral because its generator pairs integrally with \(B\) and

\[
 q(sz)=s^2q(v)-1\in\mathbb Z.
\]

Its Gram determinant is therefore one. Adjoining the perpendicular unit \(u/s\) proves the first assertion. Finally \(sz=sv-u/s\) shows that \(E=T+\mathbb Z(u/s)\). An element \(t+k u/s\), with \(t\in T\), lies in \(L\) exactly when \(s\mid k\). This proves the intersection and index formulas, including \(s=1\). \(\square\)

All these lattices are computed by rational linear algebra and integer normal forms. Constructing them does not enumerate an index. Theorem 1 applies with \(a=b_0=s\); every word it returns is checked in the original lattice and original metric.

## 3. Acquiring a polynomial family from the input

The quantum short-dual bootstrap proved earlier supplies \(N\) independent vectors of length at most \(P=12N\). They belong to \(L\) itself because \(L=L^\#\). Their membership, independence and length bounds are verified. For \(N<5\), fixed-dimensional exact lattice algorithms already suffice, so assume \(N\ge5\).

Choose five of these vectors \(w_1,\ldots,w_5\). The unimodular Minkowski bound gives \(\mu(L)\le N\), where \(\mu\) denotes the squared minimum. Consequently every first vector \(x\) has integer readings

\[
 |b(w_i,x)|\le P\sqrt N.
\]

Enumerate all five-tuples \(a\in[-M_0,M_0]^5\cap\mathbb Z^5\), where \(M_0=\lceil P\sqrt N\rceil\). If \(a\ne0\), choose a nonzero pivot \(a_j\) and take the four vectors

\[
 v_i=a_jw_i-a_iw_j\qquad(i\ne j).
 \tag{8}
\]

They are independent, have length at most \(2M_0P\), and are perpendicular to any vector with readings \(a\). For \(a=0\), use the first four \(w_i\). Their positive integral Gram \(H_a\) has entries bounded by \(H=4M_0^2P^2\).

We use two classical quadratic-form theorems. Meyer's theorem says that an indefinite rational quadratic form in at least five variables has a nontrivial rational zero. Cassels' bound says that an isotropic integral form \(\sum f_{ij}X_iX_j\) in five variables has a nonzero integer zero with maximum coordinate at most \((3\sum|f_{ij}|)^2\). Applied to

\[
 F_a(y,t)=y^{\mathsf T}H_a y-t^2,
\]

these give a zero in the box of radius \(C_0=[3(16H+1)]^2\). A search of this fixed five-dimensional box is polynomial in the numerical dimension \(N\). Positivity gives \(t\ne0\) and \(u_0=\sum y_i v_i\ne0\). Divide \(u_0\) by the gcd of its original coordinates. The primitive result \(u\) has an integral norm which is a rational square, hence \(q(u)=s^2\) for an integer \(1\le s\le C_0\).

Every branch therefore produces an actual square-norm neighbor. For each original first vector, its true five readings occur, and that branch produces a perpendicular \(u\). This proves a covering statement without supplying a first vector. The stronger two-quotient reader does not require perpendicularity: any tractable neighbor from the family can be used.

## 4. The precise resulting algorithm

Acquire a verified ordinary orthogonal decomposition of each neighbor \(E\), using the earlier quantum summand algorithm. A verified coarsening is sufficient; an undecomposed remainder may be kept as one block. Let \(R_*\) be the least maximum block rank among the acquired decompositions. Select a neighbor achieving it and apply Theorem 1 to that neighbor alone.

The numerical family size and its indices \(s\le C_0\) are polynomial in \(N\). All original-coordinate heights remain polynomial in the original input bit length: short physical vectors have coordinate sizes controlled by the cofactors of the original Gram, and the subsequent kernels, gcds and HNF operations preserve polynomial bit height. Fresh short advice on each unimodular neighbor has the same proved bit contract. Exact CVP on the component cosets depends on target bits rather than target magnitude.

The total cost is quasipolynomial quantum preprocessing, followed by

\[
 2^{O(R_*)}\operatorname{poly}(N,\beta,\operatorname{bits}(t),\log(2/\epsilon)).
 \tag{9}
\]

Failure probabilities are allocated over the polynomial family. Every decomposition and every returned original vector is verified; an incomplete decomposition affects the measured cost, not the validity of exact processing. With a declared block budget the algorithm may stop at the first verified neighbor meeting it. Thus \(R_*=\operatorname{polylog}N\) gives quasipolynomial exact search, and \(R_*=O(\log N)\) gives a polynomial classical search phase.

The guaranteed unit direction removes one dimension. It does not bound the other factor's indecomposable rank. No all-input bound on \(R_*\) is proved here.

## 5. The residual problem is one cyclic packet

The algebra of Proposition 2 also identifies the remaining high-rank calculation exactly. Since \(L=B+\mathbb Zv\) and \(v=u/s^2+z\),

\[
 q(b+mv)=m^2/s^2+q(b+mz).
\]

Changing \(m\) by \(s^2\) changes \(mz\) by a vector of \(B\). Hence

\[
 \mu(L)=\min\left\{\mu(B),s^2,
   \min_{1\le j<s^2}\left[
     \frac{\operatorname{dist}(j,s^2\mathbb Z)^2}{s^2}
       +\operatorname{dist}(jz,B)^2\right]\right\}.
 \tag{10}
\]

The terms \(\mu(B)\) and \(s^2\) handle the two nonzero possibilities in the zero residue. Thus all remaining affine targets lie on one known rational line, in a cyclic discriminant group of order \(s^2\), whose pairing is \(b(jz,kz)=-jk/s^2\pmod{\mathbb Z}\). Its Fourier phases are explicit. Computing that finite transform does not by itself compute the closest vectors in (10); a coherent use of the packet must specify its physical states and their preparation costs.

## 6. Sources and relation to the repository

The full quantum short-advice and ordinary summand constructions are developed in [the bootstrap chapter](DUAL_GAUSSIAN_BOOTSTRAP.md) and [the preceding neighbor chapter](INTEGRAL_NEIGHBORS_AND_FINITE_ISOMETRY_FIBERS.md). The classical quadratic-form imports are stated in Fukshansky's [survey of Cassels' theorem](https://www1.cmc.edu/pages/faculty/lenny/papers/cassels.pdf), introduction and Theorem 1.1. The exact \(2^{O(r)}\) lattice-search interface, including polynomial basis and target bit dependence, is [Micciancio--Voulgaris](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf), Theorem 3.1 and Corollaries 3.2--3.3.

The detailed research proofs are the [square-line bank and all-coset processor](../../research-audits/global-unconditional-audit-2026-12-06/SQUARE_LINE_NEIGHBOR_BANKS_AND_EXACT_CYCLIC_RESIDUE_MINIMIZATION.md) and [cyclic discriminant packets](../../research-audits/global-unconditional-audit-2026-12-06/SQUARE_LINE_CYCLIC_DISCRIMINANT_PACKETS_AND_RECURSIVE_SYNDROMES.md). The ordinary five-reading construction and the proposal to process both quotients arose in the recorded collaboration with the companion [field-line neighbor research](https://github.com/sashakolpakov/hooiwagen/blob/9db5675a80ded2314718e71f5a45589998ca8313/research-audits/dyadic-single-row/UNIMODULAR_NEIGHBORS_ALONG_A_SUPPLIED_FIELD_LINE.md); the first note records that provenance and its reviewed source identity. The proof above concerns the actual ordinary square-line construction; it does not assume a supplied shortest field line or a generic bound on the remaining block ranks.
