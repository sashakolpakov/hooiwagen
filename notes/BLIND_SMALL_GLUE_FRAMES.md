# Finding orthogonal half-field frames with small gluing index

A bounded gluing index can be used to **find the frame** before preparing a shortest-vector state. Suppose a rational positive definite lattice \(L\) has an integral isometry \(J\) with \(J^n=-I\), for dyadic \(n\ge2\). Put \(m=n/2,\ Y=J^2,\ F=\mathbb Q[Y],\ S=\mathbb Z[Y]\). Write \(a=\dim_F L_{\mathbb Q}\), \(D=am\), and let \(W\ge1\) be the index budget. From the input one can list every proper orthogonal split into two \(F\)-spaces with gluing index at most \(W\), in quantum time quasipolynomial when \(a,\log W\) are polylogarithmic in the input length. The metric may be rational and the \(S\)-module may be nonfree.

## Locating every small-index core

For a split \(U\perp V\), put \(A=L\cap U,\ B=L\cap V,\ M=A\oplus B\) and let \(P_U,P_V\) be its orthogonal projections. Each of \(P_U L/A\) and \(P_V L/B\) is isomorphic to \(L/M\). Inside their product the image of \(L\) is the graph of an isomorphism. Hence
\[
 [P_U L\oplus P_V L:L]=[L:M].
\]
In particular a small gluing index forces an actual full-rank, orthogonally decomposable \(S\)-submodule of small index.

Starting with \(L\), enumerate kernels of surjections \(N\to S/\mathfrak q\) so long as the cumulative index stays at most \(W\). Every nontrivial finite \(S\)-module has a simple quotient. Thus every submodule within the budget is reached by a chain of length at most \(\lfloor\log_2 W\rfloor\). List rational primes \(\ell\le W\) and factor \(X^m+1\bmod\ell\). Each distinct factor gives a prime ideal \(\mathfrak q\), including the unique prime at two. Retain \(Q=N\mathfrak q\) only within the remaining budget. The dyadic cyclotomic ring \(S=O_F\) is Dedekind. Each full-rank \(N\) is projective of rank \(a\), so \(N/\mathfrak qN\cong\mathbb F_Q^a\). Integer normal form computes \(\mathfrak qN\); the supplied action gives the residue field structure and ordinary elimination gives its field basis. List the \((Q^a-1)/(Q-1)\) hyperplanes and lift their kernels back to \(N\). Distinct paths can be deduplicated by HNF. A loose upper bound on the number of visited paths is
\[
                  (2+m a W^{a+1})^{1+\lfloor\log_2 W\rfloor}.
\]
All intermediate index-\(j\) lattices have HNF entries bounded by \(j\) in the coordinates of the lattice at the start of this search. Trial enumeration of primes and even finite-field factoring costs polynomial in \(m,W\) and the written matrix sizes here.

For every \(N\) on the list, compute its finest integral orthogonal decomposition. The published Theorem 31.1 takes a positive definite rational \(D\)-dimensional Gram matrix and \(0<\varepsilon\le1/2\), together of bit length \(\beta\). It returns a unimodular change to block-diagonal form. With probability at least \(1-\varepsilon\), the blocks are its indecomposable orthogonal summands. The time is \(D^{4\log_2 D}\beta^{O(1)}\), and quantum space is \(D^{2\log_2 D}\beta^{O(1)}\). [Primary theorem statement](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L298) · [Time bound](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L278)

Uniqueness of the integral summands makes \(Y\) permute them. The rational span of each permutation orbit is a nonzero \(F\)-space. There are at most \(a\) orbits. Enumerate their unions, giving at most \(2^a\) candidates per \(N\). Check \(F\)-stability, orthogonality, the direct sum, and the index obtained by saturating both spaces in **the original lattice at this node**. For a promised split its \(M\) appears in the list and each of its two summands is a union of complete \(Y\)-orbits. This proves completeness; spurious proposed splits can be tested exactly.

## Whole-tree price and physical state

Suppose a tower admits such splits until each leaf has ordinary dimension at most \(d\). Bound the restricted field ranks by \(a_*\) throughout and bound the per-edge gluing indices by \(W\). Each step restricts the scalar field to the next half-degree field before choosing a split, so the depth is at most \(h=\log_2 n\). The rank bound applies **after** each restriction of scalars. It holds in particular for balanced half-field splits of a fixed-rank input.

The frame tree of the homogeneous kernels can be built once, independent of affine offsets. At a node try its verified frames until both children admit complete trees. An unsplittable branch reports failure. If \(F_*\) bounds the number of frame proposals per node, there are at most \((1+2F_*)^{h+1}\) node visits including failed attempts. There is no need to enumerate all tuples of independently chosen sibling trees. On a chosen complete tree at a parent coset \(t+L_v\), take representatives \(c\) of \(L_v/(A\oplus B)\). Its points are the disjoint union, over at most \(W\) representatives, of
\[
        (P_U(t+c)+A)\ \oplus\ (P_V(t+c)+B).
\]
Child energies add, and multiplicities multiply. Compute the least energy and its multiplicity on each affine child, with separate zero/nonzero flags as required at the root. An empty flagged entry has multiplicity zero. At leaves use exact low-dimensional CVP for a translated lattice, and SVP when zero belongs to the coset and must be removed. For nearest points, two distinct members of the same class modulo twice the lattice would have a closer midpoint. For nonzero shortest points there are at most two per parity class. Thus listing tied leaf minimizers costs \(2^{O(d)}\) extra output; standard exact low-dimensional lattice algorithms including the Voronoi-cell algorithm cost \(2^{\operatorname{poly}(d)}\operatorname{poly}(\beta)\). [Micciancio–Voulgaris](https://doi.org/10.1137/100811970)

At most \((1+2W)^{h+1}\) affine entries are needed after choosing one tree, up to a constant factor for flags. At each entry keep only least-energy alternatives, their exact counts and the child pointers. Rank/unrank, using prefix sums for disjoint cosets and a Cartesian-product index for each pair, prepares the uniform state on the original shortest words to any specified binary precision. The two projections of a physical word recover its unique branch index, so the preparation may erase its index reversibly. Root zero is removed before the minimum comparison. Counts require \(O(D)\) bits by the same parity argument.

There is a uniform height bound also on failed branches. Use original lattice coordinates, and let \(P_v\) be the original-metric orthogonal projector onto a visited space. At a retained split of index \(w\), multiplying either child projection by \(w\) sends the parent lattice into its saturated child lattice. Nested orthogonal projections compose to \(P_v\). Consequently \(D_v P_v L\subseteq L_v=L\cap\operatorname{im} P_v\), where \(D_v\) is the product of indices along the path and \(\log D_v\le h\log W\). The Euclidean operator norm of \(P_v\) in original coordinates is at most \(\sqrt{\operatorname{cond}_2 G}\) by conjugating with \(G^{1/2}\). Positive rational input \(G\) has \(\log\operatorname{cond}_2 G\) polynomial in its written size. Thus the projector has polynomial bit height and \(L_v\) can be recomputed by integer kernels in the original basis. Every child shift belongs to \(P_v(t_{\rm root}+L)\), since vectors of \(L_v\) can be added to a projected original lift. Reduce shifts modulo \(L_v\) in HNF. Their bit sizes are polynomial in original input size and \(h\log W\), uniformly in depth. Output bases of individual decomposition calls can be converted to these canonical projectors or saturated bases before further recursion. Allocate an error probability to each decomposition call using the preceding bound on all visits.

This gives a bounded-error quasipolynomial algorithm, including synthesis and state preparation, when \(a_*,d,\log W\) are polylogarithmic. If the declared budgets support no complete tree the search ends with that finding. For the dense native rank-one prime ideal in coefficient norm, every orthogonal half-field split has full gluing index at least the original prime \(p\). This family requires an additional mechanism. [Orthogonal conductor index](ORTHOGONAL_CONDUCTOR_INDEX.md)

## A high-index alternative from isometries

At fixed \(F\)-rank \(a\), all \(S\)-linear isometries of a lattice are also available from the input. Clear the common Gram denominator and apply Theorem 31.5 to the two identical lattices. It returns generators of a finite 2-subgroup and a list of isometries whose corresponding cosets exhaust the \(S\)-linear isometries, with its stated success probability. Its time bound contains \(2^{a(a+1)/2}a^{3\log D}D^{(5/2)\log D}\beta^{O(1)}\) and a \(D^{2\log D}\beta^{O(1)}\) term. [Primary Theorem 31.5](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L340)

For completeness the full list has size at most \([4(am)^4+1]^{a^3}\). Embed the group faithfully in \(GL_a(\mathbb C)\) and average a Hermitian form to make it unitary. An eigenvalue of an element has order \(N\) with \(\varphi(N)\le am\), because its characteristic polynomial over \(\mathbb Q\) has degree \(am\). The elementary inequality \(N\le2\varphi(N)^2\) follows by multiplying the prime-power inequalities, with a single possible extra factor 2 at the prime two. Thus all eigenvalues in the group range over at most \(4(am)^4+1\) roots of unity. The group spans a complex algebra of dimension at most \(a^2\) closed under the Hermitian adjoint. Its trace pairing is nondegenerate since \(\operatorname{tr}(A A^*)>0\) for \(A\ne0\). For a basis \(g_i\) chosen from the group, the tuple of \(\operatorname{tr}(h g_i)\) distinguishes group elements \(h\). Each trace is a sum of \(a\) candidate roots. This proves the bound and permits explicit group traversal even at polylogarithmic \(a\). Group matrices in an integral input basis have entries bounded by \(\sqrt{\operatorname{cond}_2 G}\).

* Every orthogonal half-field projection \(E\) with \(2E L\subseteq L\) can be found by enumerating the integral involutions \(2E-I\). This bounds the **exponent** of the gluing quotient by two. Its order can grow exponentially with degree.
* Suppose at the homogeneous original root all minima form one signed \(J\)-orbit. For any input-acquired \(S\)-linear isometry \(h\notin\langle J\rangle\), all the spaces \(\ker(h-J^j)\), \(0\le j<2n\), are proper \(F\)-spaces. Their union contains every minimum since \(h\) preserves its orbit. Intersect them with the genuine lattice and price those lower-rank problems. This gives a rank reduction independent of the gluing order. In general, if the number of signed minimum orbits is less than \(|\operatorname{Aut}_S L|/(2n)\), orbit-stabilizer gives a nonidentity group element fixing each minimum. The proper fixed spaces then cover the shell. An optimization solver can use overlapping cuts directly; uniform preparation on their union requires overlap accounting or a disjoint partition.
* At affine descendants restrict to isometries preserving the actual coset, objective center and any exclusions. An orbit-size argument uses only the actions preserving that state. A homogeneous root symmetry by itself gives no orbit-size conclusion on arbitrary descendant offsets.

## Oblique frames on the split native prime

In the usual half-field coordinates the parent condition is \(a(\theta)+\omega b(\theta)=0\bmod p\), with \(\theta=\omega^2\). Choose \(w\in S\) with \(w(\theta)=\omega\). The shear \((a,b)\mapsto(a+w b,b)\) makes the two allowed modules independent, of gluing index one. On the hard interval one can arrange polynomial operator norm, including the inverse shear, from the input. The lower evaluation ideal \(\mathfrak q=(p,Y-\theta)\) is semistable of normalized determinant \(p^{1/m}\) in coefficient norm. Theorem B(b) provides \(m\) independent vectors with lengths \(\le\Phi_m p^{1/m}\). Nearest-plane rounding modulo their span lattice from the integer \(\omega\) gives \(\|w\|\le\sqrt m\,\Phi_m p^{1/m}/2\) in that affine residue. Hence every \(|\sigma w|\le m\Phi_m p^{1/m}/2\). The true energy in the new coordinates is \(\|z-w b\|^2+\|b\|^2\). A bounded stretch by itself does not pay the coupled optimization. [Approximation normalization](PUBLISHED_BOUNDARY.md) · [Exact single-place shears](ARCHIMEDEAN_CONDUCTOR_SHEAR.md)

A quantitative restriction applies to every oblique frame on the coefficient-metric native ideal \(P\). Let \(E\) be its nonzero proper \(F\)-linear projector, \(d\) a positive integer annihilating its glue, and \(C=\|E\|_{\rm op}\). Then \(A=dE\) preserves \(P\). Write \(A=a+b\tau\), where \(\tau(X)=-X\). Proper rank forces \(b\ne0\), and separating \(A\) from its \(X\)-conjugate shows \(2b\in P(\tau P)^{-1}\). If \(2b\) is integral it belongs to \(P\); otherwise it is a nonintegral element of \((\tau P)^{-1}\), isometric to the coefficient dual class. Write \(\delta\) for the minimum squared length of a nonintegral dual vector. Disjoint matrix supports of the two embeddings give
\[
 (d C)^2\ \ge\ \|A\|_{\rm Frob}^2/n=q(a)+q(b)
 \ \ge\ \min(\mu(P),\delta)/4 .
\]
For the almost-all-primes family on which both lower bounds grow, uniformly bounded exponent and stretch cannot coincide. Applying the same argument to any isometry gives normalized Frobenius square one. Once \(\min(\mu,\delta)>4\), every \(F\)-linear isometry must therefore be multiplication by an element preserving \(P\), integral with all archimedean absolute values one. It is a root of unity. This identifies a native case in which the isometry fallback also lacks a non-root direction. [Native dual bound and endomorphism calculation](PROFILE_REALIZABILITY.md)

## A near-isometry index bound for every native input in the hard interval

Let \(G\) be the original coefficient metric on the native prime ideal \(P\), and \(Q\) any positive definite rational metric. Suppose \((1-\eta)Q\preceq G\preceq(1+\eta)Q\), \(0<\eta<1\). Let \(E\) project onto one half-field line along its \(Q\)-orthogonal complementary half-field line. The gluing group \(H=P/((P\cap\operatorname{im} E)\oplus(P\cap\ker E))\) is an \(S\)-module of order \(\Delta\). Its \(S\)-annihilator \(\mathfrak d\) satisfies \(N_F\mathfrak d\le\Delta\): at each prime the largest elementary-divisor length is at most the sum of the lengths. Every \(c\in\mathfrak d\) satisfies \(cE(P)\subseteq P\).

Write \(E=a+b\tau\). Separating the two terms of \(cE\) by conjugation by \(X\) gives
\[
       2a\in(\mathfrak dR)^{-1},\qquad
       2b\in(\mathfrak dR)^{-1} P(\tau P)^{-1}.
\]
The original adjoint is \(E^*=\bar a+\tau(\bar b)\tau\). Conjugation preserves ideal norms, and \(\tau\) fixes \(F\). The two skew coefficients obey
\[
 \begin{split}
 2(a-\bar a)&\in(\mathfrak d\bar{\mathfrak d}R)^{-1},\\
 2(b-\tau\bar b)&\in
     (\mathfrak d\bar{\mathfrak d}R\cdot\tau P\cdot\bar P)^{-1}.
 \end{split}
\]
The denominator ideals on the right have absolute norms at most \(\Delta^4\) and \(\Delta^4 p^2\), since extension from \(F\) to \(K\) squares ideal norms. For any \(0\ne x\in I^{-1}\), the inclusion \((x)I\subseteq R\) and archimedean AM–GM give \(\|x\|\ge (N_K I)^{-1/n}\) in coefficient norm. Thus if \(E\ne E^*\), disjoint embedding-matrix supports yield
\[
 \|E-E^*\|_{\mathrm{op},G}
 \ \ge\ n^{-1/2}\|E-E^*\|_{\mathrm{Frob},G}
 \ \ge\ \tfrac12\Delta^{-4/n}p^{-2/n}.
\]

Now whiten \(Q\), so \(E\) becomes an orthogonal projector and \(G\) becomes a matrix \(A\) with \(\|A-I\|_{\rm op}\le\eta\). In the image/kernel decomposition, \([A,E]\) has just the two signed off-diagonal blocks of \(A-I\), giving \(\|[A,E]\|_{\rm op}\le\eta\). Conjugating the skew adjoint difference by \(A^{1/2}\) gives \(A^{-1/2}[A,E]A^{-1/2}\); its operator norm is at most \(\eta/(1-\eta)\). If \(E=E^*\), this is an original orthogonal half-field frame and the existing bound is \(\Delta\ge p\) whenever \(p\le2^{n/2}\) and \(n\ge4\). Consequently
\[
 \boxed{\displaystyle
 \Delta\ \ge\ \min\!\left\{p,\left(\frac{1-\eta}{2\eta}\right)^{n/4}p^{-1/2}\right\}.}
\]
For \(2^{n/4}\le p<2^{1+n/4}\) and \(\eta\le1/4\), the second term is at least \(2^{-1/2}(3/(2\sqrt2))^{n/4}\). Both terms are exponential in \(n\). If \(\eta=O(\operatorname{polylog}(n)/n)\), the lower bound is \(p\) for all sufficiently large \(n\). This holds for every such prime and every auxiliary frame of the indicated kind. The result permits alternative coordinate packages, larger distortion, and first-shell bounds localized to the actual physical candidates. [Original orthogonal bound](ORTHOGONAL_CONDUCTOR_INDEX.md)

## Finite control

The executable takes a scrambled degree-four Gram matrix and an order-eight action. It inspects the original module and all three index-two Gaussian submodules, computing indecomposability directly in dimension four by breaking bounded generators into orthogonal integral summands. It acquires three distinct Gaussian line pairs, each of actual gluing order two. Pricing all affine arms visits 54 child points. Every pair gives the same complete set of 24 vectors of minimum two. Independent enumeration of the original ball visits 25 points, including zero. The finite-control decomposition stage enumerates 4,532 points, so the direct four-dimensional audit is cheaper on this fixture. The generating lattice is \(D_4\), and the solver receives only the Gram and action. [Replay](../code/experiments/blind_small_glue_frames.py)
