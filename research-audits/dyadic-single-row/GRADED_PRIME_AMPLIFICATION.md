# Amplifying an arbitrary marked minimum with graded guard lengths

Write \(R_d=\mathbb Z[\zeta_{2d}]\) for dyadic \(d\). The source is a positive rational Gram matrix on a lattice \(L\), with the marked action of \(R_d\) preserving its metric under \(\zeta_{2d}\). Write \(r\) for the ring rank, \(rd\) for the ordinary rank, \(\mu(L)\) for the nonzero **squared** minimum, and \(g(L)=(\det\operatorname{Gram} L)^{1/(rd)}\). Let \(N=ds\) with \(s\ge16rd\) dyadic and \(\log N=o(d)\). The constants below are absolute and the stated range includes all sufficiently large \(d\).

**Complete-shell theorem.** Deterministic preprocessing in polynomial time in \(N,r\) and the input bit length constructs a degree-\(N\), rank-\(r\) marked lattice \(L^+\). Its first shell consists of exactly the \(s\) rotated copies of the original first shell. Its minimum equals \(\mu(L)\) and \(g(L)/g(L^+)\ge c s/d\). The construction enlarges the integral module after extending the input metric. A known scaling clears rational Gram denominators.

## The extension and its index

Choose a prime \(p\equiv1\bmod 2N\) with \(p\le(2N)^{C_0}\) by scanning the progression. Linnik's theorem gives an absolute \(C_0\), so trial division and finding a primitive \(2N\)-th root modulo \(p\) by exhaustive search cost polynomial time in \(N\). Put \(\delta=2\log(p)/d\); the estimates require only \(0<\delta\le1\). For \(X=\zeta_{2N}\), \(X^s=\zeta_{2d}\), form \(L_N=\bigoplus_{l<s}X^l L=R_N\otimes_{R_d}L\), giving \(\sum X^lx_l\) the squared length \(\sum q(x_l)\). This makes \(X\) isometric. [Linnik's theorem and an explicit exponent](https://arxiv.org/abs/0906.2749)

Order the \(d\) distinct base primes \(\mathfrak q_i\) over \(p\) by their residue roots in \([0,p)\). For any \(1\le\theta\le s/8\) put
\[
 t_i=\lceil\theta e^{i\delta}\rceil,\qquad
 k=\max\{i\ge0:\theta e^{i\delta}\le s/2\}.
\]
There are enough base sites because \(e^{d\delta}=p^2>s\). Above each \(\mathfrak q_i\), \(1\le i\le k\), list the \(s\) roots as \(v\omega^\ell\), where \(v^s\) is the base root and \(\omega\) has order \(s\). Omit \(t_i\) consecutive sites, and multiply every other site of this fiber into the squarefree integral ideal \(A(\theta)\) of \(R_N\). Other fibers contribute nothing.

Then
\[
 W(\theta)=(NA(\theta))^{2/N}
      =\exp\left(\delta\sum_{i=1}^k(1-t_i/s)\right)
      \ge c\,s/\theta .                                      \tag{1}
\]
Indeed \(k\delta>\log(s/(2\theta))-\delta\), and
\[
 \delta\sum_{i\le k}t_i/s
 \le \delta/[2(1-e^{-\delta})]+\delta k/s .
\]
The first term bounds the geometric series and the second is at most \(\log(s)/s\). Thus \(c=e^{-4}/2\) suffices uniformly for \(\delta\le1\).

## Why a pole forces energy

Let \(M\) be any projective \(R_d\)-module lattice. Write \(z=\sum_{l<s}X^lz_l\in A(\theta)^{-1}M_N\). A pole is a place at which \(z\) lies outside \(M_N\) locally. If \(i\) is the largest base index above which \(z\) has a pole, then every \(z_l\) lies in \(C_i^{-1}M\), where \(C_i=\mathfrak q_1\cdots\mathfrak q_i\). Indeed \(C_i R_N z\subseteq M_N\) by localization, and the integral power basis gives the claim coefficientwise. This uses the poles of the actual word.

At that \(\mathfrak q_i\), the evaluations of \(pz\) form the sequence \(\sum_l v^l(\omega^l)^\ell(pz_l\bmod\mathfrak q_iM)\), with values in \(M/\mathfrak q_iM\). It is nonzero somewhere and vanishes at the \(t_i\) omitted consecutive sites. Apply a linear functional nonzero on one nonzero evaluation. A nonzero scalar sequence with \(b\) frequencies cannot vanish at \(b\) consecutive indices, by the square Vandermonde determinant on its distinct nonzero nodes. At least \(t_i+1\) coefficient blocks of this module component are nonzero.

For any integral ideal \(C\) of \(R_d\), one has
\[
             \mu(C^{-1}L)\ge\frac{\mu(L)}{\gamma_d(NC)^{2/d}},       \tag{2}
\]
where \(\gamma_d\le d\) is the ordinary Hermite constant. For \(0\ne y\in C^{-1}L\), \(Cy\) is a rank-\(d\) sublattice of \(L\). The \(d\) basis rotations of \(R_d y\) are independent and all have squared cost \(q(y)\). Hadamard gives \(g(R_d y)\le q(y)\). Now \([\!R_d y:Cy\!]=NC\), and Minkowski gives \(\mu(L)\le\mu(Cy)\le\gamma_d (NC)^{2/d}q(y)\). This applies in any ring rank.

Use \(L^+=A(d)^{-1}L_N\). Any fractional competitor with last pole \(i\) costs at least
\[
             (t_i+1)\mu(L)/(d\,p^{2i/d})>\mu(L).
\]
Integral words are priced by orthogonal addition, so every minimum has exactly one nonzero coefficient, which is an original minimum. Conversely every original minimum in every block is present. The index \([L^+:L_N]=(NA(d))^r\) follows place by place from local freeness. Hence \(g(L^+)=g(L)/W(d)\), proving the complete-shell theorem.

**Construction from the marking.** Use the written basis of \(L\) in each block, with the upper marking the shift that wraps by the original marking. Over \(\mathbb F_p\) its primitive \(2N\)-th-root eigenvalues are distinct as possible scalar labels, each with multiplicity \(r\). Its spectral idempotents are computed by interpolation. A basis of \(A^{-1}L_N\) is obtained by adjoining \(1/p\) times integral lifts of bases of the selected eigenspaces modulo \(p\), then taking HNF. Indeed the full quotient \(p^{-1}L_N/L_N\) decomposes as the sum of these eigenspaces, and localization selects just the places in \(A\). In particular the construction needs neither a principal generator nor an ideal class oracle. Compute the Gram and marking in this new basis and transport output coordinates back to the blocks by the same rational matrices. Multiplication of the new Gram by \(p^2\), together with any original common denominator, makes it integral. The construction, exact membership tests, and decoding have polynomial bit cost in \(N,r\) and written input size. The exponents and ceilings can be tested by raising rational numbers to integral powers instead of using numerical logarithms.

## Pricing each filtration component

The preceding theorem compares two determinant roots. In several tracks \(\mu(L)/g(L)\) can be arbitrarily small, for example on the orthogonal sum of \(R_d\) and a greatly enlarged copy of \(R_d\). For an absolute promise use the canonical filtration \(0=L_0\subset L_1\subset\cdots\subset L_a=L\), with orthogonal metric on \(Q_j=L_j/L_{j-1}\). It is invariant under the marking by uniqueness. Its terms are saturated, its squared slopes \(\sigma_j=g(Q_j)\) increase, and every nonzero sublattice \(D\subseteq Q_j\) satisfies \(g(D)\ge\sigma_j\). Here determinant roots always use the actual ordinary rank. In particular \(\sigma_1\le\mu(L)\le rd\,\sigma_1\), by projecting to the highest occupied quotient for the lower bound and applying Minkowski to \(L_1\) for the upper. A ring-rank-one lattice has trivial filtration by irreducibility of its scalar marking, so in that case \(\sigma_1=g(L)\) is directly available.

For a threshold \(\sigma_1\le B\le2rd\,\sigma_1\), retain the prefix with \(\sigma_j\le B\). Every original word outside it costs more than \(B\) by projection to its highest occupied quotient. Take integral module sections, writing the prefix as an internal algebraic direct sum of \(M_j\simeq Q_j\), with all physical cross terms kept. To compute a section, obtain the integral quotient map \(\pi\) by primitive basis completion, then solve \(\pi S=1,\ J_{\rm upper}S=SJ_{\rm quot}\) in integer matrices by Smith or Hermite form. The torsion-free quotient is projective over the Dedekind ring \(R_d\), so a solution exists. The sections and quotient metrics have polynomial bit complexity in the written filtration size. [Integral splitting](HN_DECODING_INDEX.md)

Set \(\theta_j=B/\sigma_j\) on each retained component. Independently enlarge \(M_{j,N}\) to \(A(\theta_j)^{-1}M_{j,N}\), using the original extended metric on their sum. For \(0\ne y\in C_i^{-1}Q_j\) one has
\[
                 q_{Q_j}(y)\ge\sigma_j p^{-2i/d}.                \tag{3}
\]
Indeed \(C_i y\subseteq Q_j\), so semistability gives \(g(C_i y)\ge\sigma_j\), and the orbital Hadamard bound gives \(g(C_i y)\le p^{2i/d}q_{Q_j}(y)\).

For each component of a fractional target word having poles, let \(i_j\) be its last active base index. Among pole-bearing components choose \(j_*\) maximizing \(V=e^{i_j\delta}/\sigma_j\). The Vandermonde argument at its pole supplies more than \(BV\) physical blocks in which **this particular component** is nonzero. In each block the highest nonzero component \(h\) satisfies \(h\ge j_*\). Its projection to \(Q_h\) is nonzero and the physical block costs at least the projected squared length. If component \(h\) has any poles, (3) gives cost at least \(1/V\) by maximality. Otherwise it gives at least \(\sigma_h\ge\sigma_{j_*}\ge1/V\). Therefore every fractional word costs strictly more than \(B\), including in the presence of cross terms between the sections. The target ball through \(B\) is exactly the ball through \(B\) in the orthogonal coefficient extension of the original prefix.

Write \(r_j\) for the ring rank of \(Q_j\) and \(r'=\sum_j r_j\) on the prefix. The original covolume factors through the orthogonal quotient metrics. Each enlargement has index \((N A(\theta_j))^{r_j}\). Thus
\[
 g_{\rm out}=\prod_j\big(\sigma_j/W(\theta_j)\big)^{r_j/r'}
                         \le B/(cs).                            \tag{4}
\]
To retain exactly the original rank, add \(r-r'\) orthogonal copies of \(A(1)^{-1}R_N\) in the coefficient norm scaled by a rational \(\lambda\in[2B,3B]\). Before scaling this unary lattice has minimum one: use (3) with base \(R_d,\sigma_1=1\), and the guard excludes all fractional words through one. Its squared determinant root is at most \(1/(cs)\). Consequently the padding leaves the ball through \(B\) intact and the full target has \(g_{\rm out}\le3B/(cs)\).

## Oracle calls, promises and running time

**One query preserving the full shell.** Use \(B=rd\,\sigma_1\). The prefix contains every original minimum, strictly larger costs exclude fractional and padding words, and the rotations of the original shell are exactly the whole target first shell. Since \(\mu(L)\ge\sigma_1\), (4) with padding shows \(\mu_{\rm out}/g_{\rm out}\ge cs/(3rd)\), independently of the input and any oracle. This version uses the filtration and retains the original ring rank.

**Adaptive stronger promise.** Try \(B=2^j\sigma_1\) for \(j=0,\ldots,\lceil\log_2(rd)\rceil\), stopping as soon as the target minimum is at most \(B\). Below or at \(B\), a shortest target point must be integral in the prefix, with just one nonzero coefficient. That coefficient is an original shortest vector because every original point through \(B\) belongs to the prefix. A value oracle thus returns the original minimum on the first accepting query, and a search oracle gives an original minimum by extracting the one nonzero block. For search, verify that its original coordinates are integral and its original squared cost equals the returned physical cost after undoing any known overall scaling. With a correct oracle the queried thresholds satisfy \(B\le 2\mu(L)\), including all the preceding negative queries. Every nonzero target point through \(B\) then costs at least \(\mu(L)\), while points above \(B\) cost more than \(B\). Hence \(\mu_{\rm out}\ge B/2\), and (4) gives
\[
                          \mu_{\rm out}/g_{\rm out}\ge cs/6
\]
on every issued instance. The first accepting threshold exists by Minkowski and the full-shell guard. At rank one this procedure requires no filtration computation.

A bounded-error search or value oracle can be amplified to error \(o(1/(1+\log(rd)))\) on each promised call. A union bound along the correct execution gives bounded error for the composition. The stronger \(cs/6\) guarantee refers to the exact-oracle execution: an erroneous late negative answer can advance the threshold past \(2\mu(L)\). The caps never exceed \(2rd\,\sigma_1\); even on such a transcript the weaker bound \(cs/(6rd)\) still follows. The single-query full-shell version avoids that distinction.

For fixed or polylogarithmic ring rank the marked canonical filtration can be computed and certified in expected quantum time
\[
        \exp\big(O((r^2\log(2d)+r^4)^2)\big)\,\operatorname{poly}(\beta),
\]
where \(\beta\) is the source bit length. Repeat the certifying call until success, or truncate after enough independent trials for a bounded-error reduction. The remaining classical work per query is polynomial in \(N,r\) and the written filtration size. To compare the thresholds with integers when taking ceilings, each squared slope is a positive rational determinant to the reciprocal of an integer at most \(rd\). Clear the denominators of the few exponents in each comparison (at most those for \(\sigma_1,\sigma_j,p^{2i/d}\)). Their product is polynomial in \(rd\), so exact rational comparisons and the choice of a dyadic rational scale between \(2B\) and \(3B\) have polynomial bit cost. Filtration components and all target lattices can be constructed from the original presentation. [Galactic, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=46) · [Explicit cost and success convention](../original-target-2026-12-05/continuation/BINARY_METRIC_RANK_COMPLEXITY.md#filtration)

For each fixed rank and \(\varepsilon>0\), set \(N\) to a sufficiently large fixed power of \(d\). Even the one-query absolute promise \(cs/(3rd)\) exceeds \(N^{1-\varepsilon}\) eventually. Taking \(N=2^{\Theta((\log d)^2)}\) makes the promised ratio \(N^{1-o(1)}\), with quasipolynomial dimension expansion. Conversely, an oracle for unrestricted search covers these promised targets. These reductions leave exact search on the promised high-minimum instances open; they do not establish a constant-times-\(N\) promise.

## Relation to prior constructions

The split-site Vandermonde bound and inherited unary shells already appear in the guarded tower and profile-allocation constructions. Their cited high-minimum algorithms handle named families with a recoverable short word, or solve a supplied small-degree base. Here the source base and all its shortest vectors can be arbitrary. Varying the omitted runs geometrically within one extension charges the full index at constant logarithmic loss. The component-dependent guards in (3)–(4) allow arbitrary projective modules, cross terms and disparities among slopes. The reduction gives no algorithm for solving its unrestricted base. The numerical \(N^{1-\varepsilon}\) here measures the remaining oracle's promise. [Guarded split tower](../../CERTIFIED_SPLIT_TOWER_SVP.md) · [Single-birth guard with equal lengths](../../CERTIFIED_SPLIT_TOWER_NEAR_LINEAR.md) · [An arbitrary unary base and preserved profiles](SHORTEST_PROFILE_ALLOCATION_DENSITY.md) · [Canonical filtration and the cost of full enumeration](HN_DECODING_INDEX.md)
