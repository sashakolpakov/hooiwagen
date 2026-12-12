# Exact SVP from a short orbit on either side of trace duality

Let a dyadic rank-one lattice be given by a positive rational Gram matrix \(G\) of size \(n\) and an integral isometry \(J\) with \(J^n=-1\), where \(n\) is a power of two. Write \(L^\#\) for the metric dual, \(\mu\) for squared minimum and
\[
 g=(\det G)^{1/n},\qquad a=\mu(L)/g,\qquad b=g\mu(L^\#).
\]
The dual has Gram \(G^{-1}\) and action \(J^{-t}\) in its dual basis. The algorithm below takes just \(G,J\). It applies to arbitrary ideal classes.

**Theorem.** Fix a positive rational \(c<c_0=1.73345844\ldots\), where \(c_0\) is the unconditional cutoff of the rank-one trace algorithm. If \(\min(a,b)\le c\), both complete first shells can be obtained in bounded-error quantum time
\[
 \bigl(n^{O_c(\log(2n))}+n^{O(1+ab)}\bigr)\operatorname{poly}(\beta),
\]
where \(\beta\) is the written input length. In particular the bound is \(n^{O(\log n)}\operatorname{poly}(\beta)\) for \(ab=O(\log n)\), and quasipolynomial for any fixed polylogarithmic bound on \(ab\). One sufficient symmetric hypothesis is \(ab\le C\) for any fixed \(C<c_0^2\), taking \(\sqrt C<c<c_0\). For example \(C=3\) is admissible. Neither side nor either minimum is supplied. [Rank-one trace theorem](TRACE_BOUND_EXACT_SVP.md)

### Enumeration with a single known probe

Suppose \(v\ne0\) in \(L^\#\) is known, and put \(s=\|v\|^2\). The \(n\) vectors \(v,Jv,\ldots,J^{n-1}v\) are independent over the rationals since \(X^n+1\) is irreducible. All have squared length \(s\). Let \(D\) be their integral span in the metric dual space. Then \(L\subseteq D^\#\). The basis of \(D^\#\) dual to the displayed orbit, taken in reverse order, has Gram–Schmidt lengths at least \(1/\sqrt s\). Indeed its successive lengths are the reciprocals of the orbit's Gram–Schmidt lengths, in reverse order, and orthogonal projection only shortens an orbit vector.

Enumerate in \(D^\#\) through squared cost \(T\) by exact Fincke–Pohst enumeration, retaining the leaves in \(L\). To bound even the unfinished prefixes, fix the later integer coefficients and use nearest-integer rounding at the current Gram–Schmidt center, with a fixed tie convention. If the next coefficient differs from that default by \(k\in\mathbb Z\), it adds squared cost at least \(k^2/(4s)\) for \(k\ne0\). Thus every feasible prefix has \(\sum |k|\le4sT\). Its level and its deviations determine it. The deviations can be encoded by a string of length \(\lfloor4sT\rfloor\) of signed positions and blanks. All levels together visit at most \((n+1)(2n+1)^{\lfloor4sT\rfloor}\) feasible nodes. Generate only the integer children inside the exact remaining interval. This is the orbit specialization of Fincke and Pohst's bound using short vectors spanning the dual space. [Fincke–Pohst, Theorem 3.15 and Corollary 3.17](https://doi.org/10.1090/S0025-5718-1985-0777278-8)

Use rational Gram–Schmidt and integer squared comparisons at the endpoints. The orbit, dual basis, leading minors and membership system have polynomial bit length by determinant bounds. For a feasible prefix the unassigned digits can be filled over the reals with total squared norm at most \(T\). Each assigned digit pairs that real completion with an orbit vector, hence has absolute value at most \(\sqrt{sT}\). These bounds give polynomial bit cost per generated node, including a polynomial in the written lengths of the probe and radius. Interchanging the two lattices gives the reverse algorithm.

### Acquiring the probe

Run the trace list algorithm on \(L\) and \(L^\#\) through the respective squared cutoffs \(cg\) and \(c/g\). To obtain rational cutoffs, clear the rational Gram denominator on each side separately and take the integer floor of \(c\) times the new determinant root by rational integer-power comparisons. This retains all admissible words because the rescaled costs are integral. On a successful pair of calls, at least one list is nonempty under the theorem's hypothesis. Minimizing in each nonempty list gives its complete first shell.

When one side remains, take any shortest probe from the completed side. Start the opposite search with a rational power of two between half the opposite squared determinant root and that root. Successively double its squared cutoff until a nonzero word appears, then retain the entire shell at the smallest returned cost. Every nonzero lattice word spans a full rational orbit, so Hadamard's inequality applied to that orbit gives \(\mu(L)\ge g\) and \(\mu(L^\#)\ge1/g\). The last cutoff is at most twice the sought minimum. Consequently \(sT\le2ab\), and the number of doublings is polynomial in the input length (already the squared norm of a basis vector is an upper bound). This proves the stated complexity. Amplify the two trace calls to a fixed joint success probability. To bound work even on failed calls, stop on two empty lists and verify every returned vector, including its cutoff. If only a longer valid probe was returned, its squared length on that side is at most \(c\) times the determinant root, and hence at most \(c\) times its true minimum. The enumeration bound changes by at most this fixed factor. The same proof with a supplied nonzero dual probe of arbitrary length \(s\) always enumerates the original ball through \(T\) at the stated classical cost.

### A nonprincipal family outside the direct primal cutoff

At degree \(64\) take \(R=\mathbb Z[X]/(X^{64}+1)\) in the coefficient metric and \(P=(257,X-9)\). Modulo \(257\), \(9^{64}=-1\) and \(9^8=-8\), so \(9\) has order \(128\) and \(1-X-X^8\in P\). No signed monomial or signed pair of distinct monomials vanishes at this root. Thus \(\mu(P)=3\). In the coefficient basis \(P^\#=\mathbb Z^{64}+\mathbb Z(1,9,\ldots,9^{63})/257\). Every nonintegral coset has 64 nonzero distinct absolute centered residues, by the order \(128\). Its squared norm is therefore at least \(\sum_{i=1}^{64}i^2/257^2=89440/66049>1\). Coordinate units give \(\mu(P^\#)=1\). Consequently
\[
   a=3/257^{1/32}=2.5223819\ldots,\qquad
   b=257^{1/32}=1.1893520\ldots,\qquad ab=3.
\]
The primal normalized minimum exceeds even the shifted trace cutoff \(1.7342\). [Shifted cutoff](SHIFTED_TRACE_BOUND_EXACT_SVP.md)

For every dyadic \(n=64e\), extend \(P\) from \(X=\zeta_{2n}^e\) to \(R_n=\mathbb Z[\zeta_{2n}]\). The \(e\) residue classes of exponents modulo \(e\) give orthogonal copies of the base coefficient ideal, and the dual splits the same way. The squared minima and the two normalized ratios persist. These ideals are nonprincipal in every such degree. Otherwise a generator \(z\) would give a unitary element \(z/\bar z\) of squared coefficient norm one whose denominator ideal is the extended conjugate ideal of norm \(257^e\). The base prime and its conjugate are distinct and comaximal, also after extension. Their nontrivial fractional ideal quotient shows \(z/\bar z\) is nonintegral. The denominator bound at energy one requires norm at least \(2^{n/4}\), contrary to \(257^e<2^{16e}\). [Dyadic denominator bound](SHARP_DENOMINATOR_ENERGY_GAP.md)

Any unknown unimodular basis change and common positive rational metric scale preserve \(a,b\). The Gram-and-action algorithm needs neither the displayed ideal nor its reference presentation. In the supplied coefficient presentation the dual unit is already visible, so the classical orbit enumeration alone suffices. Both normalized minima can grow linearly in the degree on other marked rank-one lattices of polynomial input height. The two-sided acquisition criterion leaves those instances open. [Simultaneously large primal and dual minima](ODD_DUAL_TRANSFERENCE_BOUNDARY.md)

### Growing primal minimum and exponential index

For each sufficiently large dyadic \(n\), let \(m\) be the largest power of two at most \(\log_2 n\). Take a split prime \(2^{m/5}\le p<2^{1+m/5}\) in degree \(m\), a prime \(P\) above it, and the extended coefficient ideal \(L=PR_n\). For a fraction tending to one of these rational primes, simultaneously at every prime above \(p\),
\[
 [R_n:L]\ge2^{n/5},\qquad a=\Theta(\log n),\qquad
 b=p^{2/m}=2^{2/5+O(1/m)} .
\]
The algorithm therefore finds both complete shells from a hidden marked Gram in strict \(n^{O(\log n)}\operatorname{poly}(\beta)\) time.

Here is the count. An integral coefficient word in degree \(m\) of squared norm at most \(m/100\) has one-norm at most \(m/100\). The number of such words is at most
\[
 64^{m/100}\left(\sum_{j\in\mathbb Z}64^{-|j|}\right)^m
 =\bigl(64^{1/100}\,65/63\bigr)^m<2^{0.11m}.
\]
Each nonzero word has nonzero integer field norm at most \((m/100)^{m/2}\) by arithmetic–geometric mean. Its norm has \(O(\log m)\) prime divisors in the indicated interval, and includes \(p\) if the word belongs to any prime above \(p\). Siegel–Walfisz gives \(2^{m/5-o(m)}\) rational primes in that interval congruent to one modulo \(2m\), since \(2m=O(\log p)\). For all but an exponentially small fraction, no such short word occurs. Two of the \(2^m>p\) distinct binary words have the same evaluation, giving a nonzero native difference of squared norm at most \(m\). Thus \(m/100<\mu(P)\le m\). [Siegel–Walfisz theorem](https://doi.org/10.1017/prm.2024.96) · [Single-prime counting method](FOURIER_SHELL_SELECTION.md)

The upper bound \(p<2^{m/4}\) holds eventually. Every nonintegral member of the coefficient dual \(P^\#=\bar P^{-1}\) has denominator norm \(p\), so its energy exceeds one by the denominator theorem. Thus \(\mu(P^\#)=1\). As in the preceding example, scalar extension is an orthogonal sum of \(n/m\) copies, its index is \(p^{n/m}\), and the unitary denominator argument proves nonprincipality. Multiplying the metric by a positive rational and changing the integral basis do not affect the normalized ratios. The degree \(m\), ideal, prime, decomposition and metric scale can all be omitted from the input.

The ideal class can have no descent to any proper standard subfield. Choose a completely split top prime ideal \(Q\) of rational norm \(q\le n^A\) for an absolute fixed \(A\); Linnik's theorem supplies such a rational prime in \(1\bmod 2n\) for all sufficiently large \(n\). Put \(I=LQ\). For fixed integer \(k>A+1\), more than \(q\) distinct \(k\)-subsets of coefficient positions have binary indicators. A collision in \(R_n/Q\) gives \(0\ne h\in Q\) of coefficient one-norm at most \(2k\). For a shortest \(x\in L\), the element \(hx\ne0\) belongs to \(I\) and \(\|hx\|\le 2k\|x\|\) because multiplication by a monomial is an isometry. Since \(I\subseteq L\), the squared minimum remains \(\Theta(m)\). The squared determinant root gains the factor \(q^{2/n}=1+o(1)\). The dual contains the coefficient lattice, hence \(b\le2^{2/5}+o(1)\). These conclusions require no knowledge of \(Q\) in the solver. [Linnik's bound, Xylouris](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)

For the top involution \(\sigma(\zeta)=-\zeta\), one has \(I/\sigma I=Q/\sigma Q\). If this quotient were \((z)\), the unitary \(z/\bar z\) would have fractional ideal \(Q\,\overline{\sigma Q}/(\sigma Q\,\bar Q)\). These four primes are distinct because \(q\) splits completely and the four automorphisms \(1,\sigma,\bar{\phantom{x}},\bar{\phantom{x}}\sigma\) are distinct. Its denominator norm is \(q^2<2^{n/4}\) for sufficiently large \(n\), contradicting the denominator bound at energy one. A class extended from a proper standard subfield would be fixed by \(\sigma\). The construction does have one small exceptional check on a descended coefficient ideal; methods pricing such exceptions provide another comparison when their hypotheses on the chart and metric hold. [Subfield descent with residual checks](manuscript/src/dyadic-decoding/block-descent.tex)

### Dense invariant perturbations and unknown scale

For any marked lattice above, let \(q_0\) denote its stated base metric. Allow every rational \(J\)-invariant positive form \(q'\) satisfying \(tq_0\le q'\le\kappa t q_0\) with arbitrary positive \(t\) and fixed \(\kappa\ge1\). In the original module coordinates the squared determinant root is multiplied by a number between \(t\) and \(\kappa t\). The dual form lies between \(q_0^\#/(\kappa t)\) and \(q_0^\#/t\). Consequently
\[
 a/\kappa\le a'\le\kappa a,\qquad b/\kappa\le b'\le\kappa b,
 \qquad ab/\kappa\le a'b'\le\kappa ab.
\]
Neither the reference form nor \(t\) is supplied. For \(\kappa=6/5\) the \(257\)-family has \(a'>2.10,\ b'<1.428,\ a'b'\le3.6\). The growing families, including the non-descending one, have \(a'=\Theta(\log n)\) and \(b'\le(6/5)2^{2/5}+o(1)<1.59\) for large \(n\). The two-sided algorithm still solves exact SVP in \(n^{O(\log n)}\operatorname{poly}(\beta)\) on all these inputs. The strict interior of this sandwich has full dimension \(n/2\) among invariant real metrics: in a rank-one field chart one can independently vary the weights at all conjugate pairs of embeddings in those intervals. Rational invariant forms are dense there. A metric perturbation can change the actual minimizing words, and hidden recovery of a single fixed template does not price all of these forms. Separate near-isometry or sparse-template methods can apply to subclasses satisfying their respective hypotheses.
