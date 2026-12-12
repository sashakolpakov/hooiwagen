# Certified linear pruning from a marked rotation

Alexander Kolpakov

Let \(L=\mathbb Z^D\) in its written basis, with positive rational Gram matrix \(G\), squared norm \(q(x)=x^\mathsf{T}Gx\), and minimum \(\mu=\min_{x\ne0}q(x)\). A supplied integral isometry \(J\) satisfies \(J^n=-I\). The usual dyadic ring has \(n\) a power of two and \(D=rn\). The first result gives exact search with an input-dependent running time, including a classical quasipolynomial case. The second bounds the actual number of projected lattice points in a class of searches which can certify coverage by rotating the **real** ball.

## Choosing one rotation for every prefix

Choose integral covectors \(\ell_1,\ldots,\ell_r\) such that the \(D\) readings \(r_{ij}=\ell_iJ^j\), \(1\le i\le r,\ 0\le j<n\), span the rational dual. In unary dyadic rank every nonzero rational covector, cleared of denominators, works by irreducibility of \(X^n+1\). In higher dyadic rank, successively add a written coordinate covector outside the span of the orbits already selected. Each new covector adds \(n\) independent readings in the quotient, by the same irreducibility. These selections use rational elimination. They work in a scrambled written basis and require no ideal presentation.

Set
\[
 A=\sum_{i,j}r_{ij}^{\mathsf T}r_{ij},\qquad A\preceq cG .
\]
One may test a proposed rational \(c\) by exact positive-semidefiniteness. A simple universal choice is \(\operatorname{tr}(G^{-1}A)\). Alternatively find a rational \(c\) within a factor of two of the largest generalized eigenvalue by testing powers of two. Both bounds, and all reading matrices, have polynomial bit length in the written input.

**Proposition.** For every real \(x\) with \(q(x)\le B\), some \(y=J^u x\), \(0\le u<n\), satisfies simultaneously
\[
 \sum_{j=0}^{k-1}\sum_{i=1}^r |r_{ij}y|^2
 \le \frac{k}{n}\sum_{j=0}^{n-1}\sum_{i=1}^r |r_{ij}x|^2
 \le \frac{kcB}{n},\qquad 1\le k\le n.                         \tag{1}
\]
Indeed, put \(a_j=\sum_i|r_{ij}x|^2\), with mean \(\bar a\). Start the cyclic order just after a maximum of the partial sums of \(a_j-\bar a\), allowing the empty partial sum. Every new partial sum is then nonpositive, including prefixes crossing the end since the full sum is zero. Signed wraparound under \(J^n=-I\) preserves the squares. This proves (1).

The linear schedule \(k/n\) is classical. Gama, Nguyen and Regev give its probability \(1/n\) for a uniformly random point on a Euclidean sphere. The marking here certifies a representative for *each particular orbit*, including all ties. The inputs can use arbitrary supplied covectors and their checked metric bound. [Gama, Nguyen and Regev, §5](https://iacr.org/archive/eurocrypt2010/66320257/66320257.pdf)

**Exact search and cost.** Let \(Z\) be the integer reading matrix, ordered by \(j\) then \(i\). Project \(ZL\) to its first \(k\) scalar coordinates. Column Hermite normal form, or the kernel of the first \(k-1\) rows together with one lift, gives the arithmetic progression of allowable next readings for every previously retained prefix. The underlying triangular matrix and its moduli can be precomputed. Enumerate this progression in the exact integer interval permitted by (1), also enforcing the current packet bound on a partially specified packet. At a leaf recover \(x=Z^{-1}z\), verify integrality, \(x\ne0\), and \(q(x)\le B\). Generate and deduplicate the signed \(J\)-rotations to list the full ball if requested. The time is polynomial in written bit length per visited scalar prefix, including an empty next interval. All intermediate readings have absolute value at most \(\sqrt{cB}\). The cuts retain at least one representative of each lattice orbit by (1).

One can instead run this procedure with integer reading-energy budgets \(E=1,2,4,\ldots\), using \(kE/n\) in (1) and computing the true cost of every leaf. Once an incumbent \(x\ne 0\) satisfies \(c q(x)\le E\), every vector of cost at most \(q(x)\) has a representative within the search just completed. Return the least positive verified cost in that search. The procedure terminates by the first budget \(\ge c\mu\). At scalar depth \(k\), every visited tuple has sum of squares at most \(E\), hence integer \(\ell^1\) norm at most \(E\). At most \((2D+1)^E\) such tuples occur per depth by representing them by \(E\) signed unit steps or zero steps. This gives the deterministic bound
\[
 (2D+1)^{O(1+c\mu)}\,\operatorname{poly}(\text{written bits}).
\]
In particular **\(c\mu=(\log D)^{O(1)}\) suffices for exact quasipolynomial search**. The algorithm can recognize success using only its incumbent, even when \(\mu\) is unknown. This last coarse running-time bound also follows by enumerating a whole reading-energy ball. The cycle argument supplies the extra valid cuts throughout the tree.

For example, in the coefficient metric of any given full sublattice of the dyadic ring stable under the signed shift, the constant-coefficient covector has \(A=G\) on the lattice, including in a nonorthogonal lattice basis. If its index is \(P<\binom{n}{u}\), two distinct zero-one coefficient words of weight \(u\) coincide modulo the lattice. Their nonzero difference has squared norm at most \(2u\). Hence the complete first shell is computable classically in \(n^{O(u)}\) times a polynomial in the input size. In particular an index with \(\log P=(\log n)^{O(1)}\) permits polylogarithmic \(u\) for all sufficiently large \(n\). This example assumes that the coefficient functional or the chart yielding it is available.

### A classical case with the coefficient chart hidden

In unary rank the small-index example also has a chart-free version. Suppose \((G,J)\) is marked-isometric, up to an unknown rational squared scale, to the coefficient metric of a fractional ideal \(\mathfrak u/\mathfrak v\), where the integral numerator and denominator have norm at most \(H\). One exact shortest vector can be recovered in deterministic \(\operatorname{poly}(H,n,\text{written bits})\) time. For \(H=\exp(O(\log^2 n))\), this is \(n^{O(\log n)}\operatorname{poly}(\text{written bits})\). The corresponding published-in-the-repository hidden-window corollary handles nonconstant well-conditioned metrics with a quantum filtration. Here the constant coefficient metric permits classical cube recognition. [Hidden-window corollary and enumeration of ideals](../../../manuscripts/dyadic-decoding/hidden-window.tex)

In any rational cyclic chart the input becomes a fractional ideal \(I\) with its original metric. Enumerate all coprime numerator-denominator pairs of norm at most \(H\). Scanning rational primes through \(H\), deterministic finite-field factoring polynomial in the characteristic, and enumerating prime-ideal products in nondecreasing order requires polynomial work in \(H,n\). One elementary count is that for each \(h\), at most \(h\) ideals have norm \(h\). For each odd \(p\mid h\) all prime ideals over \(p\) have residue degree \(f\), and their number is at most \(n<p^f\) since the residue field contains a primitive \(2n\)-th root. An ideal of norm \(p^{af}\) therefore has at most \(n^a\le p^{af}\) choices, even counting ordered factorizations. There is only one prime over two. Multiplying proves the count.

For each candidate \(J_0=\mathfrak u/\mathfrak v\), compute \(M=I J_0^{-1}\) and its original rational Gram matrix \(G_M\) in an integral basis. If \(M\) is a scaled marked cube its squared scale is \(c=(\det G_M)^{1/n}\). Test the rational root exactly, then test integrality of \(nG_M/c\) and marked isometry to the standard trace lattice. Lenstra–Silverberg's deterministic algorithm returns a generator \(a\) realizing the isometry when it exists. The factor \(n\) converts the normalized coefficient metric to their standard trace metric. A successful test identifies the original input with \(aJ_0\) and gives its true cost as \(c q_0\) in \(J_0\). If the asserted promise holds, its pair passes the test. [Lenstra and Silverberg, Theorem 1.5](https://doi.org/10.1137/17M115390X)

For one shortest vector in that chart, enumerate the \(\mathrm N\mathfrak v\) cosets of \(\mathfrak u\) in \(J_0\). Write a vector in each as \(b+z\), with \(b\) its rational representative and \(z\in\mathfrak u\subseteq R\). In coefficient order keep a table indexed by the partial residue of \(z\) in \(R/\mathfrak u\) and one bit indicating that some physical coefficient \(b_i+z_i\) is nonzero. For each coordinate try the at most \(2H+1\) integer digits \(z_i\) with \(|b_i+z_i|\le H\), adding the squared cost. At the end require residue zero and the nonzero bit. The incumbent \((\mathrm N\mathfrak u)\cdot1\in\mathfrak u\) has coefficient length at most \(H\), so every global optimum occurs. Minimum comparisons and one backpointer per state give a verified source vector in the claimed cost, even when some cosets have no word in the coordinate bounds. One may double an unknown \(H\) until a marked cube test succeeds. A success for any candidate yields an exact solution.

The same chart gives exact CVP for an arbitrary rational target \(t\). Replace each digit cost by \((b_i+z_i-t_i)^2\) and drop the nonzero bit. A closest point within a coset satisfies \(|b_i+z_i-t_i|\le\mathrm N\mathfrak u/2\) in every coordinate since a single coordinate can be changed by \(\mathrm N\mathfrak u\) while remaining in that coset. This leaves at most \(H+1\) digits per coordinate, regardless of the target height.

## Actual projected-prefix count under a real-ball covering

All volumes, duals, and orthogonal complements below use the physical inner product \(G\). Write \(\lambda^\#=\lambda_1(L^\#)\) for the *length* of a shortest dual vector and \(v_j=\pi^{j/2}/\Gamma(1+j/2)\). Let \(K_a\subseteq B_R\) be finitely many origin-symmetric convex regions. For each \(a\), take at most \(h\) physical isometric copies, and suppose their union over all \(a\) covers the real radius-\(R\) ball. Let \(P_a\) be orthogonal projection to a \(k\)-plane \(W_a\) with \(W_a^\perp\) spanned by lattice vectors. Each region may use a different basis, flag, or plane.

**Theorem.** For \(1\le k<D\),
\[
 \sum_a \#\bigl(P_a L\cap P_a K_a\bigr)
 \ \ge\ \frac{1}{h}\left(\frac{R\lambda^\#}{4}\right)^k
              \frac{v_k v_D}{v_{D-k}}.                            \tag{2}
\]
When \(k,D\) are even, the right-hand side is at least
\[
 h^{-1}\left(\sqrt{\frac{\pi}{2}}\,
               \frac{R\lambda^\#}{\sqrt{kD}}\right)^k.             \tag{3}
\]

*Proof.* Every fiber of \(K_a\) has \((D-k)\)-volume at most \(v_{D-k}R^{D-k}\). Integration over \(W_a\), followed by the covering assumption, gives
\[
 \sum_a \operatorname{vol}_k(P_aK_a)
 \ge \frac{v_D R^k}{h\,v_{D-k}} .
\]
For a full lattice \(\Gamma\) in \(W_a\) and symmetric convex \(C\subseteq W_a\), some translate of \(C/2\) contains at least \(2^{-k}\operatorname{vol}_k(C)/\det\Gamma\) lattice points by averaging translates over the torus. Subtract one of those points from all of them to get as many distinct points in \(\Gamma\cap C\). Use \(\Gamma=P_aL\), a lattice by the hypothesis on the kernel. Its dual in \(W_a\) is \(L^\#\cap W_a\), since pairing with a projected vector equals pairing with the original for a functional in \(W_a\). Packing disjoint open balls of radius \(\lambda^\#/2\) in this dual gives
\[
 \frac1{\det(P_aL)}=\det(L^\#\cap W_a)\ge v_k(\lambda^\#/2)^k .
\]
Multiplication proves (2). For even \(D,k\), \(v_D/v_{D-k}\ge (2\pi/D)^{k/2}\) by the factorial product, and \(v_k\ge(2/\sqrt{k})^k\) by the inscribed cube. This gives (3).

**Nonorthogonal rational readings.** If a prefix is literally \(z=Tx\) for a full-row-rank rational \(k\times D\) matrix, give its image coordinates the Gram matrix
\[
 G_T=(T G^{-1}T^\mathsf{T})^{-1}.
\]
Indeed the minimum-norm real lift of \(z\) is \(G^{-1}T^\mathsf{T}G_T z\), with squared norm \(z^\mathsf{T}G_Tz\). Thus the measured prefix is isometric to projection onto \((\ker T)^{\perp_G}\). Rationality makes \(\ker T\) spanned by lattice vectors. This derivation handles arbitrary row rescalings or shears, including a one-dimensional reading with metric \(1/(TG^{-1}T^\mathsf{T})\).

**Which nodes are charged.** At a visited depth, every point in \(P_a L\cap P_aK_a\) is a different lattice prefix with a real completion in \(K_a\). Its shorter prefixes also admit real completions. Every enumeration that materializes all such prefixes pays (2) in total at that depth. The projection of a lattice point and the real completion may be different lifts. Additional arithmetic tests can exploit this distinction. The region given by (1) intersected with \(B_R\), with \(B=R^2\), meets the hypotheses using \(h=n\). One can test its linear schedule even when \(L\) has first been reduced in an unrelated basis.

**Last empty integer grade.** On the canonical selfdual unary controls with \(\mu\ge\alpha D\), \(0<\alpha\le1\) fixed, take \(R=\sqrt{\mu-1}\). Then \(\lambda^\#=\sqrt{\mu}\) and \(R\lambda^\#\ge \alpha D/\sqrt2\) for \(\mu\ge2\). At every even \(k\) between \(\alpha^2D/32\) and \(\alpha^2D/16\), (3) is at least \((2\sqrt{\pi})^k/h\). For \(h\) polynomial or quasipolynomial in \(D\) this is exponential in \(D\). A search with block widths \(o(D)\) also visits a depth in this interval. At odd depths with even \(D\), use \(v_D/v_{D-k}\ge(2\pi/(D+1))^{k/2}\) instead. The product of the \((k-1)/2\) integer steps and one half-step obeys this bound by \(\Gamma(x+1/2)/\Gamma(x)\le\sqrt{x}\), from log convexity. Replacing \(D\) by \(D+1\) inside the square root of (3) still gives \(\exp(\Omega_\alpha(D))/h\). The linear-minimum selfdual instances can have polynomial written size. [Class-density and minimum theorem](../../IDEAL_CLASS_MINIMUM.md)

This is a lower bound on individual projected-prefix visits. At the indicated grade the actual lattice ball consists only of zero. Covering only its lattice points or only minimum-bearing directions has no corresponding real-volume implication. Directly pricing subtrees, testing ideal constraints, or certifying the minimum by another arithmetic argument falls outside (2). The unpruned ball, earlier convex exclusion certificates, and split-prime projections have separate bounds. Cylinder-pruning literature also studies costs under a specified success-probability model. [Convex-certificate and unpruned enumeration bounds](CONVEX_CERTIFICATE_COST.md) · [Earlier split-prime projection bounds](../../../manuscripts/dyadic-decoding/projection-enumeration.tex) · [Aono, Nguyen, Seito and Shikata](https://eprint.iacr.org/2018/586.pdf)
