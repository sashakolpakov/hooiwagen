# A canonical shortest profile with exponentially many local allocations

Alexander Kolpakov

For every sufficiently large dyadic degree \(n\) there is an integral unimodular unary cyclotomic ideal with its canonical metric such that **every shortest Hermitian profile has exactly \(2^{n/d}\) locally possible allocations at a single rational prime**, for an absolute constant \(d\). Just one of those allocations occurs at that trace on the given ideal. The minimum grows as a positive power of \(n\). The construction also gives a polynomial-time solver for this family from its written Gram and mark.

## A half interval at the split prime

Write \(K_j=\mathbb Q(\zeta_{2j})\), \(R_j=O_{K_j}\), and \(q_j(x)=\operatorname{Tr}_{K_j/\mathbb Q}(x\bar x)/j\), the squared coefficient norm. Fix an absolute constant \(L\) large enough that a prime \(p\equiv1\pmod{2n}\) exists with \(p\le n^L\) for all sufficiently large \(n\). Linnik's theorem suffices and scanning the progression takes polynomial time. Fix a dyadic \(d>4L\), let \(e=n/d\), embed \(K_d\) by \(\zeta_{2d}=\zeta_{2n}^e\), and take any degree-one prime \(Q\mid p\) of \(R_d\). It is distinct from \(\bar Q\). [Prime bound used in the earlier split-fiber construction](SHORTEST_PROFILE_ALLOCATION_DENSITY.md#linear-many-sites-and-a-growing-minimum)

The \(e\) extensions of \(Q\) correspond to evaluations at \(r_j=r_0\delta^j\) in \(\mathbb F_p\), with \(\delta\) of order \(e\). Denote them by \(P_j\) and their conjugates over \(\bar Q\) by \(\bar P_j\), with evaluation roots \(r_j^{-1}\). Set
\[
 A=\prod_{0\le j<e/2}P_j,\qquad I=A/\bar A.
\]
Then \(I\bar I=R_n\). The canonical coefficient dual of an ideal is its inverse conjugate, so \(I\) is integral and unimodular. Locally its exponents are \((1,-1)\) on the chosen pairs and \((0,0)\) elsewhere. In particular
\[
 QR_n\ \subset I\ \subset\ \bar Q^{-1}R_n.
\]

## The whole first shell

Expand \(x=\sum_{k=0}^{e-1}\zeta_{2n}^k x_k\), \(x_k\in K_d\). The power basis gives \(q_n(x)=\sum_k q_d(x_k)\). For \(x\in I\), all \(x_k\) belong to \(\bar Q^{-1}\). Each nonzero one satisfies \(q_d(x_k)\ge p^{-2/d}\) by AM–GM, since \((x_k)\bar Q\) is integral.

Suppose \(x\notin QR_n\). Some \(x_k\) fails membership in \(Q\). Since all \(x_k\in\bar Q^{-1}\), this is witnessed either by a coefficient nonzero modulo \(Q\), or by a coefficient with a pole at \(\bar Q\). In the first case reduce the coefficients modulo \(Q\). The evaluations of this nonzero residue vector on the \(e\) roots \(r_j\) vanish on the first \(e/2\) indices because \(x\in I\). In the second case reduce \(p x_k\) modulo \(\bar Q\), using \(p\) as a local uniformizer. This residue vector is nonzero. Its evaluations on \(r_j^{-1}\) vanish on the last \(e/2\) indices, where \(x\) is integral.

In either case the nonzero evaluation vector is supported in a consecutive half interval, in the cyclic order for the relevant root. Inverse Fourier transformation expresses its \(k\)th coefficient as a nonzero scalar times a fixed nonzero polynomial of degree at most \(e/2-1\) evaluated at \(\delta^{-k}\) or \(\delta^k\). The \(e\) arguments are distinct, so at least \(e/2+1\) coefficients are nonzero. Those same physical blocks \(x_k\) are nonzero. It follows that
\[
 q_n(x)\ge(e/2+1)p^{-2/d}\qquad(x\in I\setminus QR_n).
\]

The degree-\(d\) coefficient ideal \(Q\) has covolume \(p\). Minkowski's cube bound and AM–GM give \(p^{2/d}\le\mu(Q)\le d p^{2/d}\). Since \(p\le n^L\) and \(d>4L\), eventually \(e/2+1>d p^{4/d}\). Every exterior word has cost strictly greater than \(\mu(Q)\). On \(QR_n\) the blocks are independent copies of \(Q\). Therefore the complete shell is
\[
 \mu(I)=\mu(Q),\qquad \operatorname{Min}(I)=\bigcup_{k=0}^{e-1}\zeta_{2n}^k\operatorname{Min}(Q).
\]
In particular \(\mu(I)\ge(2n+1)^{2/d}\), and every shortest profile comes from the fixed-degree base. The earlier interval guard treated free choices on a partial fiber. Here the entire fiber is used, assigning its two complementary intervals to opposite orientations. This makes the metric canonical and the ideal unitary while preserving the Fourier bound. [Earlier guard and local allocation count](SHORTEST_PROFILE_ALLOCATION_DENSITY.md)

## Exactly one of the local choices occurs

For any \(a\in\operatorname{Min}(Q)\),
\[
 p\mid |N_{K_d/\mathbb Q}a|\le q_d(a)^{d/2}\le d^{d/2}p<p^2
\]
for sufficiently large \(n\). Thus \((a)\) has valuation one at \(Q\) and zero at every other prime over \(p\). For \(w=\zeta_{2n}^k a\), the profile \(h=w\bar w=a\bar a\) has valuation one at each of the \(e\) distinct real primes under \(P_j,\bar P_j\). At every other prime above \(p\) it has valuation zero. Locally each of those \(e\) primes splits in \(K_n/K_n^+\) and permits either allocation \((1,0)\) or \((0,1)\) to \(C\) in \(C\bar C=(h)R_n\).

The actual integral cofactor is \(C=(w)I^{-1}\). In the order \((P_j,\bar P_j)\) its exponents are \((0,1)\) on the first half and \((1,0)\) on the second half. This holds for every base minimizer and every rotation, including different words with the same profile. Conversely every realization of a specified shortest \(h\) has precisely that cost and belongs to the shell just proved. Thus independent uniform choices at the \(p\)-sites succeed with probability at most \(2^{-e}\), even when the exact minimizing \(h\) is supplied. This concerns the local allocation list. The matching pattern can be read directly in the construction.

## Recovering a word from the written input

In the displayed chart \(I\cap K_d=Q\): the constant coefficient is required to vanish at \(Q\) by a selected prime, and to be integral at \(\bar Q\) by an unselected prime. HNF and degree-\(d\) exact SVP recover a shortest word.

A scrambled unary input promised to be in the family can also be solved classically in polynomial written cost. A nonzero written basis vector and its mark rotations give a rational power basis by irreducibility. This identifies the written lattice with a fractional ideal \(I'\), with metric \(q_\alpha\); the first Gram row gives the coefficients of \(\alpha\) and the full Gram tests the identification. Scan the polynomial range of \(p\), the evaluation roots \(r_0\), and the order-\(e\) elements \(\delta\). Form each reference \(I_0=A/\bar A\) above and enforce the exact guard. Even enumeration of all field residues is polynomial because \(p\le n^L\). Check total positivity of \(\alpha\) and the ideal identity \(D\bar D=(1/\alpha)R_n\) for \(D=I'/I_0\), rejecting that reference if either fails. Test the fractional ideal \(I'/I_0\) for a generator \(s\) with \(s\bar s=1/\alpha\) by the deterministic Lenstra–Silverberg algorithm. Success certifies \(sI_0=I'\) and preserves every physical length. Solve SVP on the corresponding \(Q\) in fixed degree and transport the resulting word by \(s\). All integers and ideal bases in the scan have polynomial bit length, including the product of \(e/2\) prime ideals of norm \(p\). A complete scan with no isometry certifies absence from this reference family. [Gram and mark conversion](../../SLOPE_IDEAL_DESCENT.md) · [Prescribed generators, Theorem 1.3](https://arxiv.org/abs/1706.07373)
