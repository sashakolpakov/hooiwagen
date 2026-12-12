# Exact SVP on inputs remaining indecomposable through a prescribed index

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(F=K^+\), \(E=\mathbb Q(\zeta_{2n}^2)\), and \(n\ge4\) be dyadic. Write \(\tau\zeta_{2n}=-\zeta_{2n}\). The input is any rank-\(r\) marked lattice \((L,G,J)\), an integer \(X\ge1\) in binary, and an optional rational cap \(B\). The integral module can be nonfree. All lengths below are squared lengths.

**Reduction.** In deterministic polynomial time in the written input length and \(\log(2X)\), one can change the Gram while preserving the integer coordinates, module, mark, degree and rank. Every new shortest vector is an original shortest vector. One division and rounding down recover the original minimum from the new minimum. The new Gram has the following properties.

1. Every full \(R\)-stable lattice \(S\) in the original rational space with both \([L:L\cap S]\le X\) and \([S:L\cap S]\le X\) is ordinarily orthogonally indecomposable in the new metric.
2. At arbitrary index, every commensurable \(R\)-stable lattice has a \(J\)-fixed ordinary indecomposable component of dimension at least \(n\). In rank one it is the whole lattice.
3. Every nonzero original word through \(B\) spans a \(K\)-line on which **no** full \(R\)-lattice at any index has an ordinary orthogonal splitting. In any \(R\)-stable sublattice of \(L\) that retains a new minimum, that very word lies in a \(J\)-fixed ordinary indecomposable component.

Thus first-vector and first-value SVP on these inputs are polynomially equivalent to the unrestricted marked problems, also at fixed rank. One may choose \(X=2^{n^2}\), for example. The conclusion concerns the original scalar marking. The construction can break ties between original minimizers. At \(n\le2\) and fixed rank the ordinary dimension is bounded, so exact ordinary SVP suffices.

## A reading that separates zero throughout a known cap

Set \(B_0\ge1\) to the maximum of one, the supplied cap and all squared written basis lengths. Use the larger guard \(B_* = 2X^4 B_0\). Choose a rational \(K\)-basis by adjoining \(J\)-orbits of rational vectors until they span, then multiply the coordinate maps by a common positive integer so that \(L\subset R^r\). Let \(H\) be the Hermitian matrix in that chart giving \(q_G(x)=\operatorname{av}_K(x^\dagger H x)\), with normalized trace. Its entries follow by the field trace pairing from the written Gram on scalar translates. The chart maps have polynomial bit height and require no integral field basis for \(L\).

For each ordinary coefficient functional \(b\) of the chart in the written coordinates, \(|b x|^2\le B_*\, bG^{-1}b^{\mathsf T}\) on the guard. Compute an integer \(C\ge1\) bounding these absolute values. With \(D=2C+2\) put \(f=(1,D,\ldots,D^{r-1})\). If \(fx=0\) through the guard, successive reductions of each ordinary coefficient modulo \(D\) force every digit to vanish. For any nonzero guarded word \(x\), \(fx\) is an algebraic integer and
\[
  1\le |N_{K/\mathbb Q}(fx)|\le T,\qquad T=\left(n C\sum_{j=0}^{r-1}D^j\right)^n.
\]
Only the bit length of \(T\) enters the price. The scalar \(\gamma=f\,\operatorname{adj}(H)f^\dagger\in F\) is totally positive.

## A perturbation at one odd prime

Choose \(p\equiv-1\bmod 2n\) avoiding denominators of \(H,\gamma\) and the numerator ideal of \(\gamma\). Clearing denominators and taking a norm gives a positive integer \(M\) of polynomial bit length whose prime factors cover all forbidden primes. Put \(k=1+\lceil\log_2(2M)\rceil\) and choose a power of two \(Q\) with \(2nk\le Q<4nk\). The \(k\) distinct odd progressions \(2nj-1\bmod Q,\ 1\le j\le k\), have distinct least primes of size \(Q^{O(1)}\) by Linnik's theorem. At least one avoids \(M\), and scanning candidate integers succeeds in polynomial time. This is the earlier reciprocal-prime selection and single-site trace construction. [Earlier construction](../../UNIMODULAR_SHORTEST_ORBIT_OBSTRUCTION.md) · [Least-prime bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/150/1/83078/on-the-least-prime-in-an-arithmetic-progression-and-estimates-for-the-zeros-of-dirichlet-l-functions)

Put \(s=\zeta_{2n}+\zeta_{2n}^{-1}\). The prime splits completely in \(F\) and each place is inert in \(K/F\). Modulo \(p\), the values of \(s\) are the distinct inverse-pair traces of primitive \(2n\)-th roots in \(\mathbb F_{p^2}\). Choose one place \(P\) and trace \(a\). Its trace at \(\tau P\) is \(-a\ne a\), since a vanishing trace would force root order four. Take \(c>2\) with \(c\equiv-a\bmod p\). One of \(c,c+p\) yields \(v_P(c+s)=1\), selectable by checking \(p^2\nmid N_F(c+s)\), since every other place has nonzero residue. The resulting \(\delta=c+s\) is totally positive with valuations \(1,0\) at \(P,\tau P\).

Choose an integer \(a_0>1+2\log_2 T\) and an integer \(N>0\) divisible by \(p^{a_0}\). The new Hermitian and ordinary matrices are
\[
 H'=NH+\delta f^\dagger f,\qquad G'=NG+G_{\delta,f},
\]
where \(G_{\delta,f}\) gives \(\operatorname{av}_K(\delta|fx|^2)\). Choose a rational grid \(\Delta>0\) containing all original energies in \(\Delta\mathbb Z\). With \(C_1=\operatorname{tr}(G^{-1}G_{\delta,f})\), take \(N>C_1\) and \(N\Delta>B_0 C_1\). The relative largest eigenvalue of the positive semidefinite perturbation is at most \(C_1\). A source minimizer costs strictly less than \(N(\mu+\Delta)\) in the new metric, whereas every higher source grade costs at least this much. Hence \(\mu=\Delta\lfloor\mu'/(N\Delta)\rfloor\), and every new minimizer decodes identically. A uniform positive integer scaling clears denominators if required. Undo this explicit scaling before reading the grade. Rational scaling shifts both site valuations equally. All parameters and matrices have polynomial bit length, including when \(X,B\) are large binary inputs.

## A single fixed component for all short projections

At the two designated places, \(fx\) has valuation between zero and \(\log_2 T\) for every nonzero guarded \(x\). Since \(x^\dagger Hx\) is integral there, the valued terms in \(x^\dagger H'x=N x^\dagger Hx+\delta |fx|^2\) have distinct valuations, with the second strictly smaller. The valuations of \(x^\dagger H'x\) thus have opposite parities at \(P,\tau P\). Multiplying by \(t\bar t\), with any \(t\in K^\times\), preserves the mismatch since both places are inert. Every element of \(E^+\) has equal valuations at these places. Consequently no nonzero member of \(Kx\) has Hermitian value in \(E^+\). In addition **every pair** of nonzero guarded words \(x,y\) satisfies
\[
       x^\dagger H'y=N x^\dagger Hy+\delta\overline{fx}\,fy\ne0.
\]
Indeed at \(P\) the second summand has valuation at most \(1+2\log_2 T\), strictly below the first. This statement concerns the full Hermitian pairing, whose rational trace may vanish.

On any marked comparison lattice \(J\) permutes the finest ordinary orthogonal summands. The orbit lengths divide \(n\). For a rational vector \(w\) in a component of orbit length \(\ell>1\), \(\langle w,J^j w\rangle_{G'}=0\) whenever \(\ell\nmid j\). These pairings are the signed power coefficients of \(w^\dagger H'w\). Its value is therefore in \(\mathbb Q(\zeta_{2n}^\ell)^+\subseteq E^+\). No nonzero guarded vector can lie in such a component. On a \(K\)-line the rational marking is irreducible, so any nontrivial ordinary decomposition of a full stable lattice there would give a transitive orbit of length greater than one. Applying the same argument to any nonzero rational word on that component contradicts the site test on \(Kx\). In particular, a new minimizer retained by a sublattice of \(L\) stays shortest there and must occupy just one ordinary component. It is guarded and that component must be \(J\)-fixed. [Ordinary decomposition and the marking](../../INDECOMPOSABLE_REDUCTION.md)

Now let \(S\) have two-sided indices \(a=[L:L\cap S]\le X,\ b=[S:L\cap S]\le X\). For each written basis vector \(u_i\) of \(L\), decompose \(a u_i\in S\) into its ordinary indecomposable components \(z\in S\). Each \(b z\) lies in \(L\), and
\[
  q_G(bz)\le b^2 q_{G'}(z)/N
    \le a^2b^2 q_{G'}(u_i)/N
    \le 2X^4 B_0 .
\]
Here the pre-clearing \(G'\) is used. Every nonzero \(bz\) is therefore guarded and lies in a fixed component. Distinct fixed components are orthogonal for the entire Hermitian form because they remain orthogonal under every \(J\)-translate. The nonzero-pairing test precludes two distinct components from contributing among **all** these projections. The \(a u_i\) span the full rational space, so \(S\) has exactly one component. No commensurable lattices or capped words are enumerated in this argument.

## A determinant obstruction independent of index

At arbitrary index the determinant identity gives
\[
             \det H'=N^{r-1}(N\det H+\delta\gamma).
\]
The parenthesis has valuations \(1,0\) at \(P,\tau P\) since \(\gamma\) is a unit there. The rational factor shifts the valuations equally. A \(K\)-basis change multiplies the determinant by a norm, preserving the parity mismatch. If all ordinary component orbits of a marked comparison lattice were even, grouping their even-indexed members would give an \(E\)-subspace \(W\) with an ordinary orthogonal decomposition \(K^r=W\perp JW\). An \(E\)-basis of \(W\) is a \(K\)-basis of \(K^r\) since \(W\) and \(\zeta_{2n} W\) are complementary. The Hermitian entries in this basis lie in \(E\), as all odd scalar pairings vanish by \(W\perp JW\) and \(J^2 W=W\). Its determinant is thus in \(E^+\), a contradiction. At least one orbit has length one. This last conclusion alone need not locate a shortest word at higher rank.

The earlier finite-index algorithm prices an exact search when a commensurable marked lattice splits into small ordinary pieces. The reduction above shows that even the *existence of any split* can be excluded throughout a binary prescribed index range while preserving the unrestricted source problem. In contrast, an unmarked rational Gram always admits an orthogonal finite-index sublattice by rational Gram–Schmidt. The proof gives a reduction to an explicit class of inputs; exact search on that class remains open. [Commensurable orthogonal search](../../COMMENSURABLE_ORTHOGONAL_SVP.md) · [Rational tensor descent](RATIONAL_TRACK_RIGIDITY_UNDER_RESTRICTION.md) · [Local test at unlimited index in rank one](SMALL_INDEX_ORTHOGONAL_SUBMODULES.md)

## Exact arithmetic check

For \(n=4,r=2\), a finite check used \(H=\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)\), \(f=(1,15)\), \(\delta=3+\sqrt2\) and \(N=7^8\). Among all 128 nonzero source words through grade two, 96 gave valuation pair \((1,0)\) and 32 gave \((3,2)\). The determinant was \(N(N+421\delta)\), with valuations \((9,8)\). The new minimum \(5{,}765{,}389\) floors to the original minimum one after division by \(N\). Eight of the original sixteen signed minima survived. This check uses the concrete valuations on its finite guard; the theorem above uses a uniform sufficient precision bound for every input. [Exact replay](../../../code/research-audits/dyadic-single-row/check_inert_rank_two_perturbation.py)
