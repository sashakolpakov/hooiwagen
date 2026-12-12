# Arithmetic folds after zero-rounded block switches

Fix \(R=\mathbb Z[X]/(X^n+1)\), with ordinary squared coefficient cost \(q\). Let \(P=\ker\sigma\) at an odd split prime \(p\), with nonzero minimum \(\mu\). At a rounded overflow suppose \(w_1,\ldots,w_s\) are nonzero attained zero-rounded block directions. The blocks are disjoint, and each \(w_i\) is ternary with \(q(w_i)\le\ell\). This holds for the half-differences used in the dense cube construction. Put
\[
 \Lambda=\bigoplus_i\mathbb Z w_i,\qquad r_i=\sigma(w_i),\qquad W=\mathbb R\Lambda .
\]
Each \(w_i\) has a unit coordinate and the supports are disjoint, so \(\Lambda=W\cap R\). The block metric in these coordinates is diagonal with entries \(q(w_i)\). We study verified source changes rather than a fit measured on the unchanged cube. [Attained block cubes](SCHUR_DIFFERENCE_CUBE_LIMIT.md)

## Exact isometries and orthogonal splits on a coprime cell

Let \(K\subseteq\Lambda\) be the full-rank direction lattice of a written joint congruence cell, of index \(J\) coprime to \(p\). It surjects onto \(\Lambda/p\Lambda\) because \(J\Lambda\subseteq K\). The reduction of \(K\cap P\) is the whole kernel of \(r\). In fact a modular kernel point can first be lifted into \(K\), and its native equation then already holds. Thus a linear transformation that is integral at \(p\) and maps \(K\cap P\) into \(P\) must satisfy
\[
                             rT=c\,r\pmod p .
\]
This conclusion also holds for differences of a native-preserving map on a nonempty affine cell. It does not assume that the coefficients of \(T\) were chosen independently of the prime.

Every integral isometry of the rectangular block metric is a signed permutation among equal-weight coordinates. The smallest coordinate weight identifies its axes as the entire shortest shell of that weighted \(\mathbb Z^s\); their orthogonal complement is invariant. Repeat through the distinct weights. Assume \(2\ell<\mu\), so the \(r_i\)'s are nonzero and pairwise distinct up to sign. A preservation condition \(rT=cr\) for a signed permutation uniquely specifies it from \(c\) in the stabilizer of \(\{\pm r_i\}\). This stabilizer has order at most \(2s\) by its free multiplication action on nonzero labels. A pure block sign flip is possible only for the common sign. Thus orbit representatives under genuine integral block isometries keep at least a fraction \(1/(2s)\) of any invariant cube, even if the isometry test was made on a small-index coprime cell. On the full original lattice the same argument gives precisely the signed cyclic shifts, since the signed unit labels form \(\langle\omega\rangle\).

There is also a positive test. Let \(E:W\to W\) be a written orthogonal idempotent with rational coefficients and denominator \(M\) coprime to \(p\). Check \(E(K\cap P)\subseteq P\) by HNF. For \(x\in K\), both \(pEx\) and \(MEx\) are integral, hence \(Ex\in\Lambda\). Then \(rE=cr\) and \(E^2=E\) give \(c=0\) or \(1\). Both components of a native word in the homogeneous cell are integral native, and their squared norms add. Any original global minimum in the cell therefore lies entirely in one component. This gives two genuine preserving cuts when the proposed decomposition passes. The cuts preserve original existence through a cap, since a nonzero original component is no longer than their sum. They may move the word outside the old physical chart, which is harmless for finding an original shortest word.

The denominator condition follows from preservation itself when \(D=\operatorname{diag}(q(w_i))\) is invertible modulo \(p\) and \(rD^{-1}r^{\mathsf T}\ne0\) modulo \(p\). Work over \(\mathbb Z_{(p)}\), where \(K\) becomes \(\Lambda\). For an integral lift \(\widetilde r\) of the native row take \(v=D^{-1}\widetilde r^{\mathsf T}\), whose squared length is a local unit. Then \(\Lambda=\mathbb Z_{(p)}v\oplus C\) with \(C\) unimodular and \(v^\perp=C\), while the native sublattice is \(p\mathbb Z_{(p)}v\oplus C\). If \(E\) preserves this sublattice, the \(v\)-component of \(Ec\) lies in \(p\mathbb Z_{(p)}v\) for \(c\in C\), and applying preservation to \(pv\) makes the \(v\)-component of \(Ev\) integral. Self-adjointness gives \(\langle Ev,c\rangle=\langle v,Ec\rangle\in p\mathbb Z_{(p)}\), so the \(C\)-component of \(Ev\) is integral as well. On the consecutive monomial block of length \(0<s<n\) starting at \(a\), the test value is
\[
                       \omega^{2a}\frac{1-\omega^{2s}}{1-\omega^2}\ne0 .
\]
Thus the index bound below applies to every rational orthogonal projector on that proper span that preserves the native sublattice.

The native side \(F\), equal to \(E\) or \(I-E\) with \(rF=0\), has all integral columns \(MFw_i\) in \(P\). If \(M^2\ell<\mu\), it is zero. In general, if its rank is \(a\) and it is nonzero on \(t\) block axes, normalizing those axes and summing projection squared lengths gives
\[
                             t\mu\le M^2\ell\,a.
\]
This limits small-denominator wide averaging, even before pricing any new physical source.

There is a separate joint-index bound when denominators themselves are large. Put \(A=\Lambda\cap\operatorname{im}F\) and \(C=\Lambda\cap\ker F\). Since \(FK\) and \((I-F)K\) are integral, \(K\subseteq A\oplus C\), so \(J_0=[\Lambda:A\oplus C]\le J\). The quotient \(F\Lambda/A\) has size \(J_0\) by projection. Because \(rF=0\), every \(a_0\in A\) is native: \(r a_0=r F a_0=0\bmod p\). Choose \(a\) independent projected block axes of norm at most \(\sqrt\ell\). Their lattice bounds the covolume of \(F\Lambda\) above by \(\ell^{a/2}\), so \(\det A\le J\ell^{a/2}\). The elementary Minkowski bound, using the cube inside the \(a\)-dimensional ball, yields
\[
                   J\ \ge\ \left(\frac{\mu}{a\ell}\right)^{a/2}.
\]
For the actual empty zero-rounded cube with \(s\ell<\mu/2\), the right side is at least \(2^{a/2}\). A joint quasipolynomial-state residue cell therefore cannot realize a balanced orthogonal split of its block span. A written narrow side or a smaller affine span can still pass the preserving test.

## Contracting cyclotomic scalars need large integrality index

Let \(K_0=\mathbb Q(\zeta_{2n})\) and let \(F_0=K_0^+\) have degree \(m=n/2\). For \(g\in K_0^*\), its denominator ideal is \(D(g)=(R:g)=\{x\in R:gx\in R\}\). Suppose \(|\tau g|<1\) at every embedding. Then \(h=g\bar g\) and \(1-h\) are strictly positive at every real embedding of \(F_0\). They have the same denominator ideal \(D_h\) in \(F_0\), since a negative valuation remains the same after subtracting from one. Their positive rational norms are each at least \(1/N(D_h)\). Superadditivity of the geometric mean on positive vectors gives
\[
  1\ge N(h)^{1/m}+N(1-h)^{1/m}\ge 2N(D_h)^{-1/m}.
\]
The denominator of \(h\) in \(K_0\) divides \(D(g)\overline{D(g)}\), and its norm is \(N(D_h)^2\) by ideal extension. Consequently
\[
                              [R:D(g)]\ge 2^{n/2}.                 \tag{1}
\]

Suppose a proposed map \(x\mapsto gx-a\) takes every native lattice point in a nonempty affine cell \(x_0+K\) into \(P\), with \(K\subseteq R\) of index \(J\) coprime to \(p\). Differences give \(g(K\cap P)\subseteq P\). Since \(JP\subseteq K\cap P\), ideal cancellation gives \(Jg\in R\). For \(x\in K\) we also have \(pgx\in R\); Bézout in \(p,J\) gives \(gx\in R\). Thus \(K\subseteq D(g)\) and the cell index pays (1). This applies to different offsets on different written cells. It requires arithmetic preservation on the affine lattice, rather than solely on a bounded set whose native points are not yet known.

For \(k\) nonzero multipliers preserving the same cell, let \(D=\bigcap_j D(g_j)\). If \(\sum_j|\tau g_j|^2<k\) at every embedding, the positive \(h_j=g_j\bar g_j\) and \(k-\sum_j h_j\) have common denominator ideal in \(F_0\) of norm at most \(N(D)\). This follows by extending to \(K_0\) and comparing with \(D\overline D\). Applying the geometric-mean inequality to all \(k+1\) positive terms gives
\[
                J\ge N(D)\ge(1+1/k)^m .
\]
For a uniform relative margin \(\sum_j|\tau g_j|^2\le k(1-\epsilon)\) one also has \(J\ge(1-\epsilon)^{-m}\) from the first \(k\) terms alone. In the full directional span, a quadratic certificate of a strict collective contraction must pass these spectral conditions by testing its homogeneous directions. Arbitrary affine repair shifts cannot change that necessary test.

## A sharper dyadic calculation on proper block spans

Write \(\varpi=1-X\), so \((2)=(\varpi)^n\) up to a unit. If \(g\in R[1/2]\) is nonzero with dyadic pole order \(d<n/2\), then \(q(g)\ge1\). For \(d=0\) this follows from integrality. If \(0<d<n/2\), \(2g\in R\), and \(q(g)<1\) would give \(q(2g)<4\). Its nonzero coefficients are then signs. Modulo two it is nonzero and divisible by \(1+X\), hence has even positive support, necessarily two. A binary binomial \(X^a+X^b\) with \(a\ne b\bmod n\) has \((1+X)\)-valuation \(2^{v_2(a-b)}\le n/2\). This contradicts the actual valuation \(n-d\). At the first possible pole \(d=n/2\), every case with \(q(g)<1\) has \(q(g)=1/2\) and consists of a signed root times \(1/(1+i)\) or \(1/(1-i)\).

In particular a strict contraction on a proper real span containing a physical monomial already needs pole order \(n/2\). The same holds for a strict sum of any number of nonzero dyadic repairs if the sum is tested on that monomial, since \(q(gX^i)=q(g)\). This argument uses only the original coefficient energy. A separate fixed auxiliary odd prime whose residue degree is \(f\) gives a trivial domain cost at least its \(f\)-th power at the first nontrivial pole.

The domain cost can be seen on certain **actual proper cube spans**. At rounded scale one choose \(s\ge2\) consecutive physical unit positions, crossing a chosen bridge, and all their signs, with \(s<\mu\). It is a zero-rounded product chart of exact grade \(s\). Write \(\Lambda_s\) for their integer monomial span. Suppose multiplication by \(g\) preserves native differences on a full-rank direction cell \(K\subseteq\Lambda_s\) of index \(J\) coprime to \(p\). For the starting monomial \(X^a\), the vectors \(JpX^a\) and \(J(X-\widetilde\omega)X^a\) belong to \(K\cap P\). The first has valuation one at the native prime. The second is a unit at every other prime over \(p\), since all roots are distinct and \(\widetilde\omega\) is the fixed integer lift of the native root. Thus \(g\) is integral at every place over \(p\). For \(x\in K\), \(pgx\in R\) as above, so \(gx\in R\). This proves \(K\subseteq D(g)\) without requiring that the direction span be the whole ring.

The quotient \(R/D(g)\) is the sum of the images of at most \(\lceil n/s\rceil\) translates of a consecutive monomial block of length \(s\), including a possible final shorter block. Since \(D(g)\) is an ideal, all full-block image sizes are the same. Their product bounds the size of the whole quotient. Thus
\[
                  J^{\lceil n/s\rceil}\ \ge\ [R:D(g)] .
\]
Combining this with (1) or with the dyadic pole bound gives \(J\ge2^{n/(2\lceil n/s\rceil)}\ge2^{s/4}\). The dyadic case requires only a proper-span strict contraction, or a strict sum of dyadic repairs, tested on one unit direction. The argument applies to consecutive monomials at scale one, rather than to every arbitrary block cube at later scales.

## A low-rank affine fold on a computed source

Suppose the chart has an input-computed affine hull \(x_0+\Gamma\) of native points containing its true candidates. Choose a written rational subspace and its metric orthogonal projection \(E\). Check \(E\Gamma\subseteq P\) by exact integer arithmetic. Put \(C=Ex_0+E\Gamma\), and find \(c_*\in C\) closest to zero in dimension \(\operatorname{rank}(E\Gamma)\), retaining its affine offset.

For every \(f\) in the chart, the replacement \(f'=f-Ef+c_*\) is integral native because \(Ef-c_*\in E\Gamma\). Orthogonality gives \(q(f')\le q(f)\). If \(f'=0\) for a nonzero \(f\), then \(c_*=0\) and \(f\in E\Gamma\); the short word can be found by low-dimensional SVP there. For all other \(f\), the replacement is in the single known affine lattice
\[
                      x_0-Ex_0+c_*+(I-E)\Gamma.
\]
When the projection subspace is inside \(\operatorname{span}_{\mathbb Q}\Gamma\), this lowers the direction rank by \(\operatorname{rank}(E\Gamma)\). The replacement preserves existence of a nonzero original native word at every cap. It can move a word outside a prior chart's nonlinear guards.

To keep all original minimum words inside a chart with such guards, retain only the named sections \(Ef=c\) for every closest \(c\in C\), plus the pure projected case \(f\in E\Gamma\) when \(c_*=0\). Indeed any other projected component would admit a strictly shorter nonzero native replacement. The full list contains at most \(2^{\operatorname{rank}(E\Gamma)}\) points. Two distinct closest points of the same parity modulo \(2E\Gamma\) would have a strictly closer midpoint in \(C\). One CVP per parity class recovers the list. In rank one it suffices to compare the nearest positive and negative progression values, or use zero when it occurs. These tests are independent of the unknown energy and only require the arithmetic check on the written affine hull.

The same test can be run on every written zero-rounded block axis after a genuine reduction of the affine hull. If \(w_i\) is primitive with \(\sigma(w_i)\ne0\), the condition on that line is that all projection coefficients of the direction lattice be multiples of \(p\). This is one gcd computed on its basis. At coefficient height below half that spacing, an exact candidate value is already unique if it exists. The full-rank cube obstruction above explains why the condition need not hold merely after a coprime modular slice.

## Finite checks

The replay uses an exact first-overflow graph on a native \(n=64\) input. Its 24-site consecutive span contributes \(2^{24}\) actual sign paths at \(Q=1\), and the grade is certified empty by the norm. The stabilizer is exactly the two common signs. For the dyadic contraction \(g=1/(1+i)\) the integrality domain on that span has index \(2^{24}\), and independent enumeration in degree 16 verifies the first possible half-denominator pole.

At \(n=8,p=337,\omega=191\), the written anchor \(w=(-2,-1,-1,-1,0,0,0,0)\) is native and \(q(w)=7\). On \(\langle f,w\rangle=1\bmod7\), the projection condition holds. The closest projected value is the reading 1, and exhaustive original enumeration finds all four cell minima there at energy 6. The same affine cell also contains longer native words at reading 8, where the replacement changes the original word. [Finite replay](../code/experiments/zero_rounded_arithmetic_folds.py)
