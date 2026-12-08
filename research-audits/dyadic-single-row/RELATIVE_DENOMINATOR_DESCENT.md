# Certifying a lower-degree shortest vector from the input module

Write \(K_j=\mathbb Q(\zeta_{2j})\), \(R_j=\mathbb Z[\zeta_{2j}]\) for dyadic \(j\), with \(R_1=\mathbb Z\). Let \(m\mid n\), \(m<n\), and let \(L\subset K_n^r\) be a full projective module with positive invariant metric \(q_H(x)=\operatorname{av}(x^\dagger Hx)\), using normalized trace. Compute in the written field coordinates
\[
 U=L\cap K_m^r,\quad U_j=R_jU\ (m\mid j\mid n),\quad
 A=\operatorname{Ann}_{R_n}(L/U_n),\quad \beta=\operatorname{Tr}_{K_n/K_m}(H)/[K_n:K_m].
\]
The relative trace acts entrywise. Set \(W=\log_2 N(A)\) and let \(c\) be the minimum number of \(R_m\)-generators of \(R_n/A\). When \(A=R_n\), both numbers are zero.

**Descent test.** Use \(\delta=1/2\), or \(\delta=1\) if \(H=\beta\). If
\[
 H_\sigma\succeq\delta\beta_\sigma\quad\hbox{at every embedding},\qquad
 W\le\frac{\delta n}{4rm},\qquad c\le\frac{\delta n}{2rm^2},                 \tag{1}
\]
then \(\mu(L,H)=\mu(U,\beta)\). Every shortest vector of the child is a shortest vector of the original input. Equality in the metric test can allow additional ties.

The test and the construction of the child take deterministic polynomial bit time at fixed rank. Integer lattice intersection and HNF compute \(U,U_n,A\). For the annihilator impose \(aL\subseteq U_n\) on \(a\in R_n\) using a written basis of \(L\). The norm comparison reduces to integer powers. The metric test uses the signs of its principal minors at all real places. To find \(c\), compute the pseudo-Smith invariant ideals of \(A\subset R_n=R_m^{n/m}\) in a relative power basis. The number of nonunit ideals is \(c\), since one maximal ideal detects all these nested factors. The pseudo-HNF and pseudo-Smith algorithms have polynomial bit cost in the dyadic presentation. A Gram matrix and scalar action give a rational field chart by linear algebra. The choice of chart can affect whether the test passes. [Number-field normal form algorithms](https://arxiv.org/abs/1612.09428)

## Measuring the denominator

For primes \(P\mid\mathfrak p\) in \(K_n/K_m\) write \(e_P,f_P\) for ramification and residue degree. Local lengths give
\[
 c=\max_{\mathfrak p}\dim_{k(\mathfrak p)}(R_n/A)/\mathfrak p(R_n/A)
   =\max_{\mathfrak p}\sum_{P\mid\mathfrak p}f_P\min(e_P,v_P A).
\]
Every proper ideal divisor \(D\mid A\) satisfies \(\log N(D)\le c\log N(D\cap R_m)\). Indeed, the contracted exponent at \(\mathfrak p\) is \(k=\max_{P\mid\mathfrak p}\lceil v_P D/e_P\rceil\), and \(v_P D\le k\min(e_P,v_P A)\). Sum with weights \(\log N\mathfrak p\). The bound is exact over ideal divisors. At a maximizing fiber take \(v_P D=\min(e_P,v_P A)\) and zero valuations elsewhere.

## Excluding every word outside the extension

For an ordinary lattice let its squared normalized determinant be its covolume to the power \(2/\mathrm{dimension}\). Write \(g\) for the least squared normalized determinant of any nonzero sublattice of \(U\) in metric \(\beta\). The first term of the canonical filtration attains it and has dimension at most \(rm\). Minkowski's cube bound gives
\[
                              \mu(U,\beta)\le rm\,g.                    \tag{2}
\]
The algorithm never needs to compute \(g\).

With the extended metric \(U_j\) is the orthogonal sum of \(j/m\) copies of \(U\). Its least squared normalized determinant is again \(g\). In fact, the covolume of a sublattice of a direct sum is at least the product of the covolumes of its intersection with the first summand and its projection on the second. Decompose along that intersection and project the quotient onto the second summand, which contracts volume. Iterate and use one minimizing sublattice in a single copy for the opposite inequality.

Twisting \(U_j\) by a fractional \(R_j\)-ideal \(B\) multiplies its least squared normalized determinant by \(N_j(B)^{2/j}\). For each \(K_j\)-subspace, its saturated module is multiplied by \(B\), as is seen locally. Its covolume is multiplied by \(N_j(B)^k\) for field rank \(k\). The ordinary first filtration space is scalar-stable by uniqueness and the root-of-unity isometry, before and after the twist. It therefore suffices to minimize over the same set of field subspaces on both sides. Every nonzero element of \(B U_j\) thus costs at least \(gN_j(B)^{2/j}\). [Canonical filtration and scalar-stable subspaces](../../REAL_SLOPE_FILTRATION.md)

Take \(x\in L\setminus U_n\). Its relative denominator \(D=\{a\in R_n:ax\in U_n\}\) divides \(A\). Write \(D_j=D\cap R_j\) and \(W_j=\log_2 N_j(D_j)>0\). In the relative power basis over \(K_j\), set \(e=n/j\) and let \(s\) be the number of blocks of \(x\) outside \(U_j\). The group \(M=(R_n x+U_n)/U_n\) has size \(2^{W_n}\). The subgroup generated over \(R_j\) by \(x+U_n\) has size \(2^{W_j}\) and is supported in those \(s\) blocks. The \(e\) rotations give \(eW_j\le sW_n\). In detail, \(\log_2 |M(T)|\), for \(M(T)\) the subgroup supported on \(T\), is supermodular by the subgroup intersection and sum formula. Its value on \(T\) is at most the sum of full-set chain increments at the positions in \(T\) for a fixed ordering. Sum over the \(e\) rotates of the support. Each nonzero block belongs to \(D_j^{-1}U_j\), so orthogonality gives
\[
 q_\beta(x)\ \ge\ g\,\frac n{W_n}\,\frac{W_j}{j}\,2^{-2W_j/j}.       \tag{3}
\]
The support inequality and tower crossing come from the absolute denominator theorem. Here the base is an arbitrary projective module with its inherited metric. [Absolute denominator inequality](../../SHARP_DENOMINATOR_ENERGY_GAP.md) · [Support bounds on arbitrary-rank extension neighbors](../../ORTHOGONAL_EXTENSION_NEIGHBOR_INDEX.md)

We have \(W_j\le W_{2j}\le2W_j\), as the subgroup generated over \(R_{2j}\) is the sum of two scalar translates of the one over \(R_j\). If \(W_m/m\ge1/2\), then \(W_n/n\le1\) under (1) and some \(W_j/j\) belongs to \([1/2,1]\). Its product with \(2^{-2W_j/j}\) is at least \(1/4\), so (3) gives \(q_\beta(x)\ge gn/(4W)\). If \(W_m/m<1/2\), use \(j=m\) and \(W_n\le cW_m\) to get \(q_\beta(x)>gn/(2mc)\). In either case (1) and (2) imply \(q_H(x)\ge\delta q_\beta(x)\ge\mu(U,\beta)\).

For \(x\in U_n\), two or more nonzero base blocks cost at least \(2\mu(U,\beta)\) under \(q_\beta\). A single nonzero block is a scalar rotation of a base vector, on which \(q_H=q_\beta\) by the relative trace formula. This proves the test, including \(A=R_n\).

## Equality and the cost of the child

The metric threshold is sharp even when the module descends exactly. Take \(L=R_n^2\), \(\beta=I\), and give \(H\) diagonal entries 1 and off-diagonal entries \(-t\zeta_{2n},-t\bar\zeta_{2n}\), with rational \(0<t<1\). The relative average is \(I\) at every proper standard cut, and the smallest eigenvalue is \(1-t\). The word \((\zeta_{2n},1)\) costs \(2(1-t)\), while the child minimum is 1. It ties at \(t=1/2\) and beats the child for every \(t>1/2\). A common integer scale clears the Gram denominators.

Even with \(H=\beta\), equality can give ties outside \(U_n\). Take \(r=m=1\), \(4\mid n\), \(L=(1-\zeta_{2n}^{n/4})^{-1}R_n\), and the coefficient metric. Then \(U=\mathbb Z\) since the ramified denominator exponent is \(n/4<n\). Here \(W=c=n/4\) and (1) passes. The inverse of \(1-\zeta_{2n}^{n/4}\) has four coefficients \(1/2\) and ties the word 1. Returning a child minimizer requires no list of those extra ties.

An exact ordinary SVP algorithm on the child costs \(2^{O(rm)}\operatorname{poly}(\text{input bits})\). Thus a passing cut to \(rm=\operatorname{polylog}n\) yields a quasipolynomial solver on that input. The degree-256 check uses a Gaussian base module of ring rank two. Its index-7,681 extension has 3,072 signed shortest vectors of squared length 2. Checking all 7,680 nonzero quotient classes separately gives least outsider cost \(297920/7681\). The checks at degrees 16 and 32 also reproduce the minimum and the full count. A fourth case with \(A=R_n\) fails the metric inequality. [Exact experiment and its scope](../../experiments/relative_denominator_descent.md) · [Independent proof and replay](RELATIVE_DENOMINATOR_DESCENT_AUDIT.md)

## Optimizing the choice of chart

Let \(g_{\rm full}(L,H)=\det(G_{L,H})^{1/(rn)}\). Since \(L\subseteq A^{-1}U_n\), we have \([L:U_n]\le N(A)^r\). Orthogonality in \(\beta\), the index formula and (1) give
\[
 g_{\rm full}(L,H)\ \ge\ \delta\,2^{-2W/n}g_{\rm full}(U,\beta),
 \qquad
 \frac{\mu(L,H)}{g_{\rm full}(L,H)}
 \ \le\ \delta^{-1}rm\,2^{2W/n}.
\]
If \(A\ne R_n\), the generator count is at least 1. Condition (1) therefore forces \(rm\le\sqrt{\delta rn/2}\). Every such descent has normalized squared minimum \(O(\sqrt{rn})\) in the original metric, in every marked chart in which it passes.

There is an exact class formula for the smallest extension index over all charts. Write \(s=[\bigwedge^r L]\) for the Steinitz class and \(\mathrm{ext}_m\) for extension of ordinary ideal classes from \(K_m\). Then
\[
 \min_{T\in{\rm GL}_r(K_n)}
 [TL:R_n(TL\cap K_m^r)]
 =
 \min\{N(D):D\subseteq R_n\text{ a nonzero integral ideal},
                     \ [D]s\in{\rm im}(\mathrm{ext}_m)\}.                \tag{4}
\]
Indeed an extended submodule \(V\subset L\) of full rank has integral determinant quotient \(D=(\bigwedge^r V)(\bigwedge^r L)^{-1}\). Local elementary divisors give \([L:V]=N(D)\). Conversely, present \(L\) as \(R_n^{r-1}\oplus I\). Replacing \(I\) by \(DI\) gives index \(N(D)\). By the Steinitz classification the resulting module is isomorphic to an extension if \([D]s\) is extended. Its isomorphism extends to a field-linear change of coordinates. In those coordinates the contraction followed by extension contains the chosen submodule, so its index is at most \(N(D)\). This proves both inequalities in (4). Computing a minimizing ideal on the right is a separate optimization problem.

For example take canonical unimodular unary ideals \(I=J/\bar J\). In a proportion \(1-e^{-\Omega(n)}\) of these classes, every index in (4), simultaneously for every proper standard cut, is at least \(n^{n/8}e^{-O(n)}\). Indeed, let \(\tau\) fix the standard child of degree \(n/2\). Each integral \(D\) in (4) satisfies \((1-\tau)[D]=-(1-\tau)[I]\), since each smaller extended class is also fixed. The image of \(1-\tau\) on the relative classes has size \(n^{n/8}e^{O(n)}\), with fibers of equal size. The number of integral ideals of norm at most \(X\le n^{n/2}\) is at most \(Xe^{O(n)}\). Set \(X=n^{n/8}e^{-an}\) for a sufficiently large constant \(a\). On the remaining classes even the smallest attainable index exceeds (1)'s allowance. The counting input and the linear normalized minimum of typical canonical ideals were established in the earlier class estimates. Equation (4) applies them to adaptive marked coordinate changes. [Asymmetric cofactor count](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor) · [Canonical ideal minima](../../IDEAL_CLASS_MINIMUM.md)
