# The exact commensurability cost of moving a global word line

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge2\), \(K=\mathbb QR\), and \(\pi=1-\zeta_{2n}\). A full projective \(R\)-module \(L\) has a determinant line and an ordinary Steinitz class \([\det L]\). For \(0\ne x\in KL\), its fractional content is \(C_L(x)=\{\phi(x):\phi\in\operatorname{Hom}_R(L,R)\}\), using the rational extension of each \(\phi\). By double duality \(L\cap Kx=C_L(x)^{-1}x\). For an integral word this content is an integral ideal. The exact integral orbit criterion and its rank-two high-minimum family are given in [Global native orbits and optimizing a hidden shear](GLOBAL_NATIVE_ORBITS_AND_A_GRADE_OPTIMIZER_FOR_HIDDEN_SHEARS.md).

Fix two lattices \(L_0,L_1\) of the same native rank \(r\ge2\) and nonzero words \(x_i\in L_i\). Allow a path through arbitrary full projective modules of this rank. At each step take an invertible Galois-semilinear map \(g\) between the two rational spans and carry the old word to the new one by \(x_{\rm new}=u\,g(x_{\rm old})\), with arbitrary \(u\in K^\times\). Charge the actual two indices
\[
 a=[L_{\rm new}:L_{\rm new}\cap gL_{\rm old}],\qquad
 b=[gL_{\rm old}:L_{\rm new}\cap gL_{\rm old}].
\]
The separate scalar \(u\) rescales the word and does not change the ambient modules in this charge. The path cost is the product of its \(ab\). Also consider the weaker price obtained by retaining just the odd part of each \(ab\). Intermediate data and the choice of maps may depend on the words.

For a fractional ideal \(A\) write \(\mathcal H(A)=\prod_P (NP)^{|v_P(A)|}\), and write \(\mathcal H_o(A)\) for its odd part. For an ordinary class \(c\) put \(h(c)=\min_{[A]=c}\mathcal H_o(A)\). The sole prime over two is principal, so stripping it preserves the class and gives \(h(c)=\min_{[A]=c}\mathcal H(A)\). Also \(h(c)=h(c^{-1})\). For a fixed composition \(\sigma\) of the Galois actions along the path define
\[
          c=\frac{[C_{L_1}(x_1)]}{\sigma[C_{L_0}(x_0)]},\qquad
          \Delta=\frac{\sigma[\det L_0]}{[\det L_1]} .
\]
**The least full price and the least odd price both equal \(h(c)h(\Delta/c)\). A single step attains both.** If the Galois action is free, minimize this expression over the at most \(n\) choices of \(\sigma\). In particular on two free modules the answer is \(h(c)^2\). With an unrestricted dyadic index and odd budget one, two free endpoints can meet exactly when their content classes are Galois conjugate.

## Lower bound for every path

For one step put \(T=gL_{\rm old}\), \(L=L_{\rm new}\), \(D=T\cap L\), and \(\ell=K g(x_{\rm old})\). Write \(\operatorname{pr}\) for the quotient by \(\ell\). Two full modules in a common one-dimensional space have a canonical fractional ideal ratio, by taking their ratio in any common field basis. In the line and quotient determinant line respectively set
\[
 A=(T\cap\ell)/(L\cap\ell),\qquad B=\det(\operatorname{pr}T)/\det(\operatorname{pr}L).
\]
For \(z=g(x_{\rm old})\) the saturated line formula gives \(A=C_L(z)/C_T(z)\). The free scalar changes the class of neither content. Multiplicativity on the saturated line and its quotient gives \(AB=\det T/\det L\) under the common determinant-line identification. Thus \([A]\) is the relative word-content class and \([AB]\) is the relative ambient determinant class with the orientations displayed above.

For any two full modules \(M,N\) containing a common full submodule \(D'\), the odd height of \(\det M/\det N\) is at most \([M:D']_o[N:D']_o\). At each odd prime the absolute difference of the two local lengths is at most their sum. Apply this first inside \(\ell\), using \(D\cap\ell\), and then in the quotient, using \(\operatorname{pr}D\). The index factors in each exact sequence, for example \([T:D]=[T\cap\ell:D\cap\ell][\operatorname{pr}T:\operatorname{pr}D]\). Consequently
\[
                          \mathcal H_o(A)\mathcal H_o(B)\le (ab)_o .
\]
Transport each pair \(A,B\) by the remaining Galois actions on its path and multiply the first and second ideals separately. Their classes telescope to \(c,\Delta/c\); both heights are submultiplicative and invariant under Galois. This proves the odd lower bound even when intermediate ambient determinant classes vary.

## Attaining the price on the actual source and target

Twist the whole source by \(\sigma\) first. In the resulting linear problem choose fractional ideals \(A,B\), with trivial dyadic valuation, realizing the minima in the classes \(c,\Delta/c\). Choose \(\lambda\in K^\times\) with \((\lambda)=A C_{L_0}(x_0)/C_{L_1}(x_1)\), using twisted source notation. Sending \(x_0\) to \(\lambda x_1\) carries its actual saturated source line onto \(A(L_1\cap Kx_1)\). The saturated lines split off because the quotients are projective. Write \(P_i\) for complementary modules. Their determinant classes satisfy \([\det P_i]=[\det L_i][C_{L_i}(x_i)]\), hence \([\det P_0]=[B][\det P_1]\).

In a Steinitz presentation \(P_1\simeq R^{r-2}\oplus J\) replace the last summand by \(BJ\), inside the same target space. The resulting module is isomorphic to \(P_0\) by its rank and determinant class. Extending an isomorphism to the field, and adjoining the line map, gives the required ambient map \(g\). In a single target direct sum the two modules differ by the ideal factors \(A\) on the line and \(B\) on that last summand. The full two-index product is exactly \(\mathcal H(A)\mathcal H(B)\), by local valuations. Both are dyadically neutral. The final scalar \(\lambda^{-1}\) gives the specified \(x_1\). This is an exact existence and construction statement given minimizing representatives and module isomorphisms. It does not price class-group minimization in binary time.

## Counting and listing the possible class changes

Uniformly in \(n\), for \(0<\eta\le1\), \(\log\zeta_K(1+\eta)=O(1+1/\eta)\). Every odd prime ideal has norm \(1+2nj\), \(j\ge1\), because reduction preserves the order \(2n\) of \(\zeta_{2n}\). There are at most \(n\) primes of any given numerical norm. Besides the unique dyadic Euler factor, the sum of logarithms is at most \(2n(2n)^{-1-\eta}\zeta(1+\eta)\), by bounding each log by twice its first term. For \(Y\ge1\), the number of ordered integral ideal pairs of norm product at most \(Y\) is therefore at most
\[
 Y^{1+\eta}\zeta_K(1+\eta)^2\ \le\ Y\exp\!\left(O(\sqrt{\log(2Y)})\right),
 \qquad \eta=\min(1,1/\sqrt{\log(2Y)}).
\]
This also counts representatives sufficient for every class of height at most \(Y\), by reduced numerator and denominator. At price \(X\) at least one of \(h(c)\) and \(h(\Delta/c)\) is at most \(\sqrt X\). Thus, for the specified endpoint modules, source word and \(\sigma\), two explicit class translates of this inventory suffice; on free endpoints one suffices. [Uniform Euler estimate for this dyadic field](RECOVERING_A_FIRST_THROUGH_A_SHORT_SUM_OF_GALOIS_MAPS.md)

The representatives themselves can be listed at cost \(Y^{O(1)}\operatorname{poly}(n,\text{written bits})\) without class equality tests. Sieve odd rational primes through \(Y\), factor \(X^n+1\) over each \(\mathbb F_p\) by the deterministic Berlekamp algorithm (polynomial in \(n,p\)), and retain prime ideals \((p,f(\zeta))\) with \(p^{\deg f}\le Y\). Ordered prime-power products list integral ideals through \(Y\); form both signs of the numerator/denominator allocations or enumerate all pairs and filter by norm product. Each accepted partial product is an ideal through \(Y\), so even testing all next primes at each partial product has polynomial numerical cost. Norms and HNF ideal arithmetic have polynomial bit sizes in \(n,\log(2Y)\) and the written input. Multiply the resulting fractional ideals by the known content or relative determinant representatives to obtain the two class translates. Duplicates are harmless. On a written transition both indices and their odd parts follow from ordinary normal forms. This is a quasipolynomial inventory for \(Y=2^{O(\log^2 n)}\), including the construction of its entries.

## Effect on first-bearing classes

In the common free rank-two chart the example \(I\oplus I^{-1}\), with \(I\bar I=R\) and the sum of the two canonical metrics, has first contents in the two classes \([I]^{\pm1}\). At least \(n^{n/4}\exp(-O(n))\) class indices admit this integral unimodular model with squared minimum at least \(c_0 n\) for an absolute \(c_0>0\). The common-chart presentations have polynomial bit size. [Canonical high-minimum classes](../../IDEAL_CLASS_MINIMUM.md) · [Construction on a common free module](GLOBAL_NATIVE_ORBITS_AND_A_GRADE_OPTIMIZER_FOR_HIDDEN_SHEARS.md)

From \(M\) fixed nonzero word seeds on the common module, all global paths of odd price at most \(X\) can hit a first on at most
\[
                     2nM\sqrt X\exp\!\left(O(\sqrt{\log(2X)})\right)
\]
of these class indices. The \(n\) allows every Galois action and the two allows either arm. A quasipolynomial common seed menu reaching a constant fraction therefore requires \(X\ge n^{n/2}\exp(-O(n))\). For the deduction one may assume \(X\le n^{n/2}\), since larger budgets already satisfy it. There is no restriction on the heights or number of the maps, the intermediate modules, or the dyadic index. The count concerns paths of global field-semilinear maps at the original rank and fixed common seed classes. A Gram-dependent choice of a new seed class, or the known construction that adds a coordinate, has a different cost model. [Fixed Bézout orbit with an added coordinate](FIXED_BEZOUT_ORBIT.md)
