# Exact minimum as a joint function of the two CM ideal classes

Write \(R_d=\mathbb Z[\zeta_{2d}]\) for dyadic \(d\), with fraction field \(K_d\). Use squared coefficient norm \(q_0(x)=\operatorname{Tr}(x\bar x)/d\). The product of two extended unitary ideals from the CM half-fields realizes set disjointness in its **actual minimum**, even when that minimum grows as a power of the degree. A joint algorithm finds a shortest vector in quantum quasipolynomial bit time from the marked Gram matrix. The proof gives a separate certificate in coefficient coordinates that every point through a specified radius belongs to a lower-field extension.

For every fixed \(0<\epsilon<1\) and all sufficiently large powers of two \(n\), there are \(g\ge n^{1-\epsilon}\) independently chosen bits in each factor. The canonical lattices are integral and unimodular. The minimum is \(T_0\) for disjoint masks and \(T_1\) for intersecting masks, with \(T_0\ge n^{c_\epsilon}\) and \(T_1/T_0\to\infty\). Both values are computed before the masks are chosen. The construction uses the previous half-field factorization and transport algorithms. [Half-field factors](DETERMINISTIC_HALF_FIELD_FACTORS.md)

## Two lower-field minima

Choose an absolute \(C\) such that the least prime \(p\equiv1\bmod 2n\) is at most \(n^C\) for large \(n\). Finding this prime and a primitive \(2n\)-th root in its residue field by direct search takes deterministic polynomial time in \(n\). Fix a power of two \(m\ge8\) with \(12C/m<\epsilon/2\), and put \(e=n/m\) for \(n\) sufficiently large. Fix a prime \(P\) in \(K_m\) over \(p\) using the chosen root and its \(e\)-th power. Its conjugate \(\bar P\) is distinct. All these primes split completely in \(K_n\). [Linnik's least-prime bound](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)

Set \(B_u=P^2\bar P^u\) and \(T_u=\mu(B_u)\) for \(u=0,1\). Every nonzero element has absolute norm at least \(NB_u=p^{2+u}\). The arithmetic-geometric mean bound and Minkowski's cube bound in the coefficient basis give
\[
 p^{(4+2u)/m}\le T_u\le m p^{(4+2u)/m}.
\]
Thus \(T_1/T_0\ge p^{2/m}/m>1\) eventually. Ordinary fixed-dimensional SVP finds both values and witnesses with polynomial bit cost. Their complete shortest shells can likewise be listed in fixed dimension. Set
\[
 \ell=\lceil m p^{12/m}\rceil,\qquad
 g=\left\lfloor n/(256\ell\lceil\log_2 p\rceil)\right\rfloor.
\]
Integer powers suffice to compute the ceiling. Eventually \(g\ge n^{1-\epsilon}\) and \((g+2)\ell<e/2\).

## Placing independent constraints in the half-fields

Put \(R=R_n,\ \zeta=\zeta_{2n}\). Write \(j\) for conjugation, \(\sigma\zeta=-\zeta\), \(F=K_n^\sigma\), \(E=K_n^{j\sigma}\). Index the primes upstairs over \(\bar P\) by roots \(r_0\delta^i,\ i\bmod e\), with \(\delta\) of order \(e\). Use their Teichmüller lifts when imposing higher divisibility. The automorphism \(\sigma\) adds \(e/2\) to \(i\). Inverse roots give the primes over \(P\), in reverse cyclic order. In the first \(e/2\) sites take \(g+2\) disjoint consecutive intervals of length \(\ell\). Use the first \(g\) for the masks and the last two for fixed checks.

For masks \(S,Z\subseteq\{1,\dots,g\}\), put \(s=1+\mathbf1_{a\in S},\ t=\mathbf1_{a\in Z}\) on interval \(a\). Use \((s,t)=(2,0)\) on the first fixed interval and \((0,0)\) everywhere else, including the second fixed interval. Each site specifies a quartet in the order \((Q,\sigma Q,jQ,j\sigma Q)\). Give the row factor exponents \((s,s,-s,-s)\) and the column factor \((t,-t,-t,t)\). By invariance and unramifiedness these extend from unitary ideals of \(F\) and \(E\), respectively. Multiply the row by the extension of \((P/\bar P)^2\) from \(K_m\subset F\). All exponents outside these two fibers are zero. The product \(I=I_{S,Z}\) has exponents
\[
                  (-2+s+t,-2+s-t,\ 2-s-t,2-s+t).
\]
Hence \(I\bar I=R\), giving an integral unimodular lattice for the normalized trace pairing. We have \(B_1R\subseteq I\subseteq AR\) for \(A=P^{-1}\bar P^{-2}\). When \(S\cap Z\) is empty, also \(B_0R\subseteq I\).

## Every competing word satisfies the base constraints

Write \(x=\sum_{a=0}^{e-1}\zeta^a x_a\) for \(x\in I\), so \(x_a\in A\). Distinct blocks are orthogonal, and a nonzero block has \(q_0(x_a)\ge(NA)^{2/m}=p^{-6/m}\). Every word through \(T_1\) therefore occupies at most \(\ell\) blocks. This includes fractional blocks.

Suppose a consecutive run of length \(\ell\) over a base prime has valuation at least \(k\) in \(I\). At that base place evaluate \(p^2x\) at the first \(b\) sites, where \(b\le\ell\) is the number of occupied blocks. These values vanish modulo \(p^{2+k}\). The matrix on the unknowns \(p^2x_a\) is Vandermonde in the distinct residues \(\delta^a\), times unit diagonal factors from the first root. It is invertible over \(\mathbb Z_p\), including in reverse cyclic order. All occupied \(x_a\) have valuation at least \(k\) at that place.

The second fixed interval on the \(P\) side imposes \(k=2\). The first fixed interval on the \(\bar P\) side imposes \(k=0\). An overlapping bit gives a whole interval on the \(\bar P\) side with \(k=1\). Every coefficient is integral elsewhere. Together with the reverse inclusions this proves
\[
 \{x\in I:q_0(x)\le T_1\}
   =\{x\in B_u R:q_0(x)\le T_1\},\qquad
 u=\mathbf1_{S\cap Z\ne\varnothing}.
\]
Thus \(\mu(I)=T_u\), and the full first shell consists of placing a shortest word of \(B_u\) at any one of the \(e\) block positions. No enumeration of the parent ball was used.

## Cost of separated evaluation

Equivalent unitary row ideals extended to \(K_n\) give the same theta series at every fixed column, since a principal unitary quotient in \(K_n\) has a norm-one generator. The same holds for columns. Thus the disjointness identity distinguishes genuinely different extended ordinary classes on both sides. The coefficient at \(T_0\) is \(e\,|\operatorname{Min}(B_0)|\,\mathbf1_{S\cap Z=\varnothing}\), with no nonzero words below \(T_0\) anywhere in the family.

As a matrix on the two class arguments, \(D=(T_1-\mu)/(T_1-T_0)\) is the \(g\)-fold tensor power of the two-by-two disjointness matrix, of real rank \(2^g\). The raw minimum matrix \(V=(T_0-T_1)D+T_1\mathbf1\mathbf1^t\) also has full rank by the determinant lemma, since \(\mathbf1^tD^{-1}\mathbf1=1\). Each term \(f(\mathrm{row})h(\mathrm{column})\) has rank at most one.

Even a fixed-factor numerical approximation \(V\le Y\le cV\) entrywise costs rank \(2^{\Omega_c(\sqrt g)}\) for each fixed \(c\ge1\). Apply \(f(y)=(1-y/(cT_1))^k\) entrywise for fixed \(k\) with \((1-1/c)^k\le1/6\). Large entries map within \(1/6\) of zero, and small ones within \(1/6\) of one eventually because \(T_0/T_1\to0\). The rank is at most \((1+\operatorname{rank}Y)^k\) by the product bound for entrywise powers. Convert to the sign-valued matrix and apply Klivans–Sherstov, Theorem 4.2. This prices a sum of products of separate numerical summaries. Disjointness itself can be decided by a linear scan of the two masks. [Approximate rank of disjointness](https://web.cs.ucla.edu/~sherstov/pdf/agnostic-2007.pdf#page=12)

## Recovering a shortest word from the marked Gram matrix

All placement data except the two masks are public functions of \(n\) after fixing deterministic choices of roots and runs, for example the first \(g+2\) consecutive packets in the indicated half-fiber. Set \(V_0=I_{\varnothing,\varnothing}\). Let \(D_0\) be the product of all four primes at each of the \(g\ell\) variable quartets, each to exponent two. The relative valuations change by at most two, so \(I_{S,Z}\subset D_0^{-1}V_0\) and \(\log_2 ND_0=8g\ell\log_2 p\le n/32\). These ideals and their HNFs have polynomial bit cost.

Convert the marked input into \((I',q_\alpha)\) by rational linear algebra, where \(q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n\) and \(\alpha I'\bar I'=R\). A promised input admits a scalar \(w\) with \(w\bar w=\alpha\) and \(wI'=I_{S,Z}\). Apply the prescribed-value decoder to \(J=D_0^{-1}V_0(I')^{-1}\) with requested value \(\alpha\). Its cofactor parameter is \(X=ND_0\) by \(J\bar J=(\alpha)/(D_0\bar D_0)\), hence \(X^{2/n}\le2^{1/16}\). This prices the entire list, including unsuccessful children, in bounded-error quantum \(n^{O(\log n)}\operatorname{poly}(\beta)\) time for written input size \(\beta\). For any two returned transports \(w,w'\), their quotient has norm one and belongs to \((D_0\bar D_0)^{-1}\), using \(w'I'\subset D_0^{-1}V_0\) and \((wI')^{-1}=\overline{wI'}\). Its denominator has log norm at most \(n/16\), so the dyadic denominator bound forces integrality at energy one. It is then a root of unity. All transports give the same native ideal. [Prescribed-value decoding](../../DYADIC_NORM_COMPLETION.md) · [Denominator-energy bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

Test the returned equation and ideal membership exactly. The known prime valuations in \(wI'\) give \(s\) and \(t\) by the sum and difference of the first two entries of each quartet, restoring the common offset. Check equality with the reconstructed ideal by HNF. Solve the indicated degree-\(m\) ideal and transport its shortest words back by \(w^{-1}\) and the rational chart map. A failed promise test can safely decline. An ordinary ideal representative of the promised class also suffices for a canonical-class query, by constructing a unitary representative using the deterministic half-field algorithm. These access models supply actual lattice or ideal arithmetic.

For arbitrary inputs the two half-field classes can still be computed. There is no bound here that places every marked input in a useful reference ideal of small relative denominator, or that forces every competitive word for arbitrary prime patterns and metrics into a lower-field extension. The unrestricted minimum requires an additional acquisition or optimization step.
