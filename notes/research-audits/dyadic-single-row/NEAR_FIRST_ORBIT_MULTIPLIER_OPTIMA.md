# Near-first labels that resist multiplication and similarity descent

Alexander Kolpakov

Fix \(0<\epsilon<1\). In infinitely many dyadic degrees \(n\), polynomial-bit cyclic numerators have \(2^{n^{\Omega_\epsilon(1)}}\) distinct nonglobal rotation orbits within \(1+n^{-1+\epsilon}\) of their true minimum squared length. Each has a representative admitting no strictly improving move of either of these kinds.

* Test the centered word at another nonzero frequency by a relation \(D(\omega)\ell'=P(\omega)\ell\) in the label group, where \(\omega\) represents the action of \(X\). The two integral polynomials may have coefficient \(\ell_1\) norm up to \(H=2^n\). The denominator \(D\ne0\) must have field norm coprime to the panel of primes defined below. This includes all such integral multipliers, signed rotation sums, and numerators divided by powers of two up to \(H\). All positive integer denominators below the smallest panel prime meet the coprimality condition. The test permits every modular solution even if \(D(\omega)\) is a nonunit.
* Replace the actual physical word \(z\) by a lattice word \(f z\), for any \(f\in\mathbb Q(\zeta_{2n})^\times\) with \(f\bar f\in\mathbb Q_{>0}\). This includes division by an exact full-field similarity chosen after seeing \(z\).

The examples use either one progression of odd order or two progressions of a single prime order with unit labels. They come from unary source ideals, and at least one of two simultaneously generated sources can be guaranteed nonprincipal. A public ball extending to \(2^{n^{\Omega_\epsilon(1)}}\) times the true minimum in squared length prevents even a path of these moves, with intermediate increases in energy, from reaching a first vector from the stated representatives. [Near-first norm masks](NEAR_FIRST_NORM_DIVISIBILITY.md) · [Earlier sparse integral-multiplier obstruction](PHYSICAL_MULTIPLIER_MINIMUM_TEST.md#how-dense-a-strictly-improving-multiplier-can-have-to-be)

## The source and the held-out primes

For growing \(s\) let \(Y=2^{4s}\), let \(n\) be the least dyadic degree at least \((s+2)^K\) for a fixed \(K>12/\epsilon+6\), and take \(T=\lfloor n/(s+2)^3\rfloor\) panels. Each independently samples \(s\) primes \(P\in[Y,2Y]\) congruent to \(1\bmod 2n\), with a random degree-one site over each. Intersect with successive panels, choosing the tested step uniformly in \(0,\ldots,T-1\), independently of the draws. Call its starting ideal \(I\), its fully constrained next ideal \(I^+\), and its rational primes \(P_1,\ldots,P_s\). The charts below use the prefix through \(I\) and can be generated before the tested panel. Independence calculations use the original draws before removing collisions or conditioning on stage quality. [Chain and prime sampling](NEAR_FIRST_NORM_DIVISIBILITY.md#a-chain-of-scalar-congruences)

For a nonprincipal source, run the same chain from both \(R=\mathbb Z[\zeta_{2n}]\) and \(J=\mathfrak pR\), where \(\mathfrak p=(193,\zeta_{64}-94)\) in degree 32 has class of order 17. Its extension stays nonprincipal since norm back raises its class to \(n/32\), coprime to 17. The sampled primes avoid 193 at large \(s\). Thus the two stage ideals differ by multiplication by \(J\), and at least one is nonprincipal. Its starting index is \(193^{n/32}\). The panels increase either index by at most \((2Y)^{Ts}=\exp(O(n/s))\). The final index is less than \(2^n\), so two binary vectors colliding there give a nonzero word of squared length at most \(n\). All intermediate minima are at most \(n\). Summing successive logarithmic minimum ratios gives, simultaneously for both starts with probability \(1-o(1)\),
\[
                  \mu(I^+)\le(1+n^{-1+\epsilon/2})\mu(I).
                  \tag{1}
\]
Indeed the bad fraction for either start is at most \(\log n/[T\log(1+n^{-1+\epsilon/2})]=o(1)\). Returning both inputs requires no test for principality. [Order-17 certificate](../../WITTPIC_ALLOCATION.md) · [Ordinary ideal class](HIGH_MINIMUM_BENCHMARK_INVENTORY.md)

Set \(a=64(n+1)\), \(b_0=a^n\), and \(b=b_0+\sum_{j=1}^{n/2-1}a^j X^j\). The coefficient metric on \(bI\) preserves the integer grade order through \(n\), then separates distinct Hermitian profiles on the first grade. In fact \(\|b/b_0-1\|_{\rm op}\le2a^{-n/2-1}\). The middle term of \(q_0(bx)\) is \(2b_0\sum a^j\langle x,X^jx\rangle\); these balanced digits distinguish all profiles at a fixed grade, and the remaining quadratic term is less than \(b_0\) there. In particular all first vectors of \(bI\) have underlying \(x\)'s with the same \(|Nx|\), determined before the tested panel. Multiplication by \(b\) preserves the ideal class. [Integral tie-break](NEAR_FIRST_NORM_DIVISIBILITY.md#a-first-shell-whose-entire-divisor-set-is-empty)

## The physical ball in two cyclic charts

Use the integer incumbent \(B=4b_0^2Y\) for \(bI\). Write \(A\) for the chart's field-linear map on \(bI\), \(t\) for its scale, \(V\) for its output lattice containing the integer cube, and \(Q\) for its label modulus. Choose \(t\ge4H b_0\sqrt Y\).

* The same-rank deterministic construction gives a scalar \(A=F^{-1}\), with \(V=AbI\) exactly and \(Q\) odd. Its one progression has a unit initial coefficient since its additive order is \(Q\) and the common ratio is a unit. The scale can be increased in the prescribed residue class. [Same-rank cyclic chart](SAME_RANK_CYCLIC_CUBE.md)
* The prime construction gives two field rows of \(A\) and \(V=AbI+R^2\). The minor bound places every word of length at most \(2\sqrt B/t\) in \(AbI\). Both progressions have a nonzero initial coefficient, and every nonzero label is a unit modulo the prime \(Q\). Its prime window allows an increased starting scale. [Prime cyclic chart and saturation](PRIME_CANONICAL_FIRST_MINIMUM.md#saturation-and-the-determinant-bound)

In both cases \(t\|Aw\|/\|w\|=1+O(1/(B+1))\), with the compiler's constants separating distinct integer grades through \(B\). In particular every first vector of \(V\) decodes to a first vector of \(bI\). We also use the coarser bounds
\[
          \tfrac12 b_0\|x\|\le t\|Abx\|\le 2b_0\|x\|.                 \tag{2}
\]
At the public radius \(R_0=b_0\sqrt Y/(4t)\) every \(V\)-word decodes to a unique \(x\in I\) with \(q_0(x)\le Y/4\). Every coordinate is bounded by \(R_0\le1/(16H)\), so the word is the unique centered representative of its label. A source word of grade at most \(n\) gives \(\mu(V)\le4b_0^2 n/t^2\), whence
\[
                         R_0^2/\mu(V)\ge Y/(64n).                     \tag{3}
\]
The ideal bases, scales, chart descriptions and caps have polynomial binary length in \(n\). Panel sampling and the optional prime endpoint use the randomized polynomial bit procedures in the cited constructions. A supplied \(H\ge1\) of polynomial binary length can be accommodated by increasing \(t\).

## All sites above a selected rational prime

For every \(S\subseteq\{1,\ldots,s\}\) put
\[
       C_S=\{0\ne x\in I:\ P_i\mid |Nx|\ \text{for every }i\in S\}.
\]
Divisibility at any place above \(P_i\) suffices. Choose \(x_S\) minimizing the **actual endpoint cost** \(\|Abx\|^2\) on \(C_S\), with a fixed mathematical tie rule. This union of punctured ideals contains every nonzero word of \(I^+\) and depends only on the selected rational primes and the previously computed \(I,b,A\). Its minimum is attained by discreteness. Comparison to an ordinary minimum of \(I^+\) gives \(q_0(x_S)\le\mu(I^+)\le n\): the relative squared distortion beyond the common scale across \(b,A\) is \(1+o(1/n)\), and \(q_0\) takes integer values. Comparing also to \(\mu(I)\), for large \(n\) equation (1) gives
\[
                 q_0(Abx_S)\le(1+n^{-1+\epsilon})\mu(V).             \tag{4}
\]
These words lie inside the public ball by (3). Producing the charts does not entail searching any \(C_S\).

By normalized Parseval and arithmetic-geometric mean, \(1\le |Nx_S|\le n^{n/2}\). Conditional on the prefix, chart and selected primes, any unselected \(P_i\) is fresh. Its probability of dividing this fixed integer is \(O_K(n^2\log n/Y)\) by the eligible-prime count in the chain construction. Union-bound over \(s2^s\) incidences and the constant number of charts. With probability \(1-o(1)\) every \(x_S\) has exactly the mask \(S\). All first vectors have empty mask by the same bound applied to their one prefix-dependent underlying absolute norm. Hence the \(2^s-1\) nonempty masks give different nonglobal rotation orbits satisfying (4). At a prime endpoint their centered integer numerators \(QAbx_S\) are primitive in ordinary integer coordinates. Dividing by a common integer prime other than \(Q\) would leave an integral word on the same modular line of squared cost at most a quarter of (4). Divisibility by \(Q\) would give label zero.

## Exact comparisons after recentering

Let \(z=Abx,\ z'=Aby\) be nonzero words in the public ball. In a comparison \(D(\omega)\ell'=P(\omega)\ell\bmod Q\), the actual difference \(D(X)z'-P(X)z\) is integral. Its coefficient supremum is at most \(2HR_0<1\), so it vanishes. Field linearity and injectivity of \(Ab\) give \(D(X)y=P(X)x\). If \(P_i\mid |Nx|\) and \(P_i\nmid |ND|\), field norms force \(P_i\mid |Ny|\). This accounts for the independently centered lifts of every modular solution. With \(P=0\) the ball contains no nonzero solution because \(D\ne0\).

For a full-field similarity \(z'=fz\), one has \(y=fx\). In the CM field,
\[
                        |Ny|/|Nx|=(f\bar f)^{n/2}.
\]
Both absolute norms are at most \((Y/4)^{n/2}\). Their valuations at every panel prime are integers in \([0,n/2)\), and their difference is divisible by \(n/2\). Thus every panel valuation agrees, including for fractional similarities of unlimited height and for their inverses. No two different masks in (4) are related by such a similarity.

Starting at \(z_S=Abx_S\), each permitted step inside the public ball retains membership of the decoded point in \(C_S\). This holds inductively along paths of arbitrary length. By the minimizing choice of \(x_S\) in the pulled-back metric, a path of this kind cannot end at a strictly shorter word. A nonempty mask also precludes reaching any first vector, since all their masks are empty.

There is also a simultaneous guarantee without a coprimality test for short polynomial denominators. Put \(h=\lfloor s/\log_2(2n+1)\rfloor\). There are at most \((2n+1)^h\le2^s\) elements \(D\in R\) with power-basis coefficient \(\ell_1\) norm at most \(h\), by listing \(h\) signed monomials or zeros. For \(D\ne0\), \(|ND|\le h^n\). Each panel prime is fresh for this entire list. The same prime-divisor count as above bounds the probability that any listed nonzero norm shares any panel prime by \(O_K(s2^s n^2\log(2+h)/Y)=o(1)\). On the resulting inputs every such denominator works in the path obstruction, even when chosen afresh from the full current word. The same argument covers any bank computed from the endpoint before the tested panel, of at most \(2^s\) nonzero denominators with \(\ell_1\) norm bounded by \(H=2^n\), replacing \(\log(2+h)\) by \(O(n)\).

These conclusions allow adaptive numerators and denominators under the stated bounds. A modular move with substantial wrap, a denominator whose field norm carries a protected prime, or a path outside the stated radius may change the outcome. The construction leaves open the complexity of choosing a shortest frequency from the given endpoint.
