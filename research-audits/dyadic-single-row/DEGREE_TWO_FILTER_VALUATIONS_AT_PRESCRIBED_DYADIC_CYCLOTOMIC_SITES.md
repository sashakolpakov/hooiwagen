# Degree-two filters for prescribed valuations in a dyadic cyclotomic field

Let \(n\ge2\) be a power of two, \(K=\mathbb Q(\zeta)\) with \(\zeta\) of order \(2n\), and \(R=\mathbb Z[\zeta]\). Fix a finite set \(S\) of rational primes. A site is a prime ideal \(P\subset R\) above a member of \(S\), with valuation normalized by \(v_P(P)=1\). Supply the primes and, for each odd prime used in the construction, one site above it by an integral ideal basis. Other sites above that prime can be named by ideal bases or by Galois conjugation.

**Theorem.** For each protected odd prime \(p\) one can construct a monic \(F_p\in\mathbb Z[X]\) of degree at most two and a power \(\theta_p\) of \(\zeta\). For each \(P\mid p\), some Galois conjugate of \(F_p(\theta_p)\) has valuation one at \(P\) and zero at every other site above \(S\), including the others above \(p\). If \(2\in S\), the element \(\zeta-1\) gives its unique site. Thus signed products of the resulting factors realize every integer valuation vector on these sites. The construction permits extra prime divisors outside the protected set and places no bound on the physical norm of a realization.

**Finding a lower site of degree one or two.** Write \(2n=2^k\). For an odd prime \(p\), choose the dyadic degree \(b\) by
\[
 b=\begin{cases}
 \min(n,2^{v_2(p-1)-1}) & p\equiv1\pmod4,\\
 \min(n,2^{v_2(p+1)})   & p\equiv3\pmod4.
 \end{cases}
\]
Put \(E=\mathbb Q(\theta)\) with \(\theta=\zeta^{n/b}\) of order \(2b\). The residue degree in \(K\) is the order of \(p\bmod 2^k\), since odd primes are unramified and the residue Frobenius sends \(\zeta\) to \(\zeta^p\). In the first case this order is \(2^{\max(0,k-v_2(p-1))}\). In the second it is \(2^{\max(1,k-v_2(p+1))}\). Indeed for \(p\equiv1\pmod4\) each squaring increases the valuation of the difference from one by one. For \(p\equiv3\pmod4\), start with \(v_2(p^2-1)=1+v_2(p+1)\), then apply the same rule. The corresponding residue degree \(r\) in \(E\) is respectively one or two, and in both cases the upper residue degree is \(r(n/b)\). Hence every \(Q\mid p\) in \(E\) has a unique extension to \(K\). This includes \(p\equiv-1\pmod{2n}\), for which \(b=n\), \(E=K\), and \(r=2\).

**Isolating a site.** For the supplied \(P\mid p\), let \(Q=P\cap E\). The monic minimal polynomial \(f\in\mathbb F_p[X]\) of \(\theta\bmod P\) has degree \(r\). Since \(O_E=\mathbb Z[\theta]\) and \(X^b+1\) is squarefree modulo \(p\), its distinct irreducible factors correspond to distinct \(Q\mid p\). Thus \(f(\theta)\) vanishes modulo precisely the specified lower site, and hence its unique upper site. Compute \(f\) by linear algebra over \(\mathbb F_p\) on \(1,\theta,\theta^2\) in \(R/P\), stopping at the first dependence.

Take a monic integer lift \(F_0\) of \(f\). If \(F_0(\theta)\in P^2\), add \(p\) to its constant term. The resulting \(F_1(\theta)\) has valuation exactly one since \(p\in P\setminus P^2\), including when the initial lift evaluates to zero. Construct a monic \(F_p\) of degree \(r\) by coefficientwise integer CRT with
\[
 F_p\equiv F_1\pmod{p^2},\qquad F_p\equiv X^r\pmod\ell\quad(\ell\in S\setminus\{p\}).
\]
The first congruence preserves the valuation-one test and the other sites above \(p\). At each other protected prime, \(\theta^r\) is a unit. Conjugating throughout \(K/\mathbb Q\) now isolates any site above \(p\) with the same polynomial and a conjugate stride. At two, \(1-\zeta\) generates the unique ramified prime and has absolute norm two. Multiplying the resulting elements to their prescribed signed powers adds their valuation vectors exactly.

**Sharpness.** Suppose \(p\equiv3\pmod4\) has at least two sites in \(K\). Every nonreal dyadic root of unity retains its order modulo every \(P\mid p\), since \(X^{2n}-1\) is squarefree there. Its order is divisible by four, so its residue cannot lie in \(\mathbb F_p^\times\). A primitive linear integer polynomial therefore evaluates to a unit at every such site. If its leading coefficient is zero modulo \(p\), its constant coefficient is a unit. A common integer content, or evaluation at a real stride \(\pm1\), contributes the same valuation at every site. Thus even arbitrary signed products of nonzero linear filter values cannot isolate a single site in this case. For instance \(n=4\) and \(p=7\) give two degree-two sites.

**Representation and cost.** HNF ideal membership, finite quotient linear algebra, CRT, and examination of the \(n\) Galois automorphisms take deterministic polynomial bit time in \(n\) and the supplied data. Full finite-field factorization is unnecessary when a starting site is supplied. The lower coefficients of \(F_p\) can be bounded in absolute value by \(p^2\prod_{\ell\in S\setminus\{p\}}\ell\). The output uses one signed binary power per nonzero target entry. An expanded numerator and denominator can instead be computed with bit cost polynomial in the input size and the **sum of the absolute exponents**. Already \(v_P(x)=t>0\) for an integral output forces \(N_{K/\mathbb Q}(x)\) to be divisible by \((N P)^t\).

The order-doubling step also appears in the inert-extension argument of [Named profile field realization](NAMED_PROFILE_FIELD_REALIZATION.md). The local valuation construction here allows signed powers and freely varying coefficients. [Polynomial divisor search for fixed-degree filters](POLYNOMIAL_SEARCH_FOR_FIXED_DEGREE_FILTER_DIVISORS.md) uses a bound on the seed’s grade relative to the original minimum to search for physical lattice divisors.
