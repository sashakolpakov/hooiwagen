# Short physical words with a specified algebraic remainder

Let a physical word be an integer polynomial of degree less than \(n\), with squared coefficient length at most \(B\). Let \(F\in\mathbb Z[T]\) be primitive of degree \(d\ge1\) with nonzero constant term, and put \(E=\mathbb Q[T]/F\). Fix any written \(t\in E\). One can find a shortest nonzero word with remainder \(t\), or certify that its fiber through \(B\) is empty. At each position the number of distinct surviving remainders is at most

\[
 \prod_i\prod_{h=0}^{m_i-1}
  \left(1+4\sqrt{nB}\,(n+d)^h\right)^{d_i},
\]

where the distinct irreducible factors have degrees \(d_i\) and multiplicities \(m_i\). In the squarefree case the bound is \((1+4\sqrt{nB})^d\). Each transition uses rational arithmetic polynomial in the written heights. For polynomial \(B\) and polylogarithmic \(d\) the total time is quasipolynomial.

## Two suffix tests

Write \(v_j=T^j\bmod F\) as a rational column. At depth \(k\) store the residual \(r=t-\sum_{j<k}x_j v_j\), spent energy and a nonzero flag. Put \(A_k=[v_k,\ldots,v_{n-1}]\). Require both

\[
 r\in A_k\mathbb Z^{n-k},\qquad
 \min_{A_k y=r,\ y\in\mathbb R^{n-k}}\|y\|^2
 \le B-\sum_{j<k}x_j^2 .
\]

Clear denominators and use column HNF for the first test. Select independent rows \(U\) of \(A_k\) for the second. On the column span the minimum is \(r_U^t(UU^t)^{-1}r_U\), using the matching coordinates \(r_U\). A zero-rank suffix requires \(r=0\). Try every integral digit allowed by the remaining budget. A real suffix of small energy and an integral suffix can be different. At the last position both tests require the exact target.

For optimization keep the cheapest prefix per residual and flag. For counts keep spent energy as another state coordinate. Path counts give exact conditional probabilities for digit preparation or ordinary unranking. A pin or a polynomial-range additive isolation score, including independent weights on physical coefficient trits, can be retained through the same transfer. These versions pay a polynomial factor for polynomial numerical budgets and score ranges.

## Why the width is independent of height

Compare two surviving prefixes at the same depth. In \(E\) put \(Z=T^{-k}(P_1-P_2)\), with \(P_i\) their prefix polynomials. The nonzero constant term makes \(T\) invertible. The following are representations of the same element, in the last case after extending scalars to the reals.

- The difference of the prefixes gives an integral Laurent representation on exponents \(-k,\ldots,-1\) of length at most \(2\sqrt B\).
- Subtract the integral suffix witnesses in the opposite order. After dividing by \(T^k\) their exponents are nonnegative and their coefficients integral.
- The two real suffix witnesses give the same nonnegative exponent range and coefficient length at most \(2\sqrt B\).

For a root \(\alpha\) of multiplicity \(m\) take its scaled Taylor coordinates \(\alpha^h Z^{[h]}(\alpha)\), \(0\le h<m\). On a Laurent monomial \(T^j\) this is \(\binom jh\alpha^j\). It is well defined in the quotient. At any finite place where \(\alpha\) is integral use the integral suffix representation. Where \(\alpha^{-1}\) is integral use the prefix representation. Thus each difference coordinate is an algebraic integer, including for nonmonic \(F\) and negative exponents. At a complex embedding use the prefix when \(|\alpha|\ge1\) and the real suffix when \(|\alpha|\le1\). Cauchy–Schwarz bounds the absolute value by \(R_h=2\sqrt{nB}(n+d)^h\) at every embedding.

Choose one surviving prefix as origin. For one irreducible factor and derivative order the differences lie in the ball of conjugate sup norm at most \(R_h\) in its Minkowski space. A nonzero algebraic integer has conjugate sup norm at least one by the norm. Packing balls of radius one half gives at most \((1+2R_h)^{d_i}\) values. The joint coordinates separate remainders by polynomial divisibility, including multiplicities. Multiplying the bounds proves the claim. The algorithm needs no root approximation or factorization of \(F\). Each rejected transition costs one trial from the preceding bounded layer. Rational power columns and the required linear algebra have polynomial bit height.

## Native targets and discovery

Let \(P\) have original split prime \(p\) and root \(\omega\). If \(F(\omega)=0\bmod p\) and \(t=g\bmod F\) for \(g\in P\), every word in this fiber lies in \(P\). Indeed \(F\mid f-g\) over the rationals implies integral divisibility by primitivity. Any menu of such pairs can be tried, paying for every miss. A minimum in one of its fibers gives a globally shortest output when the cheapest is taken.

A zero remainder can also be discovered. If an actual minimum \(f\) has an ordinary irreducible factor \(F\) of degree \(\le s\) with \(F(\omega)=0\bmod p\), enumerate all primitive polynomials to that degree with coefficients of magnitude \(\le 2^s\sqrt B\). Multiplicativity of Mahler measure, \(M(f)\le\|f\|_2\), and the elementary symmetric formula give this bound on the coefficients of each factor. Discard candidates with nonzero native evaluation, and run the exact zero-fiber optimizer on those retained. A factor \(T\) cannot pass the native test. At polylogarithmic \(s\) this covers the stated factor regime without a supplied factor. [Mahler measure and coefficient bounds](https://link.springer.com/content/pdf/10.1007/s10817-019-09526-y.pdf)

## Acquiring every target in a projected ellipsoid

There is an input-computable complete menu for each irreducible \(F\) of degree \(d<n\) passing the native test. Form the rank-\(d\) lattice \(\Lambda=A_0 P\) by HNF and the rational squared norm \(u^t(A_0A_0^t)^{-1}u/B\). Enumerate its points in the unit ball and run the fiber search at each point. The ball contains every attainable native target. Each \(u\in\Lambda\) has an integral native preimage. Thus every word returned from these fibers is native, and the minimum over the complete menu is exact through \(B\). The enumeration can also stop at a chosen work limit and report an unresolved menu.

The following estimate, contributed in the parallel repository discussion, pays for the whole menu in a specified regime. Write \(a\) for the leading coefficient of \(F\), \(\alpha\) for a root, and \(M(F)=|a|\prod_\sigma\max(1,|\sigma\alpha|)\). Any nonzero lattice point \(u=h(\alpha)\) has a native lift of ordinary degree \(l<n\). Then \(|a|^l |N u|=|\operatorname{Res}(F,h)|\) is a positive multiple of \(p\), by the shared residue root. Every vector of projected length at most one has conjugates bounded by \(C_\sigma=\sqrt{nB}\max(1,|\sigma\alpha|)^{n-1}\), by a real lift through \(B\). Therefore every nonzero point of \(\Lambda\) has projected length at least

\[
 \delta=\left(\frac{p}{(nB)^{d/2}M(F)^{n-1}}\right)^{1/d}.
\]

Packing gives at most \((1+2/\delta)^d\) targets. For an explicit search with all failures charged, LLL-reduce an HNF basis in the rational projected metric. Every Gram–Schmidt length is at least \(2^{-(d-1)/2}\delta\), since the first basis vector has length at least \(\delta\) and consecutive squared lengths decrease by at most a factor two. Enumeration by descending Gram–Schmidt coordinates visits at most \(2^{O(d^2)}\max(1,\delta^{-d})\) partial nodes, up to a polynomial factor in \(d\), using rational squared comparisons. A written \(F\) with \(d=\operatorname{polylog}(n)\), polynomial \(B\), and \(\max(1,M(F)^{n-1}/p)\) quasipolynomial pays for a complete native search through \(B\). Scanning a degree and measure menu with cutoff \(M_0\) adds \((1+2^d M_0)^{O(d)}\) trials.

The displayed sufficient Mahler bound has a specific obstruction in the motivating interval \(p\asymp 2^{n/4}\). A reciprocal irreducible \(F\) with the native root has both \(\omega\) and \(\omega^{-1}\) as distinct common roots with \(T^n+1\bmod p\). The resultant is nonzero over \(\mathbb Q\) for \(d<n\), while the two common roots give nullity at least two in its Sylvester matrix modulo \(p\). Thus \(p^2\le|\operatorname{Res}(F,T^n+1)|\le2^d M(F)^n\). For a nonreciprocal irreducible \(F\) with nonzero constant, Smyth's bound gives \(M(F)\ge1.3247\ldots>2^{1/4}\). Both cases exclude the stated measure cutoff asymptotically at polylogarithmic \(d\). The data-dependent ellipsoid size and the exact search of individually acquired targets have separate bounds. [Smyth's survey](https://arxiv.org/abs/math/0701397)

## Replays

For \(n=32,p=641,\omega=2\) the affine target \(t=p\) at \(F=T-2\) gives \(1+T^7+T^9\), squared length three. The search through five has peak width two, including the nonzero flag. Order \(64\) excludes energies one and two. At \(n=16,p=65537,\omega=2\), Cauchy–Schwarz on the integral evaluation at 2 gives exactly three candidate multiples of \(p\) through five. The three-fiber search certifies squared minimum five, with peak width four.

Four further exhaustive comparisons on five digits check 474 target decisions across nonmonic, repeated, reducible and complex factors. A synthetic linear factor with root \(2^{512}\) gives a 3,072-bit target and one surviving state per layer. The replay implements minimum search. Use the audit option for the exhaustive comparisons. [Replay with SymPy](../code/experiments/algebraic_target_carries.py) · [Native carry stencils](NATIVE_CARRY_STENCILS.md)
