# Exact Euclidean SVP from consecutive odd syndromes

Let \(R=\mathbb Z[X]/(X^n+1)\), with \(n\) a power of two. Use the Euclidean coefficient norm \(\|\cdot\|_c\). Let \(p\equiv1\bmod 2n\) be prime, \(\omega\in\mathbb F_p\) of order \(2n\), and \(1\le k\le n\). Define
\[
 S(f)=(f(\omega),f(\omega^3),\ldots,f(\omega^{2k-1})),\qquad I_k=\ker S .
\]
The kernel is an integral ideal, and the additive quotient is \(\mathbb F_p^k\) by CRT.

**Graph theorem.** For \(h\in R\) and a positive integer \(M\), take the rank-two module and integral metric
\[
 L=\{(x,y)\in R^2:x-hy\in I_k\},\qquad q(x,y)=\|x\|_c^2+M\|y\|_c^2 .
\]
There is a deterministic polynomial-time search for every nonzero word through
\[
                B=\min(2k,\,2M-1,\,M+k)
\]
from the coefficient chart and the root checks. In particular it solves exact SVP whenever that search succeeds. For \(M=k\) this covers every syndrome admitting a representative of squared coefficient length at most \(k-1\). The number of nonzero coefficients in the minimizing word can grow linearly with the ring degree.

## The coding result used in the search

These are the odd syndromes of Berlekamp's negacyclic codes for the Lee metric. Here the coefficient vectors being decoded are over the integers. For \(p>2k\) every integer word of \(\ell_1\)-weight at most \(k\) has its own syndrome. The following polynomial construction also decides whether a supplied syndrome has such a representative. [Berlekamp, *Negacyclic codes for the Lee metric*](https://repository.lib.ncsu.edu/bitstreams/985bf59c-bb87-477f-95f4-1cb9a8e787c9/download) · [Huber, *Note on decoding negacyclic codes*](https://www.klaus-huber.net/negacyclic.pdf)

Encode a word \(v\) as a multiset \(A\) by taking \(|v_i|\) copies of \(\operatorname{sign}(v_i)\omega^i\). Opposite roots never both occur. For odd \(j\), \(\sum_{a\in A}a^j=v(\omega^j)\). Put
\[
 R_A(T)=\prod_{a\in A}\frac{1+aT}{1-aT},\qquad
 \log R_A(T)=2\sum_{\substack{1\le j<2k\\j\ \mathrm{odd}}}
                         v(\omega^j)\frac{T^j}{j}\pmod {T^{2k+1}} .
\]
Exponentiation in the truncated power series ring computes \(R_A\bmod T^{2k+1}\). Denominators through \(2k\) are invertible. For \(|A|\le k\), rational reconstruction with numerator and denominator degrees at most \(k\) recovers the ratio uniquely. Cross multiplying two candidates gives a polynomial of degree at most \(2k\) divisible by \(T^{2k+1}\). To compute one candidate, fix the denominator's constant term at one, solve the \(k\) linear equations forcing the product with the series to vanish in degrees \(k+1,\ldots,2k\), then cancel the gcd. Divide the denominator by linear factors \(1-\omega^jT\) for \(0\le j<2n\). The multiplicities recover the signed integer coefficients. Verify the weight and every syndrome before returning a word.

Every nonzero word of \(I_k\) has \(\ell_1\)-weight at least \(2k+1\). Indeed a word of weight at most \(2k\) can be written as a difference of two words of weight at most \(k\) by partitioning its signed copies. The two words have the same syndrome and must coincide. Its squared coefficient length is also at least \(2k+1\), since \(a^2\ge |a|\) for integers \(a\).

## Passing from decoding to homogeneous minimization

For any nonzero graph word through \(B\), the kernel bound excludes \(y=0\). Since \(B<2M\), \(y\) is a signed monomial. Rotate the pair by \(y^{-1}\) to make \(y=1\). The first component now has syndrome \(S(h)\) and \(\ell_1\)-weight at most \(\|x\|_c^2\le B-M\le k\). A single decoding call either returns this unique candidate or excludes the entire interval. Test its original energy and undo the rotations to recover all ties. With \(M=k\), a signed binary representative of weight \(k-1\) gives squared minimum exactly \(2k-1\) and \(2n\) minimizers, for arbitrary \(k\le n\).

More generally, suppose the supplied chart is a submodule of \(R^{1+t}\) satisfying the checks \(S(x)_j=\sum_l h_{jl}S(y_l)_j\), with squared metric \(\|x\|_c^2+\sum_l M_l\|y_l\|_c^2\) and \(M=\min_l M_l>0\). Additional membership conditions can be checked on the reconstructed point. For \(B\le \min(2k,M+k)\), enumerate the nonzero tuples \(y\) through the energy bound and decode \(x\) from the resulting \(k\) checks. At most \((2tn+1)^{\lfloor B/M\rfloor}\) signed-copy sequences suffice since the total \(\ell_1\)-weight of \(y\) is at most \(\lfloor B/M\rfloor\). This is \(n^{O(\log n)}\operatorname{poly}(\beta)\) for fixed \(t\) and \(B/M=O(\log n)\). Arbitrary invariant metrics or a single native split-prime congruence need not furnish these \(k\) checks and energy bounds.

In the two-block graph of the theorem, when an integral basis in the coefficient chart is supplied instead of \(p,\omega,k,h\), one can recover the data. Intersect with \(y=0\) to obtain \(I\) and solve for one lift \((h,1)\) by integer linear algebra. For \(I=I_k\) the exponent of \(R/I\) is the prime \(p\) and its \(\mathbb F_p\)-dimension is \(k\), by CRT. Factor \(X^n+1\) over \(\mathbb F_p\), test its roots against the integral generators of \(I\), and try its \(n\) roots as possible \(\omega\). All are primitive for this dyadic \(n\). If the corresponding \(k\) odd powers belong to the zero set, equality of the two ideals follows from equality of their indices. Standard finite-field polynomial factorization makes this recognition randomized polynomial time.

## Local density and the prime size

The same minimum bound separates a potential hardness construction from this decoding regime. For a fixed \(k<h<2k+1\), some syndrome has at least \(\binom{n}{h}/p^k\) binary representatives of squared length \(h\), strictly below the lower bound for the nonzero homogeneous minimum. This is a pigeonhole statement about some coset. In particular it supplies neither completions of arbitrary designated bits in a fixed explicit coset nor the other parts of an SVP hardness reduction. Even positivity of the logarithm of this counting bound for unbounded \(n\) and \(h\le2k\) would require \(p<n^2\), since \(\binom{n}{h}<n^{2k}\). Such split primes for infinitely many powers of two would be infinitely many Proth primes. The graph decoder above works with every supplied split prime. [Odd-prime hardness construction and its completion requirement](https://arxiv.org/html/2609.01469v1) · [Infinitude of Proth primes, §6.1](https://research-explorer.ista.ac.at/download/20920/20922/2025_Hoffmann_Charlotte_Thesis.pdf#page=103)

A nonsplit residue field containing the full alphabet has size at least \((n-1)^2\). Indeed its residue degree \(f=\operatorname{ord}_{2n}(p)>1\) is even and \(2n\mid p^f-1\). The two-adic valuation formula gives \(2n\le f\,2^{\max(v_2(p-1),v_2(p+1))}\le f(p+1)\). For \(t=f/2\) and \(p\ge3\), the binomial expansion gives \(p^t\ge t(p+1)-1\) (for \(t=1\) this is equality, and induction proves the rest). Hence \(p^{f/2}\ge n-1\). Merely replacing \(p\) by this residue-field size in the denominator of the pigeonhole bound cannot give a dense coset, since \(\binom nh\le(n-1)^{2k}\) for \(h\le2k,\ n\ge4\). An argument exploiting correlations among extension-field syndromes would require a different count.

## Exact finite replay

At \(n=8,p=17,k=3\), the replay checks all 4,913 syndromes against all 833 integer words of \(\ell_1\)-weight at most three. An independent graph search through squared energy five gives exactly the 16 predicted minimizers. At \(n=256,p=12289,k=M=96\), the supplied coset representative has all 256 coefficients nonzero. Rational reconstruction gives 70 unit coefficients and three coefficients of magnitude two, of total squared length 82. The graph theorem certifies squared minimum 178 and all 512 minimizers. [Python replay](../code/experiments/negacyclic_lee_graph.py)
