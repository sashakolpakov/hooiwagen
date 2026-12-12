# Uniform rank-two reduction at a shrinking golden-ratio margin

Alexander Kolpakov

Let \(\varphi=(1+\sqrt5)/2\). There is an absolute constant \(C_0\) with the following property. Suppose that for some fixed \(K\), at each sufficiently large graph size \(s\) there is a dyadic \(n=2^J\) and prime \(p\) satisfying
\[
 J\le(\log_2(s+2))^K,\qquad
 p\equiv \pm1\pmod {2n},\qquad
 p\le n^\varphi/(s+2)^{C_0}.                                      \tag{1}
\]
Independent Set has a uniform bounded-error quasipolynomial-time reduction using nonadaptive queries for the first squared minimum of ordinary Euclidean free rank-two scalar graphs. Each output graph has dyadic modulus equal to its degree \(N\), and multiplier congruent to one modulo two. Under (1), a bounded-error quantum shortest-vector algorithm for arbitrary written Gram and marking of rank two, in \(2^{O(\log^2 N)}\operatorname{poly}(\beta)\) time, would put NP in bounded-error quantum quasipolynomial time. The logarithmic exponent for the source can depend on \(K\).

The earlier critical window had exponent \(\sqrt2\). At \(\varphi\), the fixed-margin uniform proof samples a syndrome, pins bits of its planted word, and uses a binary matrix to encode a fixed unknown maximum independent set. Here the success probability can decrease with the input size. [Earlier critical window](QUASIPOLYNOMIAL_PRIME_WINDOW.md) · [Uniform fixed-margin proof](UNIFORM_PLANTED_BLOCK_FLOOR.md)

## Margins in the planted law

Set \(S=\lceil\log_2(s+2)\rceil\) and take \(d\) to be the least power of two at least \((s+2)^5\). Fix a sufficiently large absolute integer \(M\), put \(w=MS/J\), and accept a pair only when \(A'+w<\varphi\), with \(A'=\lceil\log_2p\rceil/J\). The polynomial \(X^2-X-1\) makes this an exact rational test. A pair satisfying (1) passes eventually if \(C_0\ge 4M\). Every accepted pair has \(\varphi-A>w\) for \(A=\log_n p\), with \(1\le A<\varphi\) and \(w<1\). Search successive degrees and scan \(p\le n^2\), taking the first passing witness. Thus \(MS\le J\le S^K\) under (1). The prime and finite-field checks cost polynomial time in the last numerical \(n\). Below the fixed threshold for the estimates, solve the finite source sizes directly. Exhaustive search can also run alongside parameter search to ensure termination when a degree is absent at a small size.

Use tag price \(a=\lceil cd\rceil\), with \(c=3/8\) when \(p^5\le n^7\), and \(c=\sqrt5-2\) otherwise. The second ceiling is computable by integer square root. Let \(Q=O(d^2)\) be the Sidon block modulus, \(H_0=2n/Q\) the number of signed sites per block, and \(l=(1+c)d/2+O(1)\) the number of scalar syndrome coordinates. For the planted and uniform syndrome laws \(P,U\), let \(u=U(\mathcal B)\), where \(\mathcal B\) admits an unwanted even tag, and \(V_2=\chi^2(P\Vert U)\). The existing finite bounds give \(P(\mathcal B)\le u+\sqrt{uV_2}\) and
\[
\begin{aligned}
 d^{-1}\log_n u &\le 1-c-A(1+c)/2+O(e),\\
 d^{-1}\log_n(uV_2)&\le [A-1-(A+1)c]/2+O(e),\\
 d^{-1}\log_n[H_0^d/(2p^l)] &\ge 1-A(1+c)/2-O(e),
 \qquad e=(\log_2(2d))/J+1/d .                                    \tag{2}
\end{aligned}
\]
All constants here are absolute. A tag has squared norm at most six, and norm-two tags vanish at none of the selected primitive roots. At higher grades the fixed \(1/100\) zero-fraction bound costs at most \(p^{l/100}\), absorbed by saving \(2a\) residual sites. The factor \((2n+1)^{d-a+6}\) contributes \(O(1/J+1/d)\) beyond its main term after normalization. The other corrections are \(\log_n Q,\log_n(C l)\) and rounding \(l,a\). The sparse-tag lemma uses fixed weight and fixed zero fraction throughout. [Finite tag and mixing bounds (3)–(4)](SHATTERED_PLANTED_BLOCK_FLOOR.md#a-large-fiber-with-no-competing-tag)

For \(A\le7/5\) the three main terms in (2) are respectively at most \(-1/16,-1/4\) and at least \(3/80\). For \(7/5<A<\varphi\) the first is below \(-1/10\), the second equals \(-(1-c)(\varphi-A)/2\), and the third equals \((\varphi-A)/\varphi\). As \(d\asymp(s+2)^5\) and \(J\le S^K\), fixing \(M\) sufficiently large makes \(e/w\) as small as needed eventually. For an absolute \(c_1>0\),
\[
 P(\mathcal B)\le 2^{-c_1 w dJ},
 \qquad
 \Pr[\log_2|\mathcal F_b|\ge c_1 w dJ]\ge1/2 .                     \tag{3}
\]
The second bound counts fibers smaller than \(H_0^d/(2p^l)\). A planted draw conditional on its syndrome is uniform on the fiber.

## Paying for entropy and the integer projection

Reveal the \(d\) signs, the highest position bit of every block, and all low bits below a uniformly chosen remaining bit depth. In a fiber from (3), the chain rule gives conditional Shannon entropy at least \(c_2wd\) on average in the next \(d\) bits for some absolute \(c_2>0\). The signs and highest bits cost at most \(2d\), and \(wJ=MS\) diverges. Since the entropy is at most \(d\), an \(\Omega(w)\) fraction of the contexts have entropy at least \(c_2wd/2\). In each such context the plant lands with probability \(\Omega(w)\) among the atoms of weight at most \(2^{-c_2wd/4}\). This follows by splitting the entropy at that threshold and bounding the two remaining entropies by \(c_2wd/4\) and \(d\). The conditional law on these light atoms has largest probability at most \(2^{-\kappa d}\) for some \(\kappa\asymp w\), since \(\log(1/w)=o(wd)\). Both conditionings enter only the analysis.

For an independent Bernoulli \(s\times d\) matrix, the expected total variation from translating its integer output by any fixed binary \(s\)-vector is bounded by
\[
 s\left[(d+1)^{s-1}2^{-\kappa d/2}
       + O\!\left(\sqrt d\,2^{-\kappa d/8}
                    +\kappa^{-3/2}d^{-1/4}\right)\right].           \tag{4}
\]
After conditioning on the other \(s-1\) rows, take a Hamming-ball fraction \(\rho=c_3\kappa^2\). An absolute \(c_3>0\) suffices because the binary entropy satisfies \(H_2(t)\le C\sqrt t\) on \([0,1/2]\). The one-row Fourier difference has expected squared \(\ell^2\) norm at most \(4\,2^{-\kappa d/4}+C(\rho d)^{-3/2}\). Cauchy–Schwarz over at most \(d+2\) outputs and the triangle inequality over the translated coordinates give (4). [One-row proof](UNIFORM_PLANTED_BLOCK_FLOOR.md#integer-smoothing-with-a-binary-matrix)

Here \(w\ge M S^{1-K}\). Thus \(\kappa d\gg s\log d\), and \(s\kappa^{-3/2}d^{-1/4}=o(1)\). Equation (4) places the planted matrix output plus a fixed unknown maximum-set indicator in the output support with conditional probability \(1-o(1)\). Overall, a YES graph has per-query success probability \(\Omega(w^2)\). The NO false-positive probability is at most the first bound of (3). These statements concern the same planted distribution.

Use \(\lceil S/w^2\rceil\) independent queries and accept if any passes. The extra factor \(S\) absorbs the absolute constant in the success probability. Amplify a bounded-error target solver so the sum of its errors over these queries is at most \(1/6\). The degree guard \(n>32(Q+l\lceil\log_2p\rceil)\) holds uniformly. The score, fractional tag guard and constant number of rounded shears depend polynomially on the actual \(d,a,n\), with absolute exponents. Both prices \(a/d\) stay a fixed distance above \(1/6\). Thus precision is \(O(\log n)\) bits, final degree and modulus satisfy \(N=n^{O(1)}\), and the total time fits the claimed class. [Physical score, compilation and degree padding](UNIFORM_PLANTED_BLOCK_FLOOR.md#from-the-score-to-a-first-minimum-query)

The same arithmetic assumptions suffice for one randomized many-one query. Ordering several sampled depths of one plant allows a successful later assignment to have score exactly zero at earlier depths. The number of depths is \(O(J/S)\) and the score range at each depth is polynomial in \(s,d\). Their combined weights therefore have \(O(J)\) bits. In a separate finite check, all 65,536 signed words on four blocks at degree 256 were evaluated for both thresholds of a two-vertex, one-edge graph. The first depth alone gave no negative score. The combined physical scores attained \(-1/2\) and \(0\) in the objective's units, with the sign and wrap tables checked against the bit objective on every permitted word. This checks the scoring operation on the full normalized word set; the test imposes no prime syndrome and runs no SVP solver. [Single-query proof](SINGLE_QUERY_PLANTED_LEVELS.md) · [Exact finite check](../../../code/research-audits/lee-local-density/check_planted_level_scores.py)

## Exact arithmetic condition

Write \(P_j\) for the least prime among \(1,-1\bmod 2^{j+1}\). Condition (1) for some \(K\) is equivalent to existence of a fixed \(\delta>0\) such that
\[
 \max_{1\le j\le T}\{\varphi j-\log_2P_j\}\ \ge T^\delta
\]
for every sufficiently large integer \(T\). In one direction apply (1) at \(\log_2(s+2)\) just below \(T^{1/K}\). In the other take \(T=\lfloor(\log_2(s+2))^K\rfloor\) with \(K>1/\delta\). This is the same record argument as at \(\sqrt2\), with the new exponent. The existence of those records remains unproved. The reduction gives a conditional consequence for the unrestricted algorithm question. [Prime records and classical distribution bounds](QUASIPOLYNOMIAL_PRIME_WINDOW.md#the-exact-condition-on-successive-prime-records)

## A direct graph encoding without primes

An alternative puts vertices at exponents \(c_i\) and scores graph edges by the physical lags \(c_i-c_j\). Unique sums play a role in classical clique-preserving embeddings into circulant graphs. For SVP the physical Gram must also be positive definite. [Codenotti, Gerace and Vigna, *Hardness Results and Spectral Techniques for Combinatorial Problems on Circulant Graphs*](https://vigna.di.unimi.it/papers/P4.7.pdf#page=3)

Suppose all multisets of \(t+1\) chosen sites have distinct sums modulo \(n\). In the unary coefficient basis let the invariant Gram have diagonal \(\lambda\), with every nonzero off-diagonal interaction supported on differences of chosen sites. Take \(k\) of the sites, signs \(\epsilon_i\), and \(x=\sum_i\epsilon_i X^{c_i}\). For \(1\le t<k\), form the integral word
\[
 x_t=\sum_{|S|=t}\bigg(\prod_{i\in S}\epsilon_i\bigg)X^{\sum_{i\in S}c_i}.
\]
Its monomials have distinct locations modulo \(n\), so \(x_t\ne0\). If two subset locations differ by \(c_i-c_j\bmod n\), uniqueness of the \((t+1)\)-sums forces the exchange of \(i\) and \(j\) in those subsets. The unreduced monomials for this exchange have a common monomial factor. Multiplication by it is an isometry even across a negacyclic wrap. Each original unordered pair occurs in \(\binom{k-2}{t-1}\) such exchanges with the original sign product. Therefore
\[
 q(x_t)=\binom kt\lambda+\binom{k-2}{t-1}(q(x)-k\lambda)>0,\qquad
 q(x)>\left(k-\frac{k(k-1)}{t(k-t)}\right)\lambda .
\]
In particular \(t=2\) excludes a signed word on \(k\ge4\) chosen sites from achieving the axis cost, for any weights on the allowed lags. Additional lags, tracks, or membership constraints in a proper sublattice change the argument. Preserving the combinatorial clique under the embedding alone does not replace the syndrome in the first-minimum reduction.
