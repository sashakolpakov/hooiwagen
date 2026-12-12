# Unnormalized moments of the equal-grade projective ratio

Let \(f\) range over the ordinary physical grade \(q(f)=B>0\) of the dyadic cyclotomic coefficient input. Put \(a(f)=f^2\), \(b(f)=\sigma_3(f)\bar f\), and \(R(f)=b(f)/a(f)\). The equal-grade trace equation recovers the signed orbit from \(R(f)\). At the first shell the full native source is a union of signed orbits. The readouts permit nonnegative rational weights, and a symmetric mark below also applies to subsets of the shell. [Equal-grade ratio and inversion](NATIVE_PAIR_ORBIT_ALIAS.md#an-exact-grade-needs-half-the-moment-degree)

## Linear number of exact field moments

For a trial support bound \(K\ge1\), take the odd integer \(L=2K-1\). First suppose the measure is supported on full orbits and has constant weight within each orbit. Price the following **unnormalized** field sums over the native measure, for \(0\le j<2K\):

\[
 M_j=\sum_f W(f) f_0^2 a(f)^{L-j} b(f)^j .
\]

For a representative \(f\) of a signed orbit, multiplication by \(\zeta^t\) multiplies both \(a,b\) by \(\zeta^{2t}\). The pivot coefficient on that rotation has square \(f_{-t\bmod n}^2\). The contribution of the complete orbit is therefore \(c_f R(f)^j\), where

\[
 c_f=2 W(f)a(f)^L\sum_{i=0}^{n-1} f_i^2\zeta^{-2Li}.
\]

Every coefficient \(c_f\) is nonzero when the orbit weight is positive. Since \(L\) is odd, \(\zeta^{-2L}\) is primitive of order \(n\). Its minimal polynomial is \(X^{n/2}+1\) for \(n\ge2\). The sum could vanish only if opposite coefficient halves have equal squares at every site, making \(f\) divisible by \(1+i\) integrally. Division preserves native membership at the odd prime and halves the energy. At the first shell this is impossible.

If there are \(d\le K\) occupied orbits, the \(K\)-square Hankel matrix \((M_{i+j})_{0\le i,j<K}\) has rank \(d\) over the cyclotomic field. It factors as a full-column Vandermonde matrix, the invertible diagonal of the \(c_f\), and the transpose of the Vandermonde matrix. Its initial \(d\)-square minor is invertible. Solve the \(d\) monic recurrence equations using moments through \(M_{2d-1}\). Its roots are the \(d\) distinct ratios. Every moment uses physical degree \(4K\), the same degree as the Hermitian construction. The number of field moments is \(2K\), and no native count, common normalization factor or conditional word probability is needed.

For a nonuniform measure or a subset of the true first shell replace \(f_0^2\) in each written summand by \(V_L(f)=\sum_i f_i^2\zeta^{-2Li}\). This is the rotation average of the original summand multiplied by \(n\). Under rotation the factor \(V_L\) transforms by the inverse of the common phase of \(a^{L-j}b^j\). The contribution at a ratio is now \(V_L(f)a(f)^L\) multiplied by the total actual rational weight of that orbit. Thus no orientation probability or full-orbit assumption is needed for the Vandermonde proof. The degree is unchanged.

Complex weights can cancel when more than \(K\) orbits are occupied. An extra positive scalar price certifies emptiness and coverage. For the pivot mark use \(E=\sum_f W(f)f_0^2\operatorname{Tr}((f\bar f)^L)/n\), with full orbits. For an arbitrary subset use the unpivoted \(E=\sum_f W(f)\operatorname{Tr}((f\bar f)^{2K})/n\). Both have physical degree \(4K\) and each occupied orbit contributes positively. If \(E>0\), solve for the possible ratio recurrence and check any resulting orbit against the ratio equation, physical energy and original prime. When the source weight and any additional restrictions can be evaluated on the at most \(2n\) words of a decoded orbit, subtract its exact contribution to \(E\). Zero remainder certifies that every occupied orbit was found. An inconsistent fit, excessive degree or positive remainder certifies overflow if the exact moments were given, since support at most \(K\) would have returned every orbit. If every cap below the first positive \(E\) is priced successfully, the first positive grade is the true minimum. A failed recurrence outside the support promise needs a bounded root search. A repeated-root recurrence already certifies overflow. For a squarefree recurrence, scan only to the effective split-prime bound obtained from the denominator and discriminant by the progression argument in the ratio decoder. Under the support promise there is an auxiliary prime in this range where all roots are distinct and split. If no such prime is found or a candidate fails bounded rational reconstruction, the support promise fails. The replay uses the path on which the support promise holds.

## All marks on one integrated filter

The three additive readings are \(F_1(f)=f\), \(F_3(f)=\sigma_3(f)\), and \(F_{-1}(f)=\bar f\). On a written sum-product scalar contraction attach the truncated formal factor

\[
 \exp(T_1 F_1+T_3 F_3+T_{-1}F_{-1})\pmod{(T_1,T_3,T_{-1})^{4K-1}}
\]

on the distinguished physical word, multiplying by \(f_0^2\) at its leaf. The exponential is a formal Taylor polynomial. Its restriction factors across disjoint physical children. The coefficient at exponents \((2L-2j,j,j)\) multiplied by the three factorials gives the mark. The positive pivot scalar uses exponents \((L,0,L)\) and the field trace. To replace the pivot by the invariant mark, include a further additive variable for \(V_L\), truncated after its first power. For the unpivoted positive certificate carry two extra Taylor degrees in \(T_1,T_3,T_{-1}\). In either version the transfer carries \(O(K^3)\) Taylor entries in the cyclotomic field, rather than separately pricing each physical monomial. If it uses conjugated scalar contexts, keep arrays for the conjugated and unconjugated scalar with the same formal mark. A fixed-degree mixed scalar moment transfer can place the marks on one distinguished factor. This extension assumes that the existing contraction can be written on disjoint physical children with the stated weights. It does not reduce the base cost of an unpriced contraction.

Write \(U\) for the integer half-ball at squared cap \(\lceil B/2\rceil\), \(N=|U|\), \(H=2n+1\), and \(P_t(s)=N^{-1}\sum_{u\in U}e_p(ts\sigma(u))\). For a bank of \(r\) independent uniform slopes set \(k(s)=\prod_{i=1}^r |P_{t_i}(s)|^2\). This weight is one at each native word. It is constant on signed rotation orbits of *all* words, since \(U\) is. Ordinary half-ball separation gives expected total foreign weight at most \(H^r/N^{r-2}\) for \(B\le\mu\). Every canonical field coefficient of an individual written mark has absolute magnitude at most \(A=(nB)^{2K}\). Each embedding of \(f\) has modulus at most \(\sqrt{nB}\), both \(f_0^2\) and every embedding of \(V_L(f)\) have magnitude at most \(B\), and inverse Fourier averaging bounds power-basis coefficients by the maximum embedding magnitude. It follows that one bank of foreign mass below \(1/(4A)\) supports exact rounding of **all** marked values from coefficientwise absolute error below \(1/4\) with unit physical weights. For written rational physical weights clear the common denominator and include the maximum resulting absolute weight in \(A\). This needs only a root contraction, without reading physical prefixes or preparing a normalized word state. In the dense regime \(N=\exp(\Omega(n))\), \(B=O(n)\) and \(K=\operatorname{polylog}(n)\), three responses give the strict leakage bound with probability \(1-\exp(-\Omega(n))\) for unit physical weights. The success event also requires the bank to be affordable if it is selected by a contraction test. [Balanced physical splitting](BALANCED_HALF_ARITHMETIC.md)

## Relative leverage of the unfiltered projective Gram

For each ordinary shell \(B\le n/4+1\) fix its positive physical weight and projective feature vectors \(\psi(f)=(a^K,a^{K-1}b,\ldots,b^K)\), independently of the native prime. Let \(G\) be the entire weighted Gram and \(G_p\) its restriction to genuine native words. Whiten on the image of \(G\). The trace of the whitened native Gram is the sum of the ordinary leverage scores of the native rows. The sum of those scores on the entire shell is \(\operatorname{rank}G\le K+1\). Each fixed nonzero word is native at any root for at most \(O(\log n)\) primes in \([2^{n/4},2^{n/4+1})\), by its nonzero cyclotomic norm. Averaging the native leverage over split primes then gives at most \((K+1)2^{-n/4+o(n)}\), even if a prime selects any root. Use the union over all bounded grades, root choices if desired, and any quasipolynomial prime-independent feature pools. Markov's inequality shows that for any fixed \(c<1/4\), outside a fraction \(2^{-(1/4-c-o(1))n}\) of split primes,

\[
                    0\preceq G_p\preceq 2^{-cn}G .
\]

This applies at the genuine first occupied shell because the norm bound and leverage estimate hold on every tested grade through the cap. Thus a Gram-relative approximation of the unfiltered aggregate can erase the entire native component at every feature direction while remaining within its allowed tolerance. Exact scalar arithmetic or an input-dependent half-ball filter can evade the relative-error bound. [Prime count and norm charging](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Width of a conditional light regression after aggregation

The following bound is for approximation of the *input characters* to an integrated kernel by posterior-dependent reference spans. It applies to the positive diagonal trace of the ratio Gram. It still permits exact signed cancellation at the root by a different computation.

With the two squared responses above, define the probability law \(\nu\) on \(\mathbb F_p\) whose characteristic function is \(k\), using the independent light differences in the two responses. On almost every split prime in the stated dense interval, \(\mu>.03n\). The ball through \(.03n\) has cardinality at most \(2^{(.18+\log_2(65/63))n}<2^{.226n}\), by the ordinary theta bound at tilt \(1/64\). Norm charging and the split-prime count prove the claim. At \(B=\mu\), the signed units of weight \(\lfloor .015n\rfloor\) give \(N\ge2^{(.12736-o(1))n}\). For two random slopes,

\[
 p\|\nu\|_\infty\le1+\sum_{s\ne0} k(s),\qquad
 \mathbb E\sum_{s\ne0}k(s)\le(p-1)(H/N)^2=2^{-\Omega(n)}.
\]

Consequently \(p\|\nu\|_\infty\le2\) with exponentially high probability, even though only the already aggregated light law is used. More independent responses cannot increase this supremum bound on a good pair.

Allow an arbitrary randomized posterior label \(b\) on this light law, with probability \(q_b\) and conditional law \(\nu_b\). The posterior can use much more than named linear counters. In its bin choose any reference space \(S_b\subset L^2(\nu_b)\) of rank \(r_b\). Denote by \(\Pi_b\) its orthogonal projector and \(\chi_s(h)=e_p(sh)\). For an orthonormal basis of \(S_b\), Parseval gives

\[
  \sum_s\|\Pi_b\chi_s\|^2\le r_b p\|\nu_b\|_\infty .
\]

Indeed for one unit basis vector \(u\), summing \(|\langle u,\chi_s\rangle|^2\) gives \(p\sum_h|u(h)|^2\nu_b(h)^2\le p\|\nu_b\|_\infty\). Since \(q_b\nu_b\le\nu\) pointwise, for any child set \(A\) of physical records, with maximum multiplicity \(H_A\) at each additive score, one obtains

\[
 \sum_b q_b\frac{1}{|A|}\sum_{x\in A}\|\Pi_b\chi_{\sigma(x)+c}\|^2
 \le \frac{2H_A}{|A|}\sum_b r_b .
\]

The choice of all spaces, posterior labels and shifts may depend on the actual prime. The bound also applies to a regularized projector dominated by \(\Pi_b\). Take one actual Cartesian transition of the coefficient shell, splitting at least \(n/3\) positions to each child and giving the two children grades \(\lfloor B/2\rfloor,\lceil B/2\rceil\). Both clouds have exponential population by their signed-unit subfamilies. Each has multiplicity at most \(2n+1\), from the integer obtuse-set bound. The positive mark \(w(f)=\operatorname{Tr}((f\bar f)^{2K})/n\) is a trace of the ratio Gram diagonal. It lies between \(B^{2K}\) and \((nB)^{2K}\) by Parseval, Jensen and the embedding upper bound. Weighting the transition by this very mark can increase projected fractions by at most \(n^{2K}\). At polylogarithmic \(K\), a quasipolynomial total reference dimension therefore captures exponentially little average character energy on either side. The average product of the two residual deficits is at least one minus their two captured fractions. Thus this particular positive residual certificate cannot be small on the marked transition, even when all light words have already been summed and the posterior choice is unrestricted. The remaining possibility is arithmetic cancellation or an input-selected restriction of the actual main source. [Global posterior residual bound](GLOBAL_POSTERIOR_GRAM_LIMIT.md)

For a rule that keeps only one attractive bin, the same bound before averaging is \(2n^{2K}H_A r_b/(q_b|A|)\) on the marked fraction. A bin of quasipolynomial rank that captures a constant fraction of this transition's character energy must have exponentially small original probability. The bound leaves open a direct sampler for such a rare conditional law with a separate native-separation certificate.

## Finite aggregated replay

At \((n,p,\omega)=(16,641,160)\) and grade four, the light transfer counts 513 words in the half-ball. An input slope order starts at 1 and runs through 4. Arb verifies a maximum absolute coefficient contamination bound below \(0.000897\) after those four responses, counting the six pivot-weighted field moments and the positive trace together. The stop condition uses only the nonzero residue bins. Rounding certifies the six moments, exact Prony finds a degree-three recurrence, and the trace-normalized ratio decoder recovers 96 verified words. The positive trace is 1,323,696 and the decoded orbits account for all of it. The independent finite native audit agrees. This replay uses a small numeric prime histogram for the physical moments, with only the 7,282 nonzero pivot terms inserted. It tests the aggregate and its rounding, and does not establish a scalable way to contract it at large primes. [Replay](../code/experiments/aggregated_projective_ratio_moments.py)
