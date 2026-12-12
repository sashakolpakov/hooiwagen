# Reading a shared target by dyadic shifts and their adjoints

For two children with integer score polynomials, a family of changes of the shared label has a known contribution to the join parity. One can discover the shifts even when their magnitudes and the numbers of child records are exponential. The calculation uses evaluations of the two children and does not require earlier empty scores.

## The pairing

Work over \(k=\mathbb F_2\). For a requested integer target \(t\), let \(F(X)=L(X)\) and \(G(X)=X^tR(X^{-1})\) be the aligned Laurent histograms of the children. Their coefficients are \(f_u,g_u\). The desired parity is \(\langle f,g\rangle=\sum_{u\in\mathbb Z}f_ug_u\). Filters on either child, including a named grade and physical marks, belong inside its polynomial. A native residue target on a bounded integer lift can be handled by summing the separately priced carry targets. All grade or score splits used must also be priced and summed.

For any integer \(b\) let \(T_b\) send a coefficient at \(u\) to \(2u+b\). Its transpose sends the coefficient at \(2u+b\) back to \(u\) and ignores the other parity. Hence \(\langle f,(T_b+T_b^{\mathsf T})f\rangle=0\), by finiteness of the two sums and characteristic two. For a known diagonal operator \(C\) whose applied histogram and pairing can be priced, the identity

\[
 g=Cf+\sum_{b\in S}(T_b+T_b^{\mathsf T})f                         \tag{1}
\]

gives \(\langle f,g\rangle=\langle f,Cf\rangle\). For the odd-index projection the answer is \(F'(1)\), since \(\sum_{u\ {\rm odd}} f_u^2=\sum_{u\ {\rm odd}} f_u\). A small explicitly paid menu of \(C\)'s can be tried. A supplied correction with a known pairing may likewise be subtracted from the right child.

Assume the Laurent evaluation circuits for \(F,G,CF\) and their common support bound \([-H,H]\), \(H\ge1\), are given. A digit transfer can evaluate the histograms and their first derivatives when its required energy, score and mark counters are priced. In a circuit, differentiate by the product rule, using a division-free Laurent circuit on nonzero points or an implementation that handles its removable poles. The success condition is that (1) holds with at most \(s\) distinct shifts of one common parity. Both parities are tried. Under this condition the bounded-error algorithm below returns the parity in \(2^{O(s)}\operatorname{poly}(S_{\rm in},\log(2+H),\log(1/\delta))\) bit time for polynomial-cost circuits, where \(S_{\rm in}\) includes the evaluation cost parameters. On other inputs it can return inconclusive. Any verified fit, even one with more shifts than the discovery budget, suffices. If \(F=0\), the join parity is zero. Test this preliminary identity at a fresh field point with its own error allowance.

## A quartic with an unknown sparse polynomial as root

Write \(b=2k+\epsilon\), \(\epsilon\in\{0,1\}\), \(P(X)=\sum X^k\), and \(V^*(X)=V(1/X)\). Put \(U=G-CF\), \(A=X^\epsilon F(X^2)\), and \(B=\Lambda_\epsilon F=\sum_u f_{2u+\epsilon}X^u\). The two terms in (1) give

\[
 U=A P^2+B P^*.
\]

The square uses the binary coefficients of \(P\). For every Laurent \(F\) in characteristic two,

\[
 (\Lambda_1 F)(X^2)=F'(X),\qquad
 (\Lambda_0 F)(X^2)=F(X)-XF'(X).
\]

At a nonzero field element take its unique square root to evaluate these sections. Squaring the equation for \(U\) and combining it with its reciprocal gives

\[
             A^* A^2 P^4+B^2 B^* P+(A^*U^2+B^2 U^*)=0.          \tag{2}
\]

This uses no division by \(B\). Away from zeros of \(A,A^*\), (2) supplies at most four values of \(P(z)\). It can have spurious roots.

Every \(k\) of a fit satisfies \(|k|\le R=3(H+1)\). Indeed, if \(K=\max |k|>R\), use the direction of an endpoint attaining \(K\). In that direction the extremal term of \(AP^2\) has magnitude of its exponent at least \(2K-2H-1\). The extremal coefficient of a product is nonzero. All exponents of \(BP^*\) have absolute value at most \(K+(H+1)/2\), and those of \(U\) have absolute value at most \(H\). This contradicts the identity for \(U\).

## Acquiring all the integer shifts

Let \(L_0=s4^{2s}\), for \(s\ge1\). Choose distinct small odd primes \(l\). In a binary extension containing an element \(a\) of order \(l\), choose a random nonzero offset \(\beta_l\) and evaluate (2) at \(\beta_l a^j\), \(1\le j\le2s\), including the reciprocal data. Check that all leading coefficients are nonzero. A uniformly sampled offset in a field of cardinality much larger than \(s(H+1)\) passes with probability at least one half by the Laurent root bound when \(F\ne0\). Retry with fresh offsets and an explicit failure flag at the confidence cap. A multiple of \(l-1\) of size \(O(l+\log(s(H+1)))\) suffices as extension degree. Construct the extension by irreducibility tests. Powering a random nonzero element to the group order divided by \(l\) supplies an order-\(l\) element with probability \(1-1/l\). The fields for different primes need no common embedding.

Enumerate at most \(4^{2s}\) lists of the candidate moment values. At a prime avoiding every difference between distinct exponents of \(P\), the true moments are

\[
           P(\beta_l a^j)=\sum_k\beta_l^k(a^k)^j .
\]

The nodes \(a^k\) are distinct and the nonzero weights include the offset. The first \(2s\) consecutive positive moments suffice for sparse Prony. The leading square Hankel block of the true order factors as an invertible Vandermonde, a nonsingular diagonal, and its transpose. The minimal recurrence therefore has that order, with roots exactly the nodes. For every candidate list keep a recurrence of order at most \(s\) only if it has that many distinct roots among the \(l\) written powers of \(a\). Pool these roots' residues into \(R_l\), of size at most \(L_0\). The only logarithms of field elements required here are found by scanning that small subgroup. Every true \(k\bmod l\) belongs to the pooled list at every such good prime. The product of bad primes is at most \((2R)^{\binom{s}{2}}\), by charging each to an exponent difference. The offsets and candidate moments need not agree between primes.

One integer polynomial recovers all exponents from the pooled lists. Set \(d=4L_0\) and impose \(Q(a)=0\bmod l\) for all \(a\in R_l\) on the \(d+1\) integer coefficients of \(Q\). Scale coefficient column \(i\) of this full-rank lattice by \(R^i\). For \(M=\prod l\) its determinant is at most \(M^{L_0}R^{d(d+1)/2}\), since each linear congruence costs at most \(l\). Integer normal form builds the lattice. LLL with the \(2^{d/4}\) determinant guarantee and Cauchy–Schwarz give a nonzero polynomial with

\[
 \max_{|x|\le R}|Q(x)|
   \le \sqrt{d+1}\,2^{d/4}\,M^{L_0/(d+1)}R^{d/2}.
\]

Choose \(\log M\ge20(d+1+s^2)\log(12R)\). The displayed bound is strictly less than \(M/(2R)^{\binom{s}{2}}\). This lower-bounds the matching prime product for each true \(k\), so \(Q(k)=0\) over the integers. A sieve to a bound polynomial in the required \(\log M\) supplies enough primes by the prime number theorem. Factor \(Q\) over the rationals to obtain at most \(d\) candidate integer exponents. A smaller degree and prime budget suffice whenever the measured scaled vector satisfies the same strict shortness test. If dropping empty lists in this version, compute the matching floor with the product of the retained primes. An unmet measured test is inconclusive. [Exact residue-list interpolation](ENERGY_WEIGHTED_STRIDE_WINDOWS.md)

Finally form a Laurent column \((T_{2k+\epsilon}+T_{2k+\epsilon}^{\mathsf T})F\) for each candidate and solve for binary coefficients fitting \(U\). Use a fresh uniform nonzero element of a binary field of degree at least the number of candidate columns plus \(O(1+\log(H+R)+\log(1/\delta))\). Every column has exponents of absolute value \(O(H+R)\). Multiplication by a common monomial followed by the univariate root bound, summed over all binary column combinations including \(U\), preserves all formal relations except with probability at most \(\delta\). Expand the values in a binary basis and solve over \(\mathbb F_2\). Conditioning on acquisition fixes the columns before the fresh draw. Divide the total error budget among branches, bounded field construction attempts and identity tests. The number and maximum of the small primes, extension degrees, integer polynomial dimensions and coefficient bit lengths are polynomial in \(L_0,s,\log(H+2)\) and the confidence bits. Standard finite-field factoring, integer polynomial factoring and lattice arithmetic give the stated bit cost. Testing all candidate columns together avoids an additional search over subsets.

On an isolated physical word, enough of the required marked child queries and grade/score splits must pass to determine its encoding. Each successful linear combination of bit parities gives one equation. If \(r\) bit directions remain free, check \(2^r\) candidates in the original problem. This charges all fits used in readout. A covering condition for those fits on arbitrary native inputs remains open.

## A dense positive-register replay

Write \(N=2^{52}\). The left register is one occurrence of 1 and one occurrence of each \(8i+4\), \(0\le i<N\). The aligned right register is one occurrence of 1 and, for each of two integer multiples of eight \(b\), the three branches

\[
                  2+b,\qquad 16i+8+b,\qquad 4i+2-b/2 .
\]

These are nonnegative physical multiplicities on signed integer labels. The finite arithmetic-progression registers have circuits of size polynomial in \(\log N+\log(2+|b|)\). This is a constructed integer-target join.

The acquisition routine receives child evaluations, the odd part of the left polynomial, a written support bound, and shift-count cap two. It receives neither the shifts nor the matching label. With 39 small primes per parity branch, the even branch tried 639 moment tuples and imposed 77 integer congruences. Its measured degree-two interpolant gave the two exponents \(-549755814052,2199023255668\); a fresh binary fit returned the shifts \(-1099511628104,4398046511336\). The odd branch tried 32 moment tuples and produced no surviving residue lists. The replay uses fixed seeds. An independent check clears the finite geometric denominators of the actual polynomials and tests the resulting sparse Laurent identity exactly. The measured prime budget sufficed for this fixture; the generic budget is larger.

The odd-index projection contributes one. Independently, all nonsingleton left records are 4 modulo eight. Apart from the shared singleton, the right branches are 0 modulo eight or 2 modulo four, so the only match is the pair of singleton records. Direct small versions with \(N=4,16,64\) gave this same count with 38, 158 and 638 distinct nonzero raw discrepancies. In the growing family there are at least \(N\) nonzero discrepancies from pairing the long left branch with right label 1. With no earlier-score controls, a single raw unmarked filter over a prime large enough to preserve the support and positive counts needs at least \(N\) roots to cancel them. The fixture also has the elementary residue-class proof just given. [Run the replay](../code/experiments/dyadic_adjoint_join.py) · [Earlier-score cancellation](PRIOR_SCORE_DISCREPANCY.md)
