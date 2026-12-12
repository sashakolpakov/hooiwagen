# Exact minimum under multiplication and division by the odd parts of rotated binomials

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge2\), and let \(L\) have a positive rational invariant metric and the supplied isometric \(R\)-mark. Supply any nonzero original word \(u\) and a fixed pair of nonzero coprime integers \(a,b\) with \(\max(|a|,|b|)\ge2\). The pair is part of the binary input and the seed can be arbitrarily tall. For every nonreal stride \(\theta=\zeta_{2n}^j\), set \(f_j=a+b\theta\) and let \(d_j=f_j\) when one coefficient is even. When both are odd set

\[
                   d_j=\frac{a+b\theta}{1+\operatorname{sgn}(ab)\theta}.
\]

The \(d_j\) are integral, have odd norm greater than one, and generate pairwise coprime ideals as \(j\) varies modulo \(2n\). In fact the residue of \(\zeta\) retains order \(2n\) at every odd prime, and \(b\) is invertible modulo any odd prime ideal dividing \(f_j\). This gives disjoint odd supports. Write \(s=[\mathbb Q(\theta):\mathbb Q]\). For odd coefficients, \(a^s+b^s\equiv2\bmod4\), so \((a+b\theta)\) contains exactly one copy of the unique prime above two in \(\mathbb Q(\theta)\). This is the ideal of \(1\pm\theta\), whose norm there is two. Equalities of ideals extend to the full field. For mixed parity the norm is already odd.

Every \(d_j\) strictly increases the squared length of **every** nonzero word on its field line. For mixed parity, \(\bigl||a|-|b|\bigr|\ge1\) and the strict triangle bound at every nonreal conjugate gives \(|\sigma f_j|>1\). For odd coefficients, expansion gives at every embedding

\[
 |\sigma d_j|^2
       = |ab|+\frac{(|a|-|b|)^2}{|1+\operatorname{sgn}(ab)\sigma\theta|^2}
       > (|a|+|b|)^2/4\ge4 .
\]

The strict inequality uses \(|a|\ne|b|\), which follows from primitivity and the coefficient-size condition. On a field line the physical energy is a positively weighted sum of squared conjugate moduli. Hence the pointwise inequalities give strict expansion in the actual metric.

## A minimum with no multiplicity or height budget

For each stride determine the largest \(h_j\ge0\) with \(u/d_j^{h_j}\in L\). These valuations can be measured one stride at a time by exact field division and original-coordinate membership. To bound even failed trials let \(S=L\cap Ku\), and put \(H=[S:Ru]\). Saturation and integer linear algebra compute \(H\) and its bit length is polynomial in the written data. Identifying \(u\) with one in its field line makes the inverse of \(S\) an integral ideal of norm \(H\). A divisor is admissible precisely when its ideal divides this integral ideal. Thus \(h_j\le\log_2 H\), and coprimality lets all the maximal powers divide simultaneously. Define

\[
                         u_* = u\big/\prod_j d_j^{h_j}\in L .
\]

The entire signed orbit consists of rational words \(\xi u\prod_j d_j^{z_j}\) for arbitrary integers \(z_j\) and roots of unity \(\xi\). Its intersection with \(L\) consists exactly of \(\xi u_*\prod_j d_j^{k_j}\), all \(k_j\ge0\). Indeed a negative exponent past \(-h_j\) cannot be offset by other strides at any prime witnessing failure of the next division. Conversely all nonnegative products of integral factors preserve \(L\). Strict expansion proves that \(u_*\) and its rotations are precisely the shortest words in this intersection. All the exponents, products, the section index and the original-coordinate calculations have polynomial binary cost in \(n\), the supplied coefficient heights, and the source data. No numerical dependence on \(q(u)/\mu(L)\) or on \(H\) is required.

The same odd normalization remains exact when the orbit includes any fixed multiplicative group of elements supported at two, including signed products of all \(1\pm\zeta^j\) and rotations. More precisely, fix any such element \(c\). Odd integrality forces \(z_j\ge-h_j\), as before, and the dyadic membership condition on \(cu_*\) is independent of every \(k_j\), since the \(d_j\) are dyadic units. Thus if the slice at \(c\) is nonempty it contains \(cu_*\), and every point of that slice with an additional positive exponent is strictly longer. The same argument preserves an unknown first in the combined orbit even without a method to find the best \(c\). The [one-seed circular search](SEARCHING_ALL_WEAK_CYCLOTOMIC_MULTIPLIERS_OF_ONE_WORD.md) and its signed circular-coset subroutine give separate costs for that remaining computation. In particular, allowing all signed weak factors together with all signed \(f_j\) gives the same group as allowing all signed weak factors with all signed \(d_j\).

## A constraint on near-shortest cofactors

For \(y\in L\setminus\{0\}\) and a given \(j\), suppose the odd ideal of \(a+b\theta\) divides the cofactor of \(y\) in its own saturated field line. Then \(z=y/d_j\) is an original word. For odd coefficients the displayed estimate gives \(q(y)>4\mu(L)\). For mixed parity the exact [two-term identity](SEARCHING_BINOMIAL_DIVISORS_OF_A_SHORT_ORIGINAL_WORD.md) gives

\[
              q(y)\ge(a^2-|ab|+b^2)\mu(L)\ge3\mu(L).
\]

This excludes **every** primitive shape with a coefficient of magnitude at least two from the odd cofactor of every word of squared cost strictly below \(3\mu(L)\), regardless of the word's dyadic valuation. The factor three can be attained. For \(n\ge4\) put \(q(z)=\|(1-\zeta)z\|_{\rm coef}^2/2\) on \(R\). The ideal \((1-\zeta)R\) is the even-coordinate-sum sublattice, of squared coefficient minimum two. Thus \(\mu=1\) and \(q(2+\zeta)=\|2-\zeta-\zeta^2\|_{\rm coef}^2/2=3\). The odd cofactor contains \((2+\zeta)\).

The chosen pair is fixed across the strides in the orbit theorem; changing it can introduce common odd primes. The near-shortest exclusion applies separately to every pair. The polynomial calculation gives the exact answer on the whole specified orbit. It supplies an original global first whenever that orbit contains one. General coverage of the union of source-derived orbits remains open.
