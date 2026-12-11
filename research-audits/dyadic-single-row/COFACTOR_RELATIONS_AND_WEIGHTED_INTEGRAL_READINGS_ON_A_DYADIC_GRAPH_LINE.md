# Cofactor relations and weighted integral readings on a dyadic graph line

Let \(n\ge 2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[X]/(X^n+1)\), and \(\pi=1-X\). Write \(q_0\) for the squared power-basis norm, equal to the mean squared modulus over all complex embeddings. The input is the graph \(y=Hx\bmod QR\) on \(R^2\), with \(Q\ge2\) dyadic, and a rational positive quadratic form \(G\) on the ordinary coefficient space. Use rational bounds \(\lambda I\preceq G\preceq\Lambda I\) and write \(\kappa=\Lambda/\lambda\). Such bounds with only a constant factor of slack in the condition number can be found by bisection with rational positive-definiteness tests. The task is to find every nonzero shortest word in the original metric.

The following certificates use arbitrary integral polynomial coefficients in both tracks. They include a case with a nonprincipal line and growing rational contraction in which every rational multiplier produces words of cubic grade \(\Omega(n^4)\). One four-term integral relation suffices there. The lower-modulus line test and the rational-contraction search were established for a scalar first coefficient in the earlier graph optimizer. [Lower-precision line and exact search](OPTIMIZING_LARGE_WIDTH_DYADIC_GRAPHS_BY_AN_EXACT_LINE_AT_LOWER_PRECISION.md)

## Recovering the line and its integral parameter

Try \(Q=mD\) with \(m,D\) powers of two and nonzero \(a,b\in R\), \(b(1)\) odd. With \(C=q_0(a)+q_0(b)\), require
\[
              bH=a\bmod mR,\qquad m>D C\sqrt{\kappa}.                 \tag{1}
\]
The word \(D(b,a)\) is feasible. Every minimum therefore has cubic grade at most \(\kappa D^2 C\). Each coefficient of \(by-ax\) is divisible by \(m\) and has absolute value at most \(\sqrt{C(q_0(x)+q_0(y))}\), by Cauchy–Schwarz with the signed convolution rows. Consequently all minima are on the exact line \((bz,az)\), \(z\in K\). For a budget \(l\) on the total number of nonzero coefficients in \(a,b\), enumerate positions and signed integers of absolute value less than \(\sqrt m\), as implied by (1). This costs \((2nQ)^{O(l+1)}\operatorname{poly}(\beta)\) for binary input length \(\beta\), including unsuccessful trials. The method also verifies a given pair at polynomial bit cost.

Form \(P=aR+bR,\ J=P^{-1}\), and \(J'=\{z\in J:(a-bH)z\in QR\}\). These are computed by integer normal forms using ordinary multiplication matrices. The definition of \(J'\) is independent of the selected lift of \(H\) because \(bz\in R\). At every odd prime \(J'=J\) locally. At the dyadic prime \(b\) is a unit, so \(J_\pi=R_\pi\). From (1) one gets \(DJ\subseteq J'\subseteq J\). Thus \(J'=\pi^uJ\) for \(0\le u\le n\log_2D\), and \([J:J']=2^u\) determines \(u\) without a scan over quotient labels.

Put \(\delta=1+X^{n/2}\), with \(\delta R=\pi^{n/2}R\) and \(|\sigma\delta|^2=2\) at every embedding \(\sigma\). Write \(u=t(n/2)+s\), \(0\le s<n/2\). The normalized parameter lattice is
\[
                  J_s=\delta^{-t}J'=\pi^sJ,\qquad
                  \delta J\subseteq J_s\subseteq J .
\]
The multiplication by \(\delta^t\) on the cube is a scalar times a real orthogonal operator. In particular the quadratic form \(2^{-t}G(\delta^t\,\cdot)\) has the original bounds \(\lambda,\Lambda\), including for a dense form without shift symmetry. This Gaussian-integer normalization leaves at most a factor of two in the cubic incumbent. Among pure dyadic principal factors \(\gamma\) having constant complex modulus, the valuation step \(n/2\) is minimal: constant modulus implies \(\gamma\bar\gamma\in\mathbb Q_{>0}\), hence \(n\mid 2v_\pi(\gamma)\).

Choose \(v_0=1\) for \(s=0\) and \(v_0=\delta\) otherwise. Since \(P\subseteq R\), \(1\in J\) and \(v_0\in J_s\). Set
\[
 W_\sigma=|\sigma a|^2+|\sigma b|^2,\qquad
 B=\frac{G(\delta^t b v_0,\delta^t a v_0)}{2^t\lambda}.
\]
For every normalized minimizing parameter \(z_*\in J_s\),
\[
             \operatorname{av}_\sigma W_\sigma |\sigma z_*|^2\le B,
             \qquad B\le \kappa q_0(v_0) C\le 2\kappa C.               \tag{2}
\]
The first inequality follows by comparison with \(v_0\) and the lower metric bound. The second uses the constant modulus of \(v_0\). One may replace \(B\) by any smaller verified incumbent in the same units. All normalized physical outputs are transported back by the actual factor \(\delta^t\).

## Selecting integral readings jointly

Compute the actual inverse ideal \(F_s=J_s^{-1}=\pi^{-s}P\). Suppose an input procedure gives a finite nonempty list of nonzero \(f_j\in F_s\), with its formation cost charged. Every \(f_j z\) is integral on \(J_s\). For a nonnegative integer grade budget \(K_0\) use the sufficient test
\[
  \min_{\lambda_j\ge0,\ \sum_j\lambda_j=1}\ 
      \max_\sigma \sum_j\lambda_j\, B\,\frac{|\sigma f_j|^2}{W_\sigma}
                       \ \le K_0 .                                     \tag{3}
\]
Indeed, averaging first over the \(f_j\) and then over the embeddings in (2) gives \(\sum_j\lambda_j q_0(f_j z_*)\le K_0\). Some nonzero integral reading of each minimizing parameter has grade at most \(K_0\). This need not be the same reading for all minima. Complex conjugate places give identical rows in (3).

Here is an implementable test, including equality in (3). Approximate each entry \(B|\sigma f_j|^2/W_\sigma\) from above with rational additive error at most \(1/2\). Solve the rational linear feasibility problem for these upper entries at threshold \(K_0+1/2\). Every instance satisfying (3) passes. Every accepted instance has true weighted mean reading grade at most \(K_0+1/2\) for every \(z_*\), which suffices since the individual grades are integers. Intersect the simplex with the halfspaces and take a vertex. It has at most \(1+n/2\) positive weights: on its positive coordinates the simplex equality and the active embedding inequalities must have full column rank. Rational linear programming takes polynomial bit time in the listed entries. For precision, write \(a\) in its power basis. Every conjugate is bounded by its coefficient one-norm \(U\), and \(|Na|\ge1\) gives \(|\sigma a|\ge U^{-(n-1)}\). Thus \(W_\sigma\) is bounded away from zero in polynomially many bits. Use the coefficient one-norms of numerator and denominator-cleared \(f_j\), and the bit height of rational \(B\), to bound the numerator and its precision requirements. Certified approximations of the \(2n\)-th roots of unity and rational interval arithmetic give the upper entries in polynomial time in \(n\) and the written list height. All ideal, exponentiation and basis computations above have polynomial bit sizes, since \(u\le n\log_2 Q\) and \(\pi,\delta\) have bounded coefficient one-norms.

For every nonzero integer \(h\in R\) of grade through \(K_0\) and every positively weighted \(f_j\), compute \(z=h/f_j\). Check \(z\in J_s\), form \(\delta^t(bz,az)\), and check the integral pair and original congruence. Compare the exact \(G\)-grades, keeping all ties and removing duplicates. Each original first occurs and every accepted word belongs to the input graph. The integer ball is covered by at most \((2n+1)^{K_0}\) strings of signed unit steps and zero padding since integer one-norm is bounded by squared norm. Thus the additional word search costs \(n^{O(K_0+1)}\operatorname{poly}(\beta,\text{list height})\) for each passing certificate. Failure of a trial only discards that test. A single passing test decides the whole graph.

## Obtaining relations before the winner is known

One deterministic list is all nonzero integer polynomials on a bounded number of positions with bounded signed coefficients that belong to \(P\), tested by HNF. One can instead test \(F_s\) directly, including fractional candidates specified by a common denominator. A second list supplies a quantitative coverage guarantee from short sums. For \(1\le k\le n\) take all \(N_k=2^k\binom nk\) polynomials with exactly \(k\) distinct signed unit coefficients. Bucket by their actual residues modulo \(P\), using the ideal basis. If there are at most \(N_k/2\) occupied buckets, the nonzero differences within buckets yield a probability distribution on \(P\) with
\[
                    \mathbb E|\sigma f|^2\le4k\qquad\text{for all }\sigma.
\]
To prove this, draw \(U\) uniformly from the full table and \(U'\) independently uniformly within its bucket conditional on that bucket. Sign cancellation gives \(\mathbb E|\sigma U|^2=k\). Conditional variance shows \(\mathbb E|\sigma(U-U')|^2\le2k\). The probability of equality is the number of occupied buckets divided by \(N_k\); conditioning on inequality costs at most two. Distinct polynomials are distinct elements of the field. All weights are computable from bucket sizes. In particular \(N_k\ge2NP\) is sufficient; measuring the occupied buckets can succeed at larger index. Test (3) on the actual difference list. For example the resulting mean proves (3) whenever \(4kB\le K_0\min_\sigma W_\sigma\). This uses the same signed-collision and archimedean mean argument as the two-sided ideal transfer, now in the recovered cofactor with the weights \(1/W_\sigma\). Earlier short generators for odd ideals address simultaneous generation of the whole ideal. The reading test requires only verified multipliers and a bound on their joint weighted mean. [Signed collisions and deterministic compression](TWO_SIDED_IDEAL_PERTURBATIONS_OF_WIDE_SPLIT_PRIME_WINDOWS.md) · [Short generators for small odd ideals](TWO_SHORT_GENERATORS_FOR_SMALL_ODD_IDEALS.md)

The full signed table and all pair differences cost \(n^{O(k)}\operatorname{poly}(\beta)\) bits of computation. For fixed \(l\), polynomial numerical \(Q\), and \(k,K_0=O(\log n)\), all trials, linear programs and original-word checks fit \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) deterministic bit time. Short-support dictionaries with a fixed coefficient bound and a fixed number of positions take polynomial time. All caps, including the enumerated support and coefficient budgets, are imposed before any trial.

The joint test can pass when every singleton in the actual inverse ideal fails at the same budget and incumbent. For \(n\ge4\), put \(\omega=X^{n/4},\ b=1,\ a=1-\omega,\ H=a\bmod 8R,\ m=Q=8,\ D=1\). Give the graph the metric \(G(x,y)=2q_0(x)+q_0(y)\) and use its sharp bounds \(1,2\). Then \(C=3,\ B=4,\ F_s=R\), and \(W_\sigma=3\pm\sqrt2\). At \(K_0=2\) equal weights on \(1,a\) make the left side of each embedding inequality exactly \(2\). For a singleton \(f\) its maximum entry is at least \(B q_0(f)/C\), by averaging against \(W_\sigma\). This is at least \(8/3\) whenever \(q_0(f)\ge2\). The remaining nonzero elements are signed roots, for which the maximum is \(4/(3-\sqrt2)>5/2\). Hence even the relaxed rational singleton test fails throughout \(R\). This comparison concerns the stated certificate on an explicitly solvable graph.

## A nonprincipal example with rational contraction of order \(n^2\)

Take an increasing dyadic integer \(h>128\), put \(n=2^h\), and set
\[
  f_1=260-X^{n/128},\qquad f_2=4-X^{n/h},\qquad
  p_2=4^h+1=n^2+1,\qquad f=f_1 f_2 .
\]
The ideal \(P_{257}=(257,f_1)\) is the single nonprincipal prime of norm \(257^{n/128}\) obtained by extending the root \(3\bmod257\) from \(\mathbb Q(\zeta_{256})\). Its nonprincipality and the denominator-energy bound giving \(\mu(P_{257}^{-1})=1\) in the cubic metric are proved in the earlier example. [The \(257\)-prime calculation](DENSE_DYADIC_CHECKS_WITH_A_SMALL_BINARY_IMAGE_AND_A_NONPRINCIPAL_FIRST_LINE.md)

Put \(a_0=2\cdot257p_2,\ a=a_0(2+X),\ b=a+f\). Both \(a,b\) are nonconstant, \(b(1)\) is odd, and \(f\) has four terms and \(\|f\|_1\le1305\). For all sufficiently large \(h\),
\[
             (a,b)=P=P_{257}(f_2),\qquad P\cap\mathbb Z=257p_2\mathbb Z.
                                                                         \tag{4}
\]
Indeed \(f_2\) divides \(p_2\), by \(X^{(n/h)h}=-1\), and \((f_2)\cap\mathbb Z=p_2\mathbb Z\): in the degree-\(h\) subring, evaluation at \(4\) identifies the quotient by \(4-X^{n/h}\) with \(\mathbb Z/p_2\), and \(R\) is free over that subring with a basis containing \(1\). No prime over \(p_2\) divides \(f_1\) eventually. Its lower-field norm is the fixed integer \(260^{128}+1\), while the integers \(4^h+1\) here are pairwise coprime Fermat numbers. They are also coprime to \(257\). The norm \(2^n+1\) of \(2+X\) is another Fermat number, distinct from \(4^h+1\) on each trial, and eventually coprime to \(260^{128}+1\) and \(257\). Consequently the primes of \(2+X\) make no contribution to \((a,f)\). The prime over two makes no contribution either. At \(257\) the gcd is \((257,f_1)\) locally; at primes over \(p_2\) the gcd is \((f_2)\) locally; elsewhere it is the unit ideal. This proves the product in (4). Its coprime factors have relatively prime rational contractions, giving the contraction there. Multiplying by the principal factor preserves nonprincipality. The assertions do not require \(p_2\) prime.

Take bounded \(\kappa\), \(D=n\), \(m\) the least dyadic integer strictly exceeding \(DC\sqrt\kappa\), and \(Q=mD\). Take every lift of \(a/b\bmod mR\) to modulus \(Q\). From \(H,Q,G\) alone the fixed-support search in (1) examines the true \(a,b,m\), and \(Q\) is polynomial in \(n\). Search four-term \(f\)'s with coefficient magnitudes at most \(1305\) in \(P\); this includes \(f_1f_2\). Uniformly \(W_\sigma\ge a_0^2\) since \(|2+\sigma X|\ge1\), and \(C/a_0^2=O(1)\) by the triangle inequality and \(\|f\|_1\le1305\). Thus (3) holds for this singleton at an absolute constant times \(\kappa\), computable from these bounds. All these graphs admit deterministic polynomial-time exact optimization, including every shortest tie for the dense rational metric. The polynomial exponent furnished by this particular ball can be large.

On these same graphs every nonzero rational multiplier \(\nu\in F_s\) is an integer multiple of \(257p_2\). Indeed \(s<n/2\) and \(v_\pi(\nu)=nv_2(\nu)\) preclude a rational dyadic pole; all odd requirements are those of \(P\). Every nonzero normalized \(z\in J_s\) has \(f_2z\in P_{257}^{-1}\), hence \(q_0(f_2 z)\ge1\). Since \(\max_\sigma|\sigma f_2|\le5\), it follows that \(q_0(\nu z)\ge (257p_2)^2/25\), also on the true first shell. Thus the polynomial search changes which integral readings it acquires even on the original minimizing words. The normalized minimum of this nonprincipal unary class is not asserted to grow with \(n\).

In general, if all integral readings \(fz_*\) are tested only through a small cubic cap, a successful nonzero reading still satisfies \((fz_*)\subseteq(z_*)J_s^{-1}\), the latter ideal representing the inverse class of \(J_s\). The known count of ideal divisors of bounded ordinary coefficient words limits coverage over the canonical unitary classes, even for input-dependent choices of multipliers. The sufficient certificate above gives a class-dependent search. [Native integral-reading class count](CLASS_COVERAGE_OF_ROUNDED_TENSOR_TREES_IN_NATIVE_READINGS.md)
