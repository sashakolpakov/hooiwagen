# One shifted norm curve gives an absolute tower reading

Let \(f\) be a nonzero native word in \(R=\mathbb Z[\zeta_{2n}]\) with coefficient energy at most \(B\), where \(n\) is dyadic and \(p\equiv1\bmod 2n\). Fix the original root \(\omega\bmod p\). Let \(f_j\in\mathbb Z_p\) be its evaluations at all \(n\) lifted split sites. Denote by \(Z\) the sites with \(p\mid f_j\) and set \(s=|Z|\). The original site belongs to \(Z\). Since the field norm is a nonzero rational integer, Parseval and the geometric-mean bound give
\[
                      1\le s\le \log_p|Nf|\le (n/2)\log_p B .
\]
This bound is unconditional for the physical coefficient metric.

Fix a desired digit depth \(h\ge1\) and put \(H=sh+1\). Assume \(p>s+H-1\). For the one unknown word consider the rational integer values
\[
                  N(f+pt)\bmod p^{s+H},\qquad
                           t=0,1,\ldots,s+H-1.
\]
For any one collection of correct values there is a polynomial-bit algorithm which returns at most \(s\) residues and includes \(f(\hat\omega)/p\bmod p^h\) among them. This does not require knowing the locations of the other zero sites, the valuations at those sites, the unit factors of \(Nf\), or a labeling of any of the roots.

**Proof.** Over \(\mathbb Z_p\) the normalized polynomial is
\[
 G(T)=p^{-s}N(f+pT)
      =\left(\prod_{j\notin Z}(f_j+pT)\right)
        \prod_{j\in Z}(T-r_j),\qquad r_j=-f_j/p .
\]
The factor in parentheses is a unit constant modulo \(p\). Its coefficient of \(T^a\) is divisible by \(p^a\). Thus \(\deg (G\bmod p^H)\le s+H-1\), independent of the ambient degree whenever this bound is smaller. Dividing the observed norms by \(p^s\) is well-defined at the stated precision. The pairwise differences of the chosen sample points are units modulo \(p^H\), so interpolation over \(\mathbb Z/p^H\) recovers the complete polynomial at that precision.

For a disk \(a+p^u\mathbb Z_p\) at depth \(u<h\), substitute \(T=a+p^u Y\). The minimum valuation of the resulting coefficients equals
\[
                       c=\sum_{j\in Z}\min(u,v_p(a-r_j)) .
\]
In fact an outside root contributes a nonzero constant modulo \(p\) after its content is removed. Each inside root gives a monic linear factor in \(Y\), including multiplicity. The ordinary-site factor is still constant and nonzero modulo \(p\). Their nonzero product proves the content formula. Since \(c\le su<H\), the available coefficients determine the reduction modulo \(p\) after division by \(p^c\). Its field roots give exactly the occupied next digits. Start with the depth-zero disk, factor the residuals over \(\mathbb F_p\), and stop at depth \(h\). There are at most \(s\) occupied disks at every positive depth, even for colliding roots. Negate their final residues. This proves the claim. Finite-field root finding can use standard randomized polynomial factoring with verification.

**Preparing a trial before any target is named.** Try \(s\) in its displayed range with \(p>s+H-1\), assuming this inequality holds for the true \(s\). Suppose an input procedure supplies at most \(L\) possible residues at every prescribed sample point, and one common minimizing word is represented in all its lists for its correct \(s\). Try all sample tuples. Reject values not divisible by \(p^s\). Run the disk search with a cap of \(s\) children in total per depth and a content cap of \(su\) at depth \(u\), rejecting a tuple if either check fails. These bounds preserve the correct tuple and charge all spurious interpolants, including an identically zero polynomial. The tuple trials cost at most \(L^{s+H}\operatorname{poly}(n,h,\log p)\) per \(s\) apart from the price of acquiring the scalar lists and of the terminal tower calls. Each returned residue multiplied by \(p\) gives one native absolute reading modulo \(p^{h+1}\). One bounded-distance call at each reading suffices when \(p^{(h+1)/n}>3\sqrt B\). Verify every result against the original instance. [Tower decoder and precision](ROTATED_DIGIT_WINDOWS.md)

On the hard interval \(p\ge2^{n/4}\) choose \(h=O(1+\log B)\) at that inequality. Then \(s\le2\log_2 B\) and the number of prescribed scalar probes is \(O((1+\log B)^3)\) over the sweep in \(s\), or \(O((1+\log B)^2)\) for the correct \(s\). In particular quasipolynomial lists at quasipolynomial acquisition cost suffice at polynomial \(B\). Include the root slot \(1,\ldots,s\) in the trial index and use a verified fallback at unused slots. Uniform choice over this entire indexed menu gives inverse quasipolynomial mass to any successful completion. One can equally scan the complete trial list. The multiplicative tensor is the exact norm over the \(n\) embeddings. The short parameter list and small root tree follow from native membership alone. Producing the sample lists with the required common-word coverage is an additional step. Evaluating the norm on a word already in hand does not supply such lists.

## Recovering the word from one large shift

A different choice of shift recovers the entire word from one approximate **absolute** norm. Let \(Y=\sum_{i=0}^{n-1}y_i\zeta^i\) be an integral reading invertible on the original cap, with \(\sum_i|y_i|\le H\) there. The [compact radix frame](research-audits/dyadic-single-row/ONE_SHORT_RADIX_READING_IN_A_SAME_RANK_COMPACT_FRAME.md) gives such a reading at fixed native rank. Choose the least powers of five \(A>2(H+1)\) and \(P>8(H+1+A)^n\), and put \(v=1+A\zeta\). One candidate for \(N_{K/\mathbb Q}(Y+Pv)\) modulo \(P^{n-1}A^n\) suffices if its circular error is at most \(P^{n-1}/4\).

Subtract \(P^nN(v)\). The coefficient of \(P^{n-1}\) is \(L=N(v)\operatorname{Tr}(Y/v)\). The sum of the absolute values of the lower terms is less than \(P^{n-1}/8\), by expanding the conjugate product with \(\|Y\|_1\le H\). Divide by \(P^{n-1}\) and round to recover \(L\bmod A^n\), including across the wrap. Since \(N(v)=1+A^n\), the power-basis trace gives
\[
 L/n=y_0-\sum_{j=1}^{n-1}(-A)^j y_{n-j}.
\]
Division by \(n\) is valid modulo \(A^n\). Centered radix digits give every coefficient of \(Y\); invert the reading and check the original word and its grade. On the compact frame the observed modulus has \(O_r(n^2\log n)\) bits. On an additive word graph \(L\) is itself additive, so a search can enumerate its distinct affordable residues in price order. The inventory includes above-cap paths. The single-observation theorem prices decoding; acquiring a candidate for a first remains part of the search.

## A graph price that removes the unit factors before interpolation

One can work directly with the roots of the distinguished monic factor on a disk. The following method tries only additive marks and polynomial operations of degree proportional to the number of zero sites. It gives a sufficient, input-testable readout even when the original norm values take many unrelated values.

Use positive prefixes for \(f_j/p\) in this construction. Suppose a candidate prefix is \(b\bmod p^u\) in the least nonnegative convention. Try every set \(I\) of at most \(s\) split sites containing the original site, and integer carries \(k_j\) with \(|k_j|\le B/2+1\) for \(j\in I\). Write \(\alpha_j\) for the lifted root and set
\[
 c_{ij}=\operatorname{center}_{p^{u+1}}(\alpha_j^i),\qquad
 d_{ij}=(\alpha_j^i-c_{ij})/p^{u+1}\pmod p,\qquad
 y_j(x)= k_j+\sum_i d_{ij}x_i\pmod p.
\]
Only precision \(p^{u+2}\) is needed for the coefficients. On the correct prefix choose \(I\) to contain sites sharing it and choose \(k_j=(\sum_i c_{ij}f_i-pb)/p^{u+1}\). These are integers in the trial range by \(\sum_i |f_i|\le B\). Then \(y_j(f)\) are the actual next digits. At the initial prefix choose sites at which \(p\mid f_j\). Even when guesses fail the marks remain defined on every path of the physical graph.

Put \(m=|I|\) and \(P_x(T)=\prod_{j\in I}(T-y_j(x))\) over \(\mathbb F_p\). At a point \(t\), the two homogeneous readings are \([P_x'(t):P_x(t)]\). To obtain a finite list, propagate the attained evaluation span of ordinary monomials through degree \(am\) in the \(m\) affine marks on the graph, for a trial bound \(a<p\). Translation by an edge preserves this polynomial space, including the constant coordinate. At the sink test for a homogeneous relation of degree \(a\) on the two readings using the computed span. A nonzero relation, evaluated at \([Y:1]\), gives at most \(a\) candidates for the finite reading \(Y\). If all response pairs are zero, an arbitrary such relation remains safe because there is no path with \(P_x(t)\ne0\). One may include a polylogarithmic number of named checksum marks in the transfer and specialize a joint identity at their known values, using the degree budget of the enlarged dictionary. This can remove false values without imposing those checks by a residue-sized table. When all specializations give the zero polynomial, record an inconclusive probe. Each probe costs polynomial in the graph size and the chosen monomial dimension.

For \(p>3m\), try \(3m-1\) distinct sample points. For the target word at most \(m\) are poles. Whenever \(2m-1\) safe points yield lists containing its readings, try those points and all listed values \(R_t\). Solve the linear equations \(P'(t)=R_t P(t)\) for a monic polynomial of degree \(m\). If two solutions existed, their Wronskian of degree at most \(2m-2\) would have \(2m-1\) zeros. Its identical vanishing makes their ratio a rational function of \(T^p\). Degrees \(m<p\) and monicity then force the solutions to agree. On the correct trial the polynomial is \(P_f\). Factor it and try each root as the next digit, including when several sites coincide. This construction uses neither the ordinary-site unit factor nor an assumed division on foreign paths with both readings zero.

Through depth \(h\) the number of trials, including false branches, is at most \((n(2+B)(2+a))^{O(sh)}\) times polynomial factors. The bound includes guessing the set, the carries, the probe subsets, the listed values, and the next root. On the hard interval \(s,h=O(1+\log B)\). Input-priced graph relations as above at each prefix on one minimizing route therefore give a quasipolynomial preparation under that coverage condition. The general case still includes \(s=1\), where the resolvent is simply \(1/(t-y_1)\). The removal of the unit factors alone gives no list bound there. For products on many split sites a separate [norm transfer and projective exclusion](ASSIGNED_SITE_NORM_TRANSFER.md) can recover actual graph paths at measured small width.
