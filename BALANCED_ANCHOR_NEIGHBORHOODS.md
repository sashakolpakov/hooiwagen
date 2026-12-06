# Enlarging the set of balanced anchors of a shortest word

Let \(L\subseteq\mathbb Z^n\) be an integral sublattice in the squared coefficient norm \(q\), let \(q(f)=\mu\) be its nonzero minimum, and put \(h=\lceil\mu/2\rceil\). Write \(S=\operatorname{supp}f\), \(s=|S|\). The lens with opposite cap \(E\) is the set of physical anchors \(x\) with \(q(x)\le h\) and \(q(f-x)\le E\). Each such anchor gives the original native difference \(x-(x-f)=f\). All counts below are for a fixed \(f\). The input procedure need not know \(f\) or its support.

## Moving units from the support to unused sites

Let \(C\) count all ordered decompositions \(f=u+v\) with \(q(u),q(v)\le h\) and both entries at every site having the sign of \(f_i\) or being zero. With \(W(f)=\prod_i(1+|f_i|)\) one has \(C\ge W(f)/(1+2s+\|f\|_1)\). [Balanced integer allocation bound](BALANCED_SPLIT_SHELL_COUNT.md#weighting-every-integer-allocation)

Choose an integer \(K\ge1\) satisfying \(\mu/(K+1)^2\le s/4\). For each \(0\le t\le\min(\lfloor s/4\rfloor,n-s)\), the lens at \(E=h+2Kt\) contains at least

\[
 A_t=\frac C2\,\frac{\binom{\lfloor s/4\rfloor}{t}}{\binom{s}{t}}
                  2^t\binom{n-s}{t}
\]

distinct anchors having exactly \(t\) nonzero sites outside \(S\). The original \(C\) anchors give a sharper count at \(t=0\). Counts for different exterior support sizes can be added whenever their caps fit.

Indeed, every decomposition has \(|\operatorname{supp}u|+|\operatorname{supp}v|\ge s\). Exchanging its two sides shows that at least half have \(|\operatorname{supp}u|\ge s/2\). At most \(\mu/(K+1)^2\) sites have \(|f_i|>K\), so each retained \(u\) has at least \(\lfloor s/4\rfloor\) occupied sites with \(|f_i|\le K\). At \(t\) such sites move \(u_i\) one unit toward zero. Put independent signed units on \(t\) previously unused sites outside \(S\), obtaining \(x\). Each removal saves at least one in \(q(u)\) and each exterior unit costs one. At a removed site the old opposite digit has magnitude at most \(K-1\), so increasing it by one costs at most \(2K-1\) in the opposite energy. Each exterior unit costs one more there. These inequalities give both caps. Given \(f,x\), all exterior choices are visible. Naming the \(t\) removed sites in \(S\) recovers \(u\), including the signs, so an anchor has at most \(\binom st\) antecedents. The conclusion compares with the sign-compatible count \(C\). For general integer \(f\), the exact-cap lens can already contain anchors outside this family.

## Exact layers for a ternary minimum

If \(f\in\{0,\pm1\}^n\), then \(\mu=s\). Put \(k=\lfloor s/2\rfloor\) and \(h=s-k\). The exact-cap lens consists of every signed subset of \(f\) of size \(k\) through \(h\). In fact

\[
 q(x)+q(f-x)-s=2\sum_{i\in S}x_i(x_i-f_i)+2\sum_{i\notin S}x_i^2.
\]

Every summand inside the factor of two is a nonnegative integer, and \(2h-s\le1\). At opposite cap \(h+2t\), an anchor with exactly \(t\) exterior sites already spends at least \(2t\) of the excess. The remainder is at most one. Thus every exterior entry is a signed unit and every interior entry is either zero or \(f_i\). If \(r\) is the number of occupied interior sites, the caps give \(k-t\le r\le h-t\). At \(0\le t\le\min(k,n-s)\) the exact count of this layer is

\[
 2^t\binom{n-s}{t}\sum_{r=k-t}^{h-t}\binom sr.
\]

Dividing by \(\sum_{r=k}^h\binom sr\) gives its exact ratio to the entire old lens. Restricting to the original left grade \(k\), the ratio is \(2^t\binom{n-s}{t}\binom{s}{k-t}/\binom{s}{k}\). The new lens can also contain layers with fewer than \(t\) exterior sites.

## Expansion relative to the entire old lens for general integer words

Write \(N_0\) for the exact-cap lens cardinality, including every cancellation. Suppose \(h/K^2\le s/4\) and \(t\le\min(\lfloor s/4\rfloor,n-s-h)\). Then the lens at opposite cap \(h+2Kt\) has cardinality at least

\[
 \frac{N_0}{2}\,\frac{\binom{\lfloor s/4\rfloor}t}{\binom st}
                 \frac{2^t\binom{n-s-h}t}{\binom ht}.
\]

For each old pair \(u+v=f\), at least one of \(u_i,v_i\) has the sign of \(f_i\) and is nonzero at each \(i\in S\). By the same exchange involution, at least half the anchors have \(s/2\) or more aligned entries in \(S\). Since \(q(v)\le h\), discard at most \(h/K^2\) sites with \(|v_i|\ge K\). Each remaining one-unit removal from \(u_i\) has known sign and increases the opposite energy by at most \(2K-1\), even if the old \(v_i\) has the opposite sign. There are at least \(n-s-h\) vacant exterior sites for adding signed units, since \(q(u)\le h\). Given the output \(x\), choose its \(t\) added exterior sites among at most \(h\) occupied sites and its \(t\) removed sites among \(s\). Erase the chosen exterior digits and restore the interior signs from \(f\). This reconstructs the antecedent. The additional binomial denominator accounts for exterior digits already present in the full old lens.

In the hard native interval, \(s\le\mu\le .067310n\) and \(h\le .033655n+1\) for large \(n\). For \(s\to\infty\) and \(1\le t=o(s)\), the ratio bound is at least \(10^t/2\), since the interior ratio is at least \(5^{-t}\) and \((2/5)(n-s-h-t)/h>10\). For \(s=\Theta(n)\) the same bound holds at \(t=\lfloor\epsilon n\rfloor\) for a sufficiently small positive constant \(\epsilon\), giving an exponential increase over the full old lens. Even when \(s=o(n)\), if \(\mu=\Theta(n)\) and \(s\to\infty\), take \(K=\lceil2\sqrt{h/s}\rceil\) and \(t=\lfloor c\sqrt s\rfloor\). Then \(2Kt=O(c\sqrt n)\) and the increase is \(\exp(\Omega(\sqrt s))\) with polynomial named-fiber cardinality for sufficiently small \(c>0\), by the next bound. For bounded \(s\) the support and digits themselves can be enumerated in \((n(1+\sqrt\mu))^{O(s)}\) time.

## Dense minima and the price of a named key

Suppose \(\mu,s,n-s=\Theta(n)\). A constant \(K\) suffices. For \(1\le t=o(n)\), eventually the ratio of the two support binomials in \(A_t\) is at least \(5^{-t}\), by bounding the ratio of each falling-factorial term. Also \(\binom{n-s}{t}\ge((n-s)/t)^t\). Choosing \(t=\lfloor c\sqrt n\rfloor\) for a sufficiently small positive constant gives at least \(C\,2^{\Omega(\sqrt n\log n)}\) anchors. Every named opposite fiber through \(E=h+2Kt\) has at most \(4n^{3/2}+1\) words. Indeed its points have pairwise squared distance at least \(\mu\), and \(64n\lfloor E-\mu/2\rfloor^2\le\mu^2\) holds for this choice of \(c\), which is the condition for the cubic spherical bound. This counts the output of a complete fiber decoder. Its running time and the useful-anchor probability under a particular proposal require separate accounting. A uniform half-ball proposal has probability at least \(A_t/V_h\) for this fixed minimum, where \(V_j=\#\{x:q(x)\le j\}\). [Cubic list bound](BALANCED_SPLIT_SHELL_COUNT.md#allowing-a-narrow-energy-interval) · [Named overshoot decoding](PHYSICAL_OVERSHOOT_CUTS.md)

For example, in the hard dyadic prime interval, outside at most \(2^{(.2498+o(1))n}\) rational primes all minima have \(s>.0286n\), simultaneously for all admissible roots. The input cap is \(\mu\le .067310n\) for large \(n\). Thus \(K=3\) and \(t=\lfloor\sqrt n/2500\rfloor\) work throughout this class, since \(.067310/16<.0286/4\) and \(48/2500<.0286\). The enlargement changes the subexponential factor at this scale. [Support and prime count](BALANCED_SPLIT_SHELL_COUNT.md#quotient-fibers-and-entropy) · [Input energy cap](SIGNED_JOHNSON_JOIN.md)

## Pricing both physical tables with a common prime interval

Now take \(L=\ker\sigma\), with \(\sigma(x)=\sum_i x_i\omega^i\bmod p\). The first half-ball has at most \(2n+1\) words per syndrome, since distinct words there have integer inner product at most \(h-\mu/2\le1/2\). The normalized nonzero points have nonpositive off-diagonal products and hence cardinality at most \(2n\). Thus the \(A_t\) anchors for a fixed \(f\) supply at least \(A_t/(2n+1)\) distinct common keys of the two actual half-balls. [Half-coset bound](BALANCED_SPLIT_SHELL_COUNT.md#quotient-fibers-and-entropy)

Choose \(1\le M\le\min(p,A_t/(2n+1))\), take a uniform affine permutation of \(\mathbb F_p\), and retain its inverse image of the first \(\lceil p/M\rceil\) residues. A fixed set of at least \(M\) good keys has expected occupancy at least one and variance at most its mean by sampling without replacement. Its probability of a hit is at least \(1/2\). The expected total sizes of the two **physical** tables are at most \(2(V_h+V_E)/M\). A cap at eight times that expectation costs at most \(1/8\) in success probability. Sort the tables on their original prime keys and check each nonzero difference at threshold \(\mu\). Each opposite record has at most \(2n+1\) left matches, however large an individual opposite bucket may be. [Affine interval construction](NESTED_INTERVAL_JOIN.md#three-translated-intervals)

One explicit classical table builder costs \(\operatorname{poly}(n,E,\log p)\) times the sum of \(V_{\lfloor E/2\rfloor}\) and the output size. At each positive grade through the specified cap, pin the signed digit where cumulative energy first reaches half the grade. The prefix before it and the suffix after it both cost at most the floor of half the grade. Enumerate those shorter vectors by grade and position. For each prefix, an exact range query on the sorted transformed suffix residues reports its compatible suffixes in the retained interval, with at most two ranges for cyclic wrap. Each emitted record identifies one whole word. Include the grade-zero word separately. All arms and sorts contribute only a polynomial factor. Truncate emission at the cap just described. At a specified work budget try the polynomial menu of grades through the input cap, feasible \(s,K,t\), and dyadic \(M\), stopping each individual attempt at that budget. This retains the stated success at any true threshold whose correct parameters fit. A proof of coverage at a given budget must account for every minimum one wishes to prepare. Independent repetition and a union bound then recover all these words with high probability, since the logarithm of the entire input-bounded ball size is polynomial. Sorting and deduplicating the least nonzero grade gives uniform rank and unrank when the recovered set includes the first shell. An omitted window at an earlier threshold gives no emptiness certificate.

The enlarged right table can yield a strict exponential gain in this particular list-size estimate. To see the balance, suppose \(s,n-s\ge a n\) and \(K\) is fixed. Choose \(t=\lfloor\epsilon n\rfloor\) for a sufficiently small fixed \(\epsilon>0\). The extra log-count per dimension over \(C\) is at least \(\epsilon\log_2(2a/(5\epsilon))+o(1)\). Using the same \(z=1/57\) theta majorant, the increase in the right-ball log upper bound per dimension is only \(2K\epsilon\log_2 57+o(1)\). The former dominates for small fixed \(\epsilon\). On the hard prime interval the permitted \(M\) remains below \(p\), since \(W(f)\le2^\mu\) and \(\epsilon\log_2(1/\epsilon)\to0\). This improves the filtered-record term over using only sign-compatible anchors with the same theta estimate. The independent table-construction term \(V_{\lfloor E/2\rfloor}\) remains in the time bound. This comparison concerns this explicit classical source. The existing two-level quantum search has a different, smaller uniform exponent for finding one minimum. [Existing native search bound](SIGNED_JOHNSON_JOIN.md) · [Prime information required by a one-sided anchor proposal](NATIVE_ANCHOR_INFORMATION.md)

## A separate rounded integer reading

There is also a preserving raw window that need not be an interval of the original prime circle. For the original sign-compatible allocations at \(\mu\ge2\), their \(C\) first-word syndromes are distinct. Indeed the difference of two such first words has energy at most \(\mu\). Equality requires opposite endpoint allocations at every occupied site, so their sum is \(f\). If their syndromes coincide then twice their common syndrome is zero. For odd \(p\) each would be native of energy at most \(h<\mu\), an impossibility for two distinct such words. Strict inequality in energy already excludes a nonzero native difference.

For \(1\le M\le\min(p,C)\), choose uniform independent \(t_0\bmod p,b\bmod M\), and write \(A(x)=\sum_i\operatorname{center}_p(t_0\omega^i)x_i\). For the difference \(d\) of any two allocations, \(\sigma(d)\ne0\) and \(\|d\|_1\le\mu\). The event \(A(d)=0\bmod M\) permits at most \(p\mu/M+1\) possible integer values of \(A(d)\). Each fixes at most one \(t_0\) by reduction modulo \(p\). The number \(Z\) of allocations attaining \(A(u)=b\bmod M\) therefore has \(\mathbb EZ=C/M\) and \(\mathbb EZ^2/(\mathbb EZ)^2\le M/C+\mu+M/p\). With probability at least \(1/(\mu+2)\) an allocation survives. The opposite word \(u-f\) then has reading \(b-jp\bmod M\) for some integer \(|j|\le\mu/2\), since \(A(f)=jp\). Enumerate these carries. Tuple equality in a sorted table replaces the cyclic range query for this raw congruence. This proof uses the sign-compatible allocations and does not presume raw collision-freeness for the enlarged layers.
