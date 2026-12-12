# Finding carry windows from the modular input

Let \(p\) be an odd prime, \(h=(h_1,\ldots,h_n)\) a check with nonzero entries modulo \(p\), and \(P=\{x\in\mathbb Z^n:h\cdot x=0\bmod p\}\). On the native input \(h_i=\omega^{i-1}\). Write \(B\) for an integer energy cap, \(q(x)=\sum_i x_i^2\), and \(\ell=\lceil\log_2 p\rceil\). Both searches below take the row as input. Support, signs and digits of a shortest word are used only in the coverage proof.

## A forward search at one scale

For a nonzero multiplier \(\kappa\), let \(c_i\) be the centered integer representative of \(\kappa h_i\bmod p\). Open coordinate \(i\) at the least nonzero bit of \(|c_i|\). At the boundary just below bit \(e\), a previously opened coordinate has an upper tail consisting of the individual binary digits of \(|c_i|\) at positions \(e,e+1,\ldots\). Define the **rank at this boundary for a word \(x\)** as the rational rank of the upper tails for its previously opened coordinates with \(x_i\ne0\).

The algorithm returns the least energy through \(B\) of a nonzero native word whose rank is at most \(t\) at every boundary, together with a witness when one exists. For each exact total \(mp\) of the centered dot product, scan bits from low to high. It suffices to take \(0\le m\le B/2\) by global negation and \(\sum |x_i|\le B\). Keep the following data.

* Store the used energy and integer carry. On a newly opened coordinate try every digit allowed by the remaining energy.
* Store a basis chosen from the existing nonzero upper tails and the sum of those tails weighted by \(\operatorname{sign}(c_i)x_i\). A basis of size \(j\) admits \(j\) bit positions whose values determine the sum. Each such value is an integer in \([-B,B]\). Storing the full sum costs only \(O(\ell)\) entries per state.
* Consume the current bit of the previous sum and the corresponding bit of the total. Delete the consumed row from both the sum and the basis. When introducing a new nonzero digit, add its current bit to the carry and append only its **strictly higher** tail to the span and sum. Discard a transition if that span exceeds rank \(t\). This ordering also works when many coordinates open at the same bit. After these insertions test parity and halve the carry. At the end compare with the high part of \(mp\).

State equality permits a shared continuation because the stored sum fixes the contribution of the previously opened digits and the stored span determines subsequent rank tests. A predecessor pointer reconstructs an actual word. At fixed layer at most \(n^{O(t)}\) input bases and \((2B+1)^t\) sums per basis can occur. Energy, signed carry, the digit alphabet, total and bit operations give \((nB+2)^{O(t+1)}\operatorname{poly}(\ell)\) time per scale. [Exact search](../code/experiments/active_carry_rank.py)

## Acquiring the scale

Suppose a global minimum \(f\) has \(k\) occupied positions and has these ranks at most \(t\) at some unknown scale. Take \(u\) least with \(2^u>(u+1)^t\), so \(u=O((t+1)\log(t+2))\). If \(k>u\), divide the start-bit positions into \(\min(\ell,\lfloor k/u\rfloor)\) nearly equal bins. Some bin \([a,a+d)\) contains at least \(u\) occupied starts, with \(d=O(1+u\ell/k)\). At its end, choose \(u\) of the opened columns in this bin. Their upper tails have at most \((u+1)^t\) distinct subset sums because their values on at most \(t\) pivot rows specify every such sum. Two of the \(2^u\) subsets therefore have exactly equal sums at all higher bits.

Subtract and include the signs of the centered heights. This yields a nonzero physical vector \(H\) with at most \(u\) entries in \(\{-1,1\}\) and an integer \(v\) satisfying

\[
 \kappa(h\cdot H)=2^a v \pmod p,\qquad |v|\le u(2^d-1).
\]

Only the digits inside the bin survive the subtraction. Also \(h\cdot H\ne0\bmod p\), since otherwise \(H\) would be native with energy at most \(u<k\le q(f)\). Thus \(v\ne0\bmod p\). Enumerate the signed supports for \(H\), bin positions and bounded \(v\), and divide modulo \(p\). The list contains the required multiplier up to global sign.

One can set a support cutoff \(K\ge u\) and use bins based on \(K+1\). Then all larger supports are covered at an acquisition cost \(n^{O(u)}2^{O(1+u\ell/K)}\operatorname{poly}(\ell,u)\). Searching every support through \(K\) separately adds \((n\sqrt{B}+2)^{O(K+1)}\). These are separate costs. In the dense native regime \(k\ge c n,\ \ell=O(n),\ B=\operatorname{poly}(n)\), take bins for a lower bound \(cn\) and run the scale search directly. This gives a quasipolynomial search for a minimum satisfying the dense low-rank promise. The implementation accepts this lower bound via `min_support` and then omits the sparse scan. It also offers the combined version with an explicit cutoff and budgets. A feasible output always passes the original congruence and energy check. A global guarantee requires coverage of a minimum.

## A cut independent of both the scale and the radix schedule

One can also recover an original native vector directly from what a low-rank layout would imply. Allow a divisibility chain of place weights \(P_0=1,\ P_{j+1}=r_jP_j,\ 2\le r_j\le R\), up to total bit length \(\ell'=\lceil\log_2 P_{\rm end}\rceil\). Assume that all places used are units modulo \(p\). Represent each \(\kappa h_i\bmod p\) by \(\sum_j d_{ij}P_j\) with signed integer expansion digits \(|d_{ij}|\le A\), \(A\ge1\). Either the places or the expansions may depend on \(p\) and the word. The rank is taken on the upper digit columns after the lowest occupied place of each coefficient. Take \(u\) least with \(2^u>(2uA+1)^t\). Suppose \(k>2u\).

Sort the \(k\) occupied starts by their logarithmic place sizes. Partition them into disjoint consecutive groups of \(2u\), leaving a remainder. The sum of the logarithmic spans of the full groups is at most \(\ell'\). Some full group therefore fits between two places \(P_a\) and \(P_b\) with

\[
 D=P_b/P_a\ \le R\,2^{\ell'/\lfloor k/(2u)\rfloor}.
\]

Here the end boundary is immediately after the last start in the group, which accounts for \(R\). Split those **same** \(2u\) starts into two sets of \(u\). In each set a subset-sum collision of the higher digit vectors gives an independent signed-unit word \(H_j\), supported on its own set, with

\[
 \kappa(h\cdot H_j)=P_a v_j\bmod p,\qquad
 |v_j|\le V=uA(D-1).
\]

The local remainders after division by \(P_a\) are integers. Their bound follows from \(\sum_{i=a}^{b-1}P_i/P_a\le D-1\). Both \(v_j\) are nonzero modulo \(p\) by shortestness. Consequently \(v_2H_1-v_1H_2\) is nonzero and native, of energy at most \(2u V^2\). Using a common bin cancels the entire unknown prefix product as well as the scale.

**Exact input test.** Enumerate disjoint ternary patterns \(H_1,H_2\) of nonzero support size at most \(u\). For each pair solve the rank-two integer lattice problem

\[
 \min_{(a,b)\ne(0,0),\ a(h\cdot H_1)+b(h\cdot H_2)=0\bmod p}
             |\operatorname{supp}H_1|a^2+|\operatorname{supp}H_2|b^2 .
\]

Gauss reduction on the exact binary Gram matrix finds the minimum in polynomial bit time. Single-pattern multiples are included. The total cost is \(n^{O(u)}\operatorname{poly}(\ell,n)\), independent of the numerical size of \(a,b\), the number of adaptive schedules or \(p\). Let the resulting least energy be \(B_{\rm pair}\). Every claimed layout as above must satisfy \(B_{\rm pair}\le 2uV^2\). When \(B_{\rm pair}\le B\) the check itself supplies the physical word. When \(B_{\rm pair}>2uV^2\) it excludes every such layout. Intermediate values leave the original decision open. [Two-pattern search](../code/experiments/carry_pattern_price.py)

This also rules out uniform low-rank coverage by these representations on the native hard family. Suppose \(k\ge cn,\ \ell'=O(n)\), and \(t,\log R,\log(A+1)\) are polylogarithmic in \(n\), so \(u\) and \(\log V\) are polylogarithmic. Every qualifying prime must divide the nonzero algebraic norm of \(v_2H_1(\zeta)-v_1H_2(\zeta)\). The disjoint supports make the polynomial nonzero of degree less than the dyadic field degree \(n\). There are at most \((2n)^{2u}(2V+1)^2\) possibilities up to polynomial factors. Each norm has logarithm at most \(n\log(2uV)\). This excludes all but quasipolynomially many primes in the exponential native interval, uniformly over the choice of places. Almost all primes in this interval have only linear-support minima. Arbitrary place systems without integral local remainders, or a search retaining a particular partial sum in place of the span of the occupied digit columns, fall outside the argument. [Native support estimate](FOURIER_SHELL_SELECTION.md)

## Tensor size when the full upper sum must be retained

The two-pattern argument also applies to an exact interface that stores the upper **integer sum** in any representation. This does not require a rational rank hypothesis. Fix positive constants \(c,C\), and fix a uniform bound \(\ell'\le Cn\) and a uniform envelope \(\log_2(RA)\le b(n)=o(n)\). For almost every prime in the native interval, the following holds simultaneously for every choice of at least \(cn\) coordinates, multiplier, radix schedule and permitted expansions.

Some boundary and some subset of \(u=\lfloor\delta n\rfloor\) already opened coordinates have \(2^u\) distinct upper sums **modulo \(p\)** from their binary choices, where \(\delta>0\) depends only on \(c,C\). Here each full coefficient expansion is toggled on or off. At boundary \(b\), coordinate \(i\)'s scalar upper contribution is \(t_i=\sum_{j\ge b}d_{ij}P_j/P_b\).

To prove this, choose \(\delta<c/8\), take the same cluster of \(2u\) starts, and divide it in half. If each half has two congruent scalar upper sums, subtract their masks. The high contribution to each difference vanishes after multiplication by \(P_b\) modulo \(p\). This gives the same two disjoint signed patterns and common prefix as before. A zero \(v_j\bmod p\) alone gives \(h\cdot H_j=0\bmod p\) and already places \(p\) among the norm divisors of a nonzero signed pattern. Otherwise the cross-multiplied relation is nonzero over the cyclotomic field. With \(k\ge cn\), the span bound gives

\[
 \frac{1}{n}\log_2 V\le \frac{4C\delta}{c}+o(1).
\]

Write \(H_2\) for binary entropy. The number of signed patterns of weight at most \(u\) is at most \(2^{n(H_2(\delta)+\delta)+o(n)}\). Thus all candidate nonzero polynomials and their native-size prime divisors number at most

\[
 2^{\,n[2H_2(\delta)+2\delta+8C\delta/c]+o(n)} .
\]

Indeed the norm of each polynomial has \(O(n\log(2uV))\) bits. Choose \(\delta\) small enough that the exponent coefficient is below \(1/4\). This leaves almost all split primes in the stated interval. On them at least one half admits no collision, proving the claimed number of upper sums.

The incidence matrix \(M_{S,h}=\mathbf1\{h=\sum_{i\in S}t_i\bmod p\}\) on this half contains an identity submatrix of size \(2^u\). Any exact linear factorization \(M=UV\) across this interface has inner dimension at least \(2^u\), over any field.

This separation persists **on the actual minimum's sign cube at its exact energy**, with all magnitudes and positions supplied. Indeed \(q(f)\le C_0 n\) and the support is at least \(c_0 n\) on the native hard family. At least half the support has magnitude at most \(\sqrt{2C_0/c_0}\), so some one positive integer magnitude occurs on linearly many coordinates. Apply the result there. Flipping the signs on the selected \(u\) coordinates from a common initial sign translates their upper sums and multiplies them by twice this common magnitude, a unit modulo \(p\). All the \(2^u\) sign choices retain the same total physical energy. Fixing all other signs leaves the upper-sum labels distinct.

The tensor that keeps only the **final native sign assignments** has rank at most two across every partition of these same physical coordinates. It is the sum of the indicator tensors of \(f\) and \(-f\). Those are the only native sign assignments because half the difference of any proper sign change from \(f\) would be a shorter nonzero native word. Finding the factors of this last tensor requires recovering a winning sign assignment. The exponential rank estimate concerns an interface exposing all the indicated upper sums. A binary quantum register can store exponentially many possible sums in a linear number of qubits. The argument gives no gate lower bound for an implicit computation of a single target amplitude or for pruning assignments before that interface.

## Checks

At \(n=8,p=641,\omega=16\), the rank-one search at scale 1 misses through energy 7. The scale search recovers \((-1,1,0,0,2,0,-1,0)\) at scale 2. It covers all 320 scales up to sign on this fixture. Signed permutations of the input row reduce this to 40 carry searches, with a peak of 42 states. Independent enumeration confirms minimum 7. A separate four-coordinate check recovers its minimum at scale 29 after trying seven scales from a strict subset of the available multipliers. The fixed-scale recurrence also passed 30 exhaustive comparisons.

On the degree-eight instance the schedule-independent search with \(u=3\) reaches energy 7 over 11,284 disjoint pattern pairs. A different native case at \(u=1\) gives restricted energy 13 and true energy 4. The rank-two routine was compared with 1,020 exhaustive weighted-lattice solutions. [Carry replay](../code/experiments/active_carry_rank.py) and [binary Gram replay](../code/experiments/carry_pattern_price.py)
