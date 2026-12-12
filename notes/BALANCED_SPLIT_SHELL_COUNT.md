# Counting exact first-shell words by balanced integer splits

Let \(L\subseteq\mathbb Z^n\) be an integral sublattice and let \(B=\min_{f\in L\setminus\{0\}}q(f)\), where \(q\) is the ordinary squared coefficient length. Write \(s(f)\) for its number of nonzero coefficients and \(\mathcal H=\{u\in\mathbb Z^n:q(u)\le\lceil B/2\rceil\}\). Then the signed first shell obeys the exact bound
\[
 \sum_{\substack{f\in L\\q(f)=B}}
          \frac{2^{s(f)}}{1+s(f)}\ \le\ 2n\,|\mathcal H|.
\]
Both the quotient by a native root and ordinary integer-lattice membership suffice for the proof. For the dyadic native prime interval \(2^{n/4}\le p<2^{1+n/4}\), the support-weighted bound gives at most \(2^{(.2221+o(1))n}\) first-shell words. Using all possible integer allocations improves the exponent to \(.2178\) uniformly, and to \(.2126\) outside an exceptional set of at most \(2^{(.24999+o(1))n}\) primes. These bounds also hold for the number of field directions and signed rotation orbits. The exponent is still positive. The earlier unweighted packing bound is \(2^{(.247+o(1))n}\) at the same cap. [Earlier packing estimate](NATIVE_TARGET_SELECTION.md#detecting-the-true-shell-in-one-characteristic)

## Balanced splits with all integer digits

Fix a nonzero \(f\), put \(s=s(f)\), and order its occupied sites. Initially assign each whole coefficient either to \(u\) or to \(-v\), recording the first set by \(S\subseteq[s]\). A legal vertex of this Boolean cube has both squared energies at most \(h=\lceil B/2\rceil\). From each of its \(2^s\) possible starting sets follow the path to its complement, toggling the \(s\) sites in the fixed order. If its start is illegal, its end lies strictly on the opposite side of the legal energy interval. Thus the path visits a legal vertex or crosses an edge whose endpoints lie strictly below and above the interval.

At a strictly crossing edge, the whole coefficient moved is of magnitude \(c\). After removing it, the remaining integer capacities \(A,C\) of the left and right sides are nonnegative and satisfy \(A+C=2h-B+c^2\ge c^2\). One has \(\lfloor\sqrt A\rfloor+\lfloor\sqrt C\rfloor\ge c\). Indeed, otherwise put \(a=\lfloor\sqrt A\rfloor+1\) and \(b=\lfloor\sqrt C\rfloor+1\), so \(a,b\ge1\), \(a+b\le c+1\), and \(A+C\le a^2+b^2-2\le c^2-1\). Choose an integer split of \(c\) under the two capacities, and give both pieces the sign of the original coefficient in \(f=u-v\). Neither piece can be zero since both endpoints were strictly illegal. This split identifies the boundary site and the whole-site choices, so distinct crossing edges give distinct splits, separate from the whole-site splits.

A legal vertex can be visited by at most \(s+1\) starting sets because the toggle mask is fixed at each step. A crossing edge can be visited by at most two starting sets because its site determines the step. Assign each starting set its first legal vertex or strict crossing. Each resulting ordered split is used at most \(s+1\) times, giving at least \(2^s/(s+1)\) splits, each with at most one shared occupied site. This improves the multiplicity of the known single balanced split. [Native half search](NATIVE_TARGET_SELECTION.md#selection-without-a-table-indexed-by-the-prime)

## Quotient fibers and entropy

In any coset of \(L\), distinct \(u,v\in\mathcal H\) have \(q(u-v)\ge B\). Hence \(\langle u,v\rangle\le h-B/2\le1/2\), and integrality makes their inner product nonpositive. Normalize its nonzero points to unit vectors. Their Gram matrix \(G\) has diagonal one, nonpositive off-diagonal entries, and \(\operatorname{tr}(G^2)\le 2\operatorname{tr}G\): off-diagonal squares are at most the negatives of the entries and the sum of all entries is nonnegative. Thus \((\operatorname{tr}G)^2\le n\operatorname{tr}(G^2)\) gives at most \(2n\) nonzero points. Even when a fiber also contains zero it has at most \(2n\) companions for each point. Each ordered pair in these fibers has at most one difference \(f\). Counting the balanced splits proves the bound.

For the stated native interval the uniform energy cap is \(B\le bn\) for \(b=.067310\), asymptotically. Put \(\theta(z)=1+2\sum_{a\ge1}z^{a^2}\). Taking \(z=1/57\) gives
\[
 \frac1n\log_2|\mathcal H|\le \log_2\theta(1/57)+(b/2)\log_2 57+O(1/n)
                    < .2460593+O(1/n).
\]
Consequently there are at most \(2^{(.2460593-\alpha+o(1))n}\) first-shell words with support at least \(\alpha n\). For all words through \(bn\) with support at most \(\alpha n\), use the generating function
\[
                 z^{-bn}w^{-\alpha n}\big(1+w(\theta(z)-1)\big)^n
\]
with \(z,w\in(0,1)\). Taking \(w=\alpha/((1-\alpha)(\widehat\theta(z)-1))\), where \(\widehat\theta\) is a rational upper bound on \(\theta\), gives exponent \(H_2(\alpha)+\alpha\log_2(\widehat\theta(z)-1)-b\log_2 z\). At \(\alpha=.024,z=39/50\) this is less than \(.2201\); the high-support bound is less than \(.2221\). The calculations use rational geometric upper bounds on the omitted theta tail and certified logarithmic intervals. [Uniform energy cap](SIGNED_JOHNSON_JOIN.md)

At \(\alpha=.0286,z=3/4\) the low-support exponent is less than \(.2498\). Each such nonzero word has nonzero field norm of absolute value at most \(B^{n/2}\), so accounts for \(O(\log n)\) of the large native primes regardless of the root choice. The split-prime count in the interval is \(2^{n/4-o(n)}\). Outside the resulting exceptional set, apply the high-support bound with this larger \(\alpha\) to get the exponent \(.2175\). [Prime count and norm argument](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Allowing a narrow energy interval

The weighted count also applies through \(B'=\mu+\Delta\), where \(\mu\) is the minimum and \(B'\) is an integer outer cap. Set \(h'=\lceil B'/2\rceil\) and \(t=\lfloor h'-\mu/2\rfloor\). Two different half-ball points in one coset now have integer inner product at most \(t\). Remove at most one point of squared length less than \(\mu/4\), since two such points would differ by a vector shorter than \(\mu\). Normalize the others to unit vectors. Their mutual inner products are at most \(s_0=4t/\mu\).

If \(s_0\le 1/(2\sqrt n)\), put \(a=1/\sqrt n\) and use
\[
 F(u)=(u-s_0)(u+a)^2
 =u^3+(2a-s_0)(u^2-1/n)+(a^2-2as_0)u+2(a-s_0)/n .
\]
On the normalized points, the first three kernels in the expansion are positive semidefinite. Use the cubic tensor, the trace-free quadratic tensor, and the original unit vector as their respective feature maps. Their coefficients are nonnegative. The constant is at least \(n^{-3/2}\), while \(F(1)\le4\) and \(F\) is nonpositive off the diagonal. Summing all entries therefore gives at most \(4n^{3/2}\) normalized points, plus the omitted point. Each \(f\) through \(B'\) has the same balanced split count by applying the first proof at its own energy, and its splits lie in the larger half-ball. Thus
\[
     \sum_{\substack{f\in L\\0<q(f)\le B'}}
              \frac{2^{s(f)}}{1+s(f)}
      \le 4n^{3/2}\,|\{u:q(u)\le h'\}|
                 \qquad\text{when }64nt^2\le\mu^2 .
\]
In particular at a linear minimum one can increase the outer cap by a sufficiently small constant times \(\sqrt n\) and keep the exponential rates above throughout that larger ball. This bound does not find a suitable cap from the input.

## What a dense half-collision source would give

Let \(E_B\) be the number of ordered pairs in \(\mathcal H^2\) whose difference is in \(L\) at squared energy \(B\). A uniform \(u\in\mathcal H\) has a valid partner with probability at least \(E_B/(2n|\mathcal H|)\). If the algorithm has an affordable primitive to return a valid partner or certify its absence, \(O(n|\mathcal H|/E_B)\) trials suffice for constant success. Sampling \(u\) uses the exact dynamic counts of bounded digits indexed by partial energy, with bit length \(O(n\log(2+B))\). Membership and energy are verified on the original difference. The partner call must also enforce the difference energy. Its cost is separate from the counting result. Independent sampling of both halves instead has success \(E_B/|\mathcal H|^2\le 2n/|\mathcal H|\), so multiplicity alone does not make that sampler affordable at linear energy. The uniform coverage question remains open.

## Replay

The replay checks the finite split construction on 16,809 all-digit words, including cases dominated by a single large coefficient. A dimension-four control has minimum 64 and outer cap 72, includes words at energy 65, and attains inner product four in a half fiber. Three complete native balls in degrees eight and sixteen have 16, 16 and 128 minima. The replay recovers their first shells from their half-word differences, checks the quotient-fiber bounds, and certifies the three entropy constants with interval arithmetic. The arithmetic tests pay for the explicitly enumerated words and do not price the partner primitive at large inputs. [Exact replay](../code/experiments/balanced_split_shell_count.py)

## Weighting every integer allocation

For a word \(f\) with \(s\) occupied positions, put \(c_i=|f_i|\) at those positions and set \(W(f)=\prod_i(c_i+1)\). A starting allocation has \(a_i\in\{0,\ldots,c_i\}\); assign \(a_i\) signed units to \(u\) and the remaining \(c_i-a_i\) to \(-v\). The two squared lengths always sum to at most \(q(f)\). Use the path that takes \(a_i\) to \(c_i-a_i\) in the fixed order of occupied positions. Its endpoints interchange the two energies. If the path contains no legal vertex it crosses, in a single position \(i\), from left energy above \(\lceil q(f)/2\rceil\) to right energy above that threshold, or conversely. Both cases are disjoint because the energy sum is at most \(q(f)\).

At a crossing fix all other allocations. The remaining integer capacities \(A,C\) are nonnegative and sum to at least \(c_i^2\). By the square-capacity inequality above, use any written deterministic choice of an integer allocation \(b_i\) with \(b_i^2\le A\) and \((c_i-b_i)^2\le C\). This produces a legal ordered split. For a given output and a known stopping vertex time, the starting allocation is unique by reversing the fixed complement operations. For a stopping edge at position \(i\), all original coordinates except \(i\) follow uniquely from the output, with at most \(c_i+1\) possibilities at \(i\). Even if a split arises from both types of stops, it has at most \(s+1+\sum_i(c_i+1)=1+2s+\|f\|_1\) preimages. Hence
\[
 \sum_{f:q(f)=\mu}\frac{W(f)}{1+2s(f)+\|f\|_1}
                     \ \le\ 2n\,|\mathcal H|.
\]
Each sum here is over lattice words. The same replacement of the weight in the near-shell argument is valid, since that argument bounds the number of companions in the enlarged half-ball. The new split can have several shared sites. Its energy and its original congruence are exact.

For a real \(u>1\), the number of physical words with \(W(f)\le2^{\alpha n}\) is at most
\[
          2^{u\alpha n}
          \left(1+2\sum_{j=2}^\infty j^{-u}\right)^n.
\]
This count already includes words of every energy. One obtains its exponent by bounding the sum through 64 and using the integral upper bound \(64^{1-u}/(u-1)\) for the remaining tail. On the hard native interval the denominator \(1+2s+\|f\|_1\) is polynomial at the earlier coefficient cap. The half-ball exponent is less than \(.2460593\). For \(u=19/3,\alpha=.02828\), the lower-product exponent is less than \(.2178\) and the higher-product exponent \(.2460593-\alpha\) is also less than \(.2178\). For the prime count use \(u=6,\alpha=.033465\). The lower-product exponent is less than \(.24999\), so norm counting excludes at most \(2^{(.24999+o(1))n}\) rational primes, simultaneously for all roots. On the remaining primes the higher-product bound is less than \(.2126\). The replay encloses these constants and checks the multi-allocation construction separately. [Extended replay](../code/experiments/balanced_split_shell_count.py)

The common-residue fibers have a sharper arithmetic bound, and small affine charts can be joined without a named common residue. For a tensor ordered by complete half words, the same integer allocations give a lower bound on the rank required for small absolute error. [Arithmetic and affine cuts](BALANCED_HALF_ARITHMETIC.md) · [Half-pair tensor rank](BALANCED_HALF_TENSOR_RANK.md)

A complete slightly enlarged fiber transfers its answers to a neighborhood of first halves. Uniform samples rarely reach a useful fiber on the hard-prime family. [Overshoot transport](PHYSICAL_OVERSHOOT_CUTS.md) · [One-sided rarity](DILUTE_ONE_SIDED_NATIVE.md)
