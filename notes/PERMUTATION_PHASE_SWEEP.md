# Finding an exact native wrap over a progression of multipliers

Consider a written permutation profile on the original coefficient sites. Group \(I_g\) has one fixed multiset of integral normalized types, whose sum is \(S_g\). The physical digit at \(i\) equals the normalized type \(z_i\) times a fixed sign \(\epsilon_i\). Put \(r_i=\epsilon_i\omega^i\bmod p\), and take \(\sum_i r_i z_i=s\bmod p\) as the original target. A midpoint guide supplies such groups by magnitude, and one representative checks physical half-cost admissibility of the entire profile. [Permutation profile and gap cuts](PERMUTATION_WRAP_GAPS.md)

Fix a written progression \(t=t_0+dj\bmod p\), \(0\le j<N\le p\), with \(d\ne0\bmod p\). The algorithm below finds every short-gap arm on the entire progression without testing every \(t\). Its cost depends on a measured number of unwrapped coefficient crossings, which can be small even for enormous \(N\). An endpoint-only version instead tests sparse positional corrections even where the gap criterion fails.

## Remove the group offsets before measuring motion

A group of all equal types contributes a known constant to the original target and can be removed. In every remaining group subtract an arbitrary \(\gamma_g\bmod p\) from all \(r_i\) and replace the remaining target by

\[
                         s'=s-\sum_g S_g\gamma_g\pmod p .
\]

This is exact for every permitted word. For a fixed multiplier it rotates each group's order on the residue circle. Once all circular cuts are permitted, it does not change which physical endpoint orders or gap certificates can be obtained for that group. In a common order, the old and new unwrapped weights differ by a group constant, so the score differences and gaps agree.

Use for each active site the affine line

\[
       A_i(j)= [t_0(r_i-\gamma_g)]_p
                       +j\,\operatorname{ctr}_p(d(r_i-\gamma_g)),
\]

with the first residue in \([0,p-1]\). Its ordinary phase weight is \(A_i(j)-p\lfloor A_i(j)/p\rfloor\). The number

\[
        W=\sum_i
          \left|\left\lfloor A_i(N-1)/p\right\rfloor
                        -\left\lfloor A_i(0)/p\right\rfloor\right|
\]

is computed before opening any chart. Each affine floor is monotone, so its changes are obtained from the consecutive multiples of \(p\) between its endpoints using integer ceiling or floor division. This is at most \(W\) breakpoints. Also split off the possible integer parameter at which \(t=0\bmod p\) and omit that value. On each resulting integer interval all raw weights are affine in \(j\). The bound

\[
           W\le n+\frac{N-1}{p}
                     \sum_i |\operatorname{ctr}_p(d(r_i-\gamma_{g(i)}))|
\]

explains the benefit of centering by groups. One can choose the best of the written site offsets in each group by testing their summed absolute stride differences. More general offsets are allowed. No target wrap enters \(W\).

Inside each interval split at the roots of all weight comparisons within each group. The order is constant on each resulting integer cell, using any fixed tie rule. Cut each group in each circular order at one of its sites and add \(p\) to its earlier segment to get the desired linear order. These adjustments are constant on the cell. Sort the adjacent nonnegative gaps as functions of \(j\), again by splitting at the roots of their pairwise comparisons. For a fixed gap order the sum \(T(j)\) of the smallest \(k+1\) gaps is affine. There are at most \(O(n^4)(1+W)\prod_g(1+|I_g|)\) cells and cut choices. All comparisons use exact rationals, including integer points on the boundaries.

## Find a wrap with two floor sums

Use one direction of the score and let \(M(j)\) be its rearrangement minimum. Its endpoint word \(z^*\) is constant on the cell, so \(M(j)\) is affine. For the minimum direction let \(a(j)=(t_0+dj)s'-M(j)\); for the maximum use the negative of the score and the negative target. Leave this target expression unwrapped. A permissible small-gap cap is exactly

\[
                          L\le a(j)+p h<T(j),\quad h\in\mathbb Z ,
\]

where \(L=0\) includes exact endpoints and \(L=1\) requests strictly positive slack. Integer parameter values with \(T(j)<L+1\) can be removed by intersecting with one half-line. For the remaining interval, the number of \(h\)'s over \(j\) is the sum of

\[
 1+\left\lfloor\frac{T(j)-1-a(j)}p\right\rfloor
   +\left\lfloor\frac{a(j)-L}p\right\rfloor .
\]

Both floor sums use affine arguments. Euclidean recursion evaluates them in polynomial bit time, including signed slopes and offsets. A positive count can be followed by binary subdivision to name an actual multiplier and wrap. In particular the procedure never scans the potentially many values of the quotient of the unwrapped target by \(p\).

The gap cut from the permutation identity bounds every admitted assignment's distance from \(z^*\) by \(2k\) changed sites. Read that sparse list once for the whole cell, by choosing its supports and permuting their old digit values within each group. Test actual original-prime membership directly. To retain precisely the stated gap-qualified words, the actual slack of any verified candidate is affine in \(j\) on the same cell. Two ordinary affine inequalities decide whether it fits somewhere in that cell, and yield a witness multiplier if it does. The alternative without a gap hypothesis tests the same sparse list at each order cell and omits both the floor sum and the slack test. It recovers every true word within \(2k\) changes of an attained endpoint, even if its few changes have large score cost. Neither version requires a count of all other profile words.

The additional list work is at most \(\sum_{\ell\le 2k}\binom n\ell \ell!\) per distinct endpoint and polynomial work per visited cell and physically verified word. If there are at most \(k\) gaps, the sparse-list conclusion is immediate without a gap comparison. A profile with no variable group is a direct check. This yields a quasipolynomial price when \(k\), the number of groups, and \(\log(1+W)\) are polylogarithmic. A statement about all profiles or all multipliers must still pay for their covering progressions and the profile inventory.

## Choosing a progression without its winning multiplier

Use any written menu of stride and origin pairs. One prime-dependent choice is \(d=(r_i-r_j)^{-1}\) for an available pair of distinct labels, with a seed where \(t(r_i-r_j)\) is approximately \(p/2\). The exact floor-count test for \(W\) is monotone as one extends a forward or backward interval from its seed. Binary search the maximal interval at a prescribed event budget and sweep all of it. This prices every qualifying multiplier in that interval rather than just the pair-derived midpoint. One may use a different row to choose the stride and then optimize the group offsets for the selected profile. Failure leaves an exact negative result for the acquired gap arms or the endpoint neighborhoods, according to the version used. A general guarantee of finding a preserving progression remains open.

## Exact native checks

For \(n=16,p=47809,\omega=3069\), exact-Gram LLL at \(3/4\) gives incumbent nine. Use the sixth guide orbit and one physically admissible diagnostic type profile of 15,120 difference words at grade eight and half caps four. The profile and guide are fixed before the multiplier search. Neither native word and no multiplier within a progression is supplied to the search. The 51 strides are inverses of differences of original roots in the same group. All midpoint multipliers, with every circular order cut, miss the gap test of radius two after 4,416 prime checks. Sweep the 17 consecutive phase values \(t/d=\lfloor p/2\rfloor-8,\ldots,\lfloor p/2\rfloor+8\) for each stride. The positive-slack variant recovers both true words in the profile in 42,528 prime checks, with successful slacks \(1,434<2,076\) and \(91<257\). The gap-free search of two-site changes at the midpoint endpoints also recovers both, using 149,248 prime checks. Independent original-ball enumeration finds 32 minima at grade eight, and the original half-cap check verifies the recovered candidates.

For a high-height arithmetic control, take \(p=44^{16}+1\) prime and \(\omega=44\). Use the three-site profile with types \(44,0,-1\) on sites \(0,1,2\) and zero elsewhere. Sweep \(1\le t\le\lfloor(p-1)/(2\cdot44^2)\rfloor\). There are no coefficient crossings after removing the fixed group, so the 50,969,159,871,920,705,896,448 offered multipliers share one raw order. The three gap cells require six pairs of floor sums and sixteen prime checks. This recovers both original native words with positive slack and verifies grade \(44^2+1\). The original lattice equals \((44-X)R\) by equality of norms. The identity \(q((44-X)v)=43^2q(v)+44q((1-X)v)\), with \(q((1-X)v)\) a positive even integer for nonzero integral \(v\), verifies that this grade is the global minimum. This is a constructed phase-stability control. [Exact replay](../code/experiments/permutation_phase_sweep.py)
