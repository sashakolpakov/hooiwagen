# A shared-label state from two independent stride windows

At a mixed native tower junction write \(f=u(X^2)+Xv(X^2)\). The even and odd children must agree on \(r=u(\omega^2)=-\omega v(\omega^2)\bmod p\). Each child can form windows from its own projected energy constraints before learning \(r\). Exact counts across pairs of windows determine both the initial probability of each label and the circuit that prepares the corresponding pure state. [Native projected windows](NATIVE_AFFINE_PATH_SEARCH.md) · [Energy-weighted stride selection](ENERGY_WEIGHTED_STRIDE_WINDOWS.md)

## Counting a pair of windows

A window has an integer offset \(0\le x\le X\), an affine label \(r=\alpha+s x\bmod p\), and a signed representation of its allowed offsets
\[
  1_A(x)=\sum_{(m,a)}c_{m,a}\,1[x\equiv a\bmod m],\qquad 0\le a<m.
\]
Assume this evaluates to zero or one. It may come from multiplying allowed or excluded residue indicators by generalized CRT. Keep the separate occurrence tags when two different windows contain the same scalar. Let the right window have offset \(0\le y\le Y\), label \(\beta+t y\bmod p\), and signed coefficients \(d_{n,b}\). [Signed CRT and scalar prefix counts](../code/experiments/stride_window_state.py)

For endpoints \(0\le U\le X,\ 0\le V\le Y\), take one term on either side. Their nonnegative offsets are \(x=a+mi,\ y=b+nj\) with \(0\le i<N,\ 0\le j<M\), where \(N=\max(0,1+\lfloor(U-a)/m\rfloor)\) and \(M\) is the corresponding right bound. Put
\[
       A'=s m,\qquad B'=t n,\qquad C=\beta+t b-\alpha-s a .
\]
The term pair counts \(A'i=C+B'j\bmod p\) in an integer rectangle. For \(B'\ne0\bmod p\) put \(h=[A'/B']_p,\ u=[-C/B']_p\). The count is
\[
 \sum_{i=0}^{N-1}\left(
    \left\lfloor\frac{M-1-u-hi}{p}\right\rfloor-
    \left\lfloor\frac{-1-u-hi}{p}\right\rfloor\right).
\]
For a fixed \(i\) the difference counts every \(j\) in range congruent to \(u+hi\), even when \(M>p\). The two Euclidean floor sums use a number of arithmetic steps logarithmic in \(p\) after reducing the coefficients, with polynomial bit cost in all bounds. If \(B'=0\bmod p\) and \(A'\ne0\bmod p\), multiply \(M\) by the number of \(i=C/A'\bmod p\) in \([0,N)\). When both slopes vanish, the count is \(NM\) if \(p\mid C\) and zero otherwise. An empty range contributes zero.

Multiply the count by \(c_{m,a}d_{n,b}\) and sum over term pairs to get the exact prefix count \(P(U,V)\). Signed cancellations occur in integer arithmetic. The result counts actual offset pairs with equal labels. No loop over the \(p\) residues or over the length of a progression is needed. The cost includes the product of the two written term counts, the bit lengths of intermediate signed sums and the acquisition of the windows.

## Rank, unrank and erase both preimages

Choose the \(j\)-th match in lexicographic offset order by bisecting to the first \(x\) with \(P(x,Y)>j\). Subtract \(P(x-1,Y)\), defining \(P(-1,Y)=0\). The left offset now determines \(r\). Restrict the right terms by \(\beta+t y=r\bmod p\) using a gcd and a CRT intersection per term. A second prefix-count bisection finds the required right offset. For a valid pair the rank is \(P(x-1,Y)\) plus the number of right offsets with the fixed label strictly below \(y\). Thus reversible computations can exchange a rank register for the two offsets with \(O(\log(X+2)+\log(Y+2))\) prefix operations.

Let windows be tagged by side, child budget and window identifier. In the native preparation, positive child budgets have the form \(e,B-e\) with \(1\le e<B\). Treat zero-label pure lanes separately. Let \(D\) be the sum of all complete matching rectangle counts over the permitted window pairs. Use their cumulative counts and the preceding unranker on a uniform global rank in \([0,D)\). An empty total gives an empty-state flag. Each matching tuple of split, windows and offsets has amplitude \(1/\sqrt D\). Copy its shared label into another register.

For a *specified* label \(r\), count the offsets in each window attaining \(r\) by adding one congruence and using its signed prefix count. Write \(L_e(r),R_{B-e}(r)\) for the sums over the windows at the two budgets. The number of preimage tuples is
\[
   H(r)=\sum_{e=1}^{B-1} L_e(r) R_{B-e}(r).
\]
The split is selected conditionally with these product weights. Given split and label, the two child window identifiers and offsets are independent uniform choices among their respective occurrences. Conditional counts and rank/unrank therefore give a reversible preparation of the uniform preimage from zero registers. Run its inverse controlled by \(r\) to clear **both offsets, both window identifiers and the budget split**. Equivalently, within a pair of windows first clear its two uniform offset registers, then undo the state on window pairs whose weights are the products of their conditional counts. The remaining state is
\[
       \sum_{r:H(r)>0}\sqrt{H(r)/D}\,|r\rangle .
\]
This accounts for repeated labels even when the multiplicity varies across labels. Uniform integer registers and conditional rotations can be synthesized to prescribed trace-error tolerance. Charge bounded reversible arithmetic, precision, the number of windows and their conditional term counts.

### Giving every distinct label the same weight

The signed progression representation also provides an input oracle for the least occupied label of a hash bucket. For each progression pair introduce integer indices \(i,j\), canonical label \(0\le r<p\), and two quotients expressing that its two affine label formulas equal \(r\) modulo \(p\). For a modular affine hash add its one quotient and the two linear inequalities specifying the chosen bucket. An upper bound on \(r\) gives a label prefix. Each compatible pair has exactly one tuple of quotient variables. This is a bounded rational polytope in at most six integer variables with polynomial-bit data. Count its integer points per term, then sum with the original signs. Positivity tests occupancy even when one label has many witnesses or the individual signed terms overlap. The cost per bucket prefix is polynomial in the written term-pair data at this fixed dimension. [Barvinok’s fixed-dimensional counting theorem](https://pubsonline.informs.org/doi/10.1287/moor.19.4.769)

Binary search retrieves the least occupied label. The coherent hash procedure therefore prepares a state within prescribed trace distance of uniform on distinct shared labels at cost polynomial in the written data and logarithmic precision parameters, with its stated calibration and amplification overhead. After canonical physical completion the ideal ground probability is \(g/N\) for \(g\) winning labels among \(N\) distinct shared labels, regardless of their relative occurrence counts. On the degree-eight replay below these counts are 16 and 270. The signed floor-sum replay implements the occurrence-weighted state. [Uniform distinct-label preparation and error budget](PROJECTED_WINDOW_STATE.md)

## Physical words and true energy

At a named \(r\), compute canonical cheapest left and right physical lifts through the supplied child cap. Their interleaving satisfies the original prime check. The replay uses a single larger input cap on each side for this final map and chooses a minimum-energy word on each side, breaking ties deterministically. A nonzero label missing a lift maps to the physical vector with digits \(\operatorname{center}_p(r),\,\operatorname{center}_p(-r/\omega),0,\ldots,0\). At zero one can use \(p e_0\) on a designated miss. These words are native, and evaluating the even lane retrieves \(r\) on both successes and misses. This permits erasing the label with no loss of norm. If a high-energy fallback is desired, add \(p^2\) to the constant digit on a miss, preserving its label. A baseline on pure minima must be included if the mixed construction excludes label zero.

The projected windows may admit labels whose physical completion costs more than the projected cap, and multiple window pairs may cover the same physical word. The exact minimum probability is \(\sum_{r:q(f_r)=\mu}H(r)/D\) for the actual output map \(r\mapsto f_r\). The rectangle calculation by itself certifies its normalization. Bounding that probability requires information about actual completions.

There is an exact-energy variant when each child has a priced signed window representation of its **true** integral sublevels on a common domain of occurrences. A stable occurrence can be a label with its exact cheapest energy, or a uniquely encoded physical word and its label. Counts for different sublevels of one child must use that same meaning of multiplicity. Write \(A_e(r),C_e(r)\) for the corresponding cumulative counts and put both counts zero below zero. The exact number of matched pairs of total energy at most \(B\) is
\[
     \sum_r\sum_{e=0}^{B}
        \big(A_e(r)-A_{e-1}(r)\big) C_{B-e}(r).
\]
Use \(C_{B-e}-C_{B-e-1}\) for exact total energy \(B\). Each product summed over \(r\) is one rectangle-join family. One can subtract two sublevel joins, keeping integer signs. This takes \(O(B+1)\) join families when energy is integral. Prefix restriction of both physical encodings gives the same formulas for prefix counts, so exact physical ranks are available when those restrictions also stay in the priced representation. Another method tags the split and samples uniformly from its left exact shell and right sublevel. A binary-encoded arbitrary cap requires accounting for this numerical factor. The native caps of order \(n\) have polynomial numerical size. Merely projected energy lists do not supply these true sublevel oracles.

When \(B\) is large in binary, one can instead choose \(0<\epsilon\le1\) rational and round each positive integer child energy upward to the next power of \(1+\epsilon\), leaving zero fixed. There are \(L=O(1+\epsilon^{-1}\log(B+2))\) energy values per capped child. Differences of true sublevels at consecutive bin endpoints count each bin exactly, using integer floors for rational endpoints. A test on the sum of the two rounded energies costs \(O(L)\) join families. Among the \(O(L^2)\) candidate sums, find the least nonempty one \(b_0\) by binary search. Assuming all true minima lie in the retained chart, \(\mu\le b_0\le(1+\epsilon)\mu\). Preparing the ranks with rounded sum at most \((1+\epsilon)b_0\) covers all these minima and admits only pairs of true energy at most \((1+\epsilon)^2\mu\). Its minimum probability is at least the count of minimum occurrences divided by the count in that enlarged physical shell, with each quantity using the same occurrence convention. This is a conditional bound on the probability of an *exact* minimum at logarithmic dependence on the numerical cap. It requires affordable true sublevel windows and a favorable near-minimum count ratio.

## Charging the gap in the two physical child prices

Suppose each record has an integral physical energy and a common rational feature vector \(z(r)\). Fix any rational price \(\lambda\), obtained from the input. It can be the primary optimum of the matched-feature linear program when its child separation oracles are available. The next argument also works with an explicitly chosen price. It requires priced threshold descriptions for the tilted **physical** costs, including any prefix restrictions used to prepare ranks. [Acquiring a complementary price from the children](TOWER_PRIORITY_PREPARATION.md)

At label \(r\), add \(\phi(r)=\lfloor\lambda\cdot z(r)\rfloor\) to the left energy and subtract it on the right. Denote the resulting integers by \(u,v\). For integral thresholds \(c\),

\[
 u\le c\iff E_L+\lambda\cdot z<c+1,\qquad
 v\le c\iff E_R-\lambda\cdot z\le c .
\]

Thus a rational price of large denominator requires just one strict or weak rational comparison per query. Write \(u_0=\lfloor\min_L(E_L+\lambda\cdot z)\rfloor\), \(v_0=\lceil\min_R(E_R-\lambda\cdot z)\rceil\), and \(\ell=u_0+v_0\), treating an empty side separately. Since the price cancels at every matched label, \(\ell\) is a lower bound on the least compatible energy. It is at least the floor of the sum of the two unrounded minima. At a cap \(B\ge\ell\), count pairs using the exact left levels \(u_0+i\) and the right sublevels \(B-u_0-i\), for \(0\le i\le B-\ell\). Each level takes a difference of two signed rectangle counts. The work through \(B\) is proportional to \(1+B-\ell\) times the priced query cost. Doubling the excess from zero, then bisecting, finds the least compatible threshold at cost \(O((1+\mu_{\rm chart}-\ell)\log(2+\mu_{\rm chart}-\ell))\) such queries on a nonempty chart. An empty chart needs its own cap or a full-domain emptiness query. At the least threshold the rank state has unit mass on the chart minimum. This permits exact preparation for large binary energies when the additive gap and all threshold descriptions are affordable.

There is also an adaptive count at a fixed cap. On an interval \([a,b]\subseteq[u_0,B-v_0]\) of left energies compute the two matched rectangle counts

\[
 N_- = \#\{a\le u\le b,\ v\le B-b\},\qquad
 N_+ = \#\{a\le u\le b,\ v\le B-a\}.
\]

When the counts agree, all eligible pairs in this interval are counted by \(N_-\). Otherwise bisect and include both child counts. Singletons always have equal counts. Every internal node has an actual matched witness with \(a\le u\le b\) and \(B-b<v\le B-a\). This witness satisfies \(|u+v-B|\le b-a\). Disjoint intervals at one depth have distinct witnesses. If \(W=B-\ell+1>0\), let \(w_j=\lceil W/2^j\rceil-1\) and let \(M_j\) be the number of genuine matched occurrences of energy within \(w_j\) of \(B\). The number of rectangle queries is

\[
 O\!\left(1+\sum_{0\le j<\lceil\log_2 W\rceil}\min(2^j,M_j)\right).
\]

The bound counts queries needed to discover which intervals close. It holds with any input price, including zero. Prefix restrictions can only remove witnesses, so the same bound prices each prefix used by rank/unrank. The gap bound and the adaptive bound concern genuine energy sublevels. When only projected sublevels are available, the prepared state retains the physical-completion and overlap requirements above.

One can stop at a coarser partition to prepare a state. Sum the two rectangle counts across its disjoint left intervals, giving \(L\le N_B\le U\), where \(N_B\) is the unknown exact number below cap. When \(U>0\), rank the upper rectangles to prepare their uniform joint state and mark the true energy test reversibly. Its success probability is \(N_B/U\ge L/U\). The accepted state is uniform on all compatible occurrences through the cap. A measured lower bound on \(L/U\) prices amplification even when further exact counting would be expensive. This uses access to the physical energies of a selected occurrence.

An arithmetic replay uses \(A=2^{200}\), \(c=12345\), left labels divisible by 3 and right labels congruent to 1 modulo 5 in \([0,65536]\). The physical costs are \((A+r-c)^2\) and \((A-r+c)^2\). The input price \((-2A+1/2)r\) cancels the large opposite linear terms. The gap from the untilted bound has 217 bits. The rounded bound is \(2A^2\). Before any minimum search, the fixed excess 200 prepares two labels. The subsequent search takes 15 threshold probes and 198 floor sums, giving the least excess 72 and the unique label 12351. Its mass in the first state is \(1/2\). An independent scan verified the result. In this constructed test, elementary CRT and minimization of the summed quadratic are also direct ways to find the optimum. [Large-energy replay](../code/experiments/tilted_stride_energy.py)

## Replays

For the native input \((n,p,\omega)=(8,3217,279)\), an ordinary native LLL word sets \(B=12\). The two children use the same single-lane row acquisition at each positive cap, converting the odd child's label by \(-\omega\). Across all budget splits, 9,161 window pairs were considered and 732 had matches. Their total count was 776, acquired by 109,932 signed-term pair tests, 217,888 floor sums and 740,287 Euclidean steps. The planar acquisition made 729 reductions. Twelve draws were completed before auditing the physical minimum, with a shared scan of 761 half words. Independent enumeration of 101,041 parent-ball words gave minimum 11 and 16 minimizers. There were 270 distinct prepared residue labels. Exactly 64 of the 776 occurrence ranks map to a minimum, giving **\(8/97\) unconditional physical ground probability**. A separate numerical inversion of the conditional uniform amplitudes checked the erasure at every occupied label. A label could occur in up to seven different tagged window pairs. [Native source and independent arithmetic checks](../code/experiments/joint_stride_window_state.py)

The script separately compares 500 random small signed-CRT window joins with direct enumeration, including empty windows, repeated wraps and constant label maps. In a large integer check, the left window has \(35p\,2^{150}\) offsets and eight accepted classes modulo 35. The right has \(11p\,2^{190}\) offsets and three classes modulo 11, with \(p=65537\). Both slopes are units at \(p\). Each prime label therefore occurs \(8\cdot2^{150}\) times on the left and \(3\cdot2^{190}\) times on the right. The exact count \(24p\,2^{340}\) takes 361 bits. The replay recovered the first, middle and final match by rank/unrank without enumerating either offset range. The large case tests the arithmetic and does not supply a native minimum.

The cost on an unrestricted tower still includes generating both sets of windows, the sizes of their signed representations, every paid window-pair test, and the original label-to-word operation. Input-specific sufficient conditions for short polynomial root lists and residual-energy progress are given in the [weighted window proof](ENERGY_WEIGHTED_STRIDE_WINDOWS.md).

### Mass certified by a single mixed minimum orbit

Suppose an input cap \(B\ge\mu\) contains a mixed minimum. At every positive budget \(e<B\), assume the left windows cover the label of every physical even word of energy at most \(e\), and the right windows have the corresponding property at \(B-e\). Keep all matching window pairs at each split. Write \(D=\sum_r H(r)\) for their total occurrence count as above. With canonical cheapest physical completion on each side through cap \(B\), the preparation has minimum probability at least
\[
                         \frac{2n(B-\mu+1)}{D}.
\]

To see this, let \(f=u(Y)+Xv(Y)\), \(Y=X^2\), be a mixed minimum. Its common label \(r=u(\omega^2)\) is nonzero. Otherwise \(u(Y)\) alone would be a nonzero native word of energy below \(\mu\). Multiplication by \(X\) gives \(Xf=Yv(Y)+Xu(Y)\), changing the label to \(-\omega r\). Since \(n\) is even and \(\omega\) has order \(2n\), \(-\omega=\omega^{n+1}\) also has order \(2n\). The signed rotation orbit therefore contributes \(2n\) distinct labels. At any rotation let \(q_L,q_R>0\) be the energies of its two physical halves. Every integer \(q_L\le e\le B-q_R\) contributes at least one tagged matching pair at that label. This gives \(H(r)\ge B-\mu+1\). The two cheapest physical lifts through cap \(B\) cost at most \(q_L+q_R=\mu\) together, and their nonzero common label makes the result a nonzero native word. Their total energy is therefore exactly \(\mu\). Summing \(H(r)/D\) over these labels proves the bound. With a mixed minimum promised and \(\mu\) still unknown, \(2n/D\) is already an input-computable guarantee.

| Native input | Input cap \(B\) | Minimum \(\mu\) | Matching occurrences \(D\) | One-orbit guarantee | Exact physical minimum probability |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(n=8,\ p=3217,\ \omega=279\) | 12 | 11 | 776 | \(4/97\) | \(8/97\) |
| \(n=16,\ p=1153,\ \omega=194\) | 4 | 4 | 3,440 | \(2/215\) | \(59/1720\) |

The degree-sixteen run admitted 1,275 nonempty window pairs among 2,515 tested. An independent audit found 32 minimum words through 34,145 native-ball probes. The source counts and physical completion determine the exact probabilities in the last column. The one-orbit guarantee only uses cover completeness and the normalization \(D\). [Both native replays](../code/experiments/joint_stride_window_state.py)

## Keeping one child budget across all signed rotations

Write \(A_e\) for the distinct nonzero labels admitted jointly by the left windows at budget \(e\) and the right windows at budget \(B-e\). Their construction uses only child projections. For a chosen set \(J\subseteq\{0,\ldots,2n-1\}\) of rotation exponents put
\[
 e_j=\begin{cases}e&j\text{ even},\\ B-e&j\text{ odd},\end{cases}
 \qquad
 S_J=\bigcup_{e=1}^{B-1}\ \bigcap_{j\in J}(-\omega)^{-j}A_{e_j}.
\]
Here multiplication by \((-\omega)^{-j}\) pulls a set of prime residues back to the starting orientation. For a mixed minimum with half energies \(q_L,q_R\), choose any \(q_L\le e\le B-q_R\). Even powers of \(X\) rotate the halves separately. Odd powers exchange them, so the same \(e\) certifies membership for every \(j\), with the two budgets exchanged at odd \(j\). Its label and all \(2n\) rotated labels lie in \(S_J\). Each yields a physical minimum under canonical child completion. A uniform finite state on the distinct elements of \(S_J\) therefore has minimum probability at least \(2n/|S_J|\) whenever a mixed minimum exists.

The child acquisition can retain the two endpoints of each Gauss progression. In a scalar window a projected line gives the allowed offsets in its residue class between those endpoints. Sort all first offsets and all last offsets plus one across that window's row tests. Between successive events the active residue classes of each row are fixed. Shift to local coordinates, combine the corresponding indicators by signed CRT, and sum counts across these disjoint intervals. Keeping the endpoints preserves every bounded physical word because its projected readings lie on the original bounded lines. The intermediate windows and their pair joins can increase when the endpoints are retained. [Bounded section sweep](../code/experiments/stride_window_state.py)

For the finite preparation one may unrank all \(D\) matching occurrences, collect the distinct labels by split, and perform the intersections as set lookups in the fixed order \(j=0,1,\ldots,2n-1\). Sort and deduplicate the final union. A uniform rank in this explicit list, followed by lookup and canonical physical completion, prepares the distinct-label state. Its cost includes the \(D\) unrank operations, sorting the split records and up to \(2n\sum_e|A_e|\) membership lookups, plus completion. The following probabilities use the full \(J\) and a uniform rank in the final list. [Joint state replay](../code/experiments/joint_stride_window_state.py)

| Native input | Window description | Endpoint intervals swept | Matching occurrences \(D\) | Distinct labels before rotations | Minimum labels / final labels |
| --- | --- | ---: | ---: | ---: | ---: |
| \(n=8,\ p=3217\) | Residue classes | — | 776 | 270 | \(16/48\) |
| \(n=8,\ p=3217\) | Bounded progressions | 4,361 | 100 | 44 | \(16/32\) |
| \(n=16,\ p=1153\) | Residue classes | — | 3,440 | 1,078 | \(32/448\) |
| \(n=16,\ p=1153\) | Bounded progressions | 2,939 | 640 | 516 | \(32/32\) |
| \(n=8,\ p=337,\ \omega=191\) | Bounded progressions | 195 | 40 | 32 | \(16/16\) |

At \(p=3217\), the bounded source reaches 32 labels after the first five rotations, including the identity. At \(p=1153\) it reaches 32 after fifteen. Both runs test all \(2n\) rotations. The paired-window implementation tested 212,981 window pairs at \(p=3217\) and 331,747 at \(p=1153\). Unranking the matched tuples for their split supports took another 540 and 2,096 floor sums, respectively.

The replay's \(\texttt{--direct-support}\) option enumerates accepted single-child offsets. The two children share the same lane schedule here, so relabeling supplies the odd supports. Intersect the two explicit supports for each budget, then perform the same rotations. This preparation pays for the single-child offsets and set lookups and can omit the pair counts entirely. For the final full rotation set, complete one label in each nonzero orbit by two exact affine child searches. Signed rotations of the interleaved result provide a cheapest physical completion at each other label in the orbit. One further exact child search checks the least nonzero zero-syndrome half through \(B\). Before the independent original-ball audit, this produced the following physical energy distributions.

| \(p\) | Child offsets unranked | Budget join lookups | Fixed-split rotation lookups | Wrapped Gram–Schmidt search nodes across child calls | Physical energy and probability |
| ---: | ---: | ---: | ---: | ---: | --- |
| 3,217 | 3,304 | 998 | 930 | 25 in five calls | \(11\) with \(1/2\), \(12\) with \(1/2\) |
| 1,153 | 2,256 | 882 | 3,834 | 34 in three calls | \(4\) with probability one |
| 337 | 404 | 166 | 324 | 15 in three calls | \(6\) with probability one |

A mixed word with zero label has a nonzero native half of strictly smaller energy. Thus the least completed energy across \(S_J\) and both pure lanes certifies the global minimum when \(B\) is an incumbent. The pure checks found no nonzero word through the three input caps. The paired-window reference implementation independently scans half balls of sizes 761, 1,713 and 233, respectively. The direct preparation prices each named fiber by its wrapped child search. [Finite-state preparations and parent-ball cross-checks](../code/experiments/joint_stride_window_state.py)

## Reusing rotation-closed child tables at every affine junction

At a degree-\(d\) dyadic junction with root \(\xi\), allow an arbitrary incoming target \(a\in\mathbb F_p\). Express natural child residues as \(r=u(\xi^2)\) and \(b=v(\xi^2)=(a-r)/\xi\). Write \(W^L_c,W^R_c\) for the left and right sets of admitted natural residues through energy \(c\). The right set here uses its own evaluation before multiplication by \(\xi\). When a zero half is allowed, include its zero label and allow the endpoint budget splits. Put
\[
  H=\langle \xi^2\rangle,\qquad
  C_c=\bigcap_{h\in H} h^{-1}(W^L_c\cap W^R_c).
\]
The order of \(H\) is \(d\). The same \(C_c\) serves both children and **every incoming \(a\)**. Identical lane schedules need just one \(W_c\).

For rotation \(2k\), the new parent target is \(\xi^{2k}a\) and the two natural residues are \(((\xi^2)^kr,(\xi^2)^kb)\). For rotation \(2k+1\) the target is \(\xi^{2k+1}a\) and the natural residues are \(((\xi^2)^{k+1}b,(\xi^2)^kr)\). Each even rotation tests the left residue in \(W^L_e\) and the right in \(W^R_{B-e}\). Each odd rotation tests the exchanged budgets. As \(k\) traverses \(0,\ldots,d-1\), the rotated copies of \(r\) visit its entire \(H\)-orbit in both menus at budget \(e\). The same holds for \(b\) at \(B-e\). Thus the full alternating-budget filter at target \(a\) is **exactly**
\[
       \bigcup_e \big( C_e \cap (a-\xi C_{B-e})\big).
\]
This equality describes the projected filter. The exact minimum at \(a\) follows by pricing each surviving pair in the original children. A feasible physical pair passes its own split, and every pair of exact child lifts at these prescribed residues recombines to the original \(a\). Reapply the same construction in each child, including failed calls in the work. Memoizing by degree, budget and residue orbit permits signed rotation of a cached optimal word back to the precise queried residue. At an internal zero target the zero word is allowed. For a nonzero-vector request at zero, check the pure branch separately. In the scalar leaf exact completion is centered reduction at \(p\), with \(\pm p\) as the least nonzero lifts of zero.

With explicit \(W^L_c,W^R_c\), first take their distinct intersection. Group its nonzero elements \(t\) by \(t^d\bmod p\). A group with \(d\) distinct members is a full \(H\)-orbit and belongs to \(C_c\). The zero orbit costs a separate membership test. One can join the resulting tables by iterating the shorter child set and looking up the forced residue in the other. If the latter is given by a pointwise window oracle, its full-orbit membership uses at most \(d\) tests of the two raw menus. Alternatively store only the power labels \(U=r^d,V=b^d\) of complete orbits. At \(a=0\), compatible nonzero orbits satisfy \(U=-V\), so a set lookup returns a full surviving orbit. For \(a\ne0\), a tried pair \(U,V\) yields its actual split residues as the \(\mathbb F_p\)-roots of
\[
       \gcd\!\big(T^d-U,\;(a-T)^d+V\big),
\]
because \(\xi^d=-1\). Charge the power-label pairs tested and the cost of finding their roots. A fixed nonzero \(a\) can still have several distinct split residues. A quasipolynomial bound through the whole tower requires controlling acquisition or membership of the child tables, the shifted intersections for the incoming targets, and all distinct recursive subcalls including empty fibers.

An executable full tower uses the shorter-child set loop and memoized affine calls at every degree. Its exact leaf is centered reduction of an integer residue. It fixes a uniform list of distinct mixed root labels before running the exact child solves. For each surviving root orbit it tries every admissible split at one representative, rotates a cheapest feasible completion to all corresponding labels, and separately prices the root's pure lane. A projected orbit with no affordable completion receives a label-preserving native fallback. The printed energy distribution includes every listed label; it is computed by exact finite arithmetic. [Full affine tower executable](../code/experiments/affine_stride_tower_state.py)

| Native input | Mixed root labels | Child tables | Child offsets unranked | Shifted lookups | Exact child calls by descending degree | Empty child calls | Certified minimum | Initial minimum probability |
| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| \(n=8,\ p=3217\) | 32 | 35 | 3,520 | 1,433 | \(7,9,7\) | 3 | 11 | \(1/2\) |
| \(n=16,\ p=1153\) | 32 | 15 | 2,388 | 323 | \(3,4,3,3\) | 4 | 4 | \(1\) |
| \(n=8,\ p=337\) | 16 | 17 | 456 | 249 | \(3,4,4\) | 3 | 6 | \(1\) |

The call columns include all memoized affine subproblems and the exact scalar leaves, including one empty pure-target call at each child degree on these inputs. The three runs priced 22, 6 and 5 split-budget pairs respectively. The optional \(\texttt{--audit}\) argument independently enumerated the original cap after the mixed physical state and the pure minimum certificate had been determined. It found 16, 32 and 16 original minimum words respectively.
