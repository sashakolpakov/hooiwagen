# What a transverse cut can cover in a disjoint native join

Let the physical coefficient sites be split into two disjoint unions of lanes over a dyadic conductor subfield of degree \(d\). Write a trial as \(f=x+y\), with \(x,y\) in their respective blocks. Squared coefficient energies add. At the native prime \(p\), a mixed minimum has two nonzero, opposite syndromes: a nonzero native child would have smaller energy than the minimum. Let \(\mu\) denote the native squared minimum.

## A first-shell representative already gives the answer

Suppose the neighborhood of \((a,b)\) around this trial passes either transverse minor test, and the anchor syndrome pair is zero or projectively equal to the trial's syndrome pair. On the winning plane the Cramer identity has the specific form
\[
                   \Delta f=\Delta x+\Delta y .
\]
Indeed \(x,y\) are independent over the lower field by their disjoint, nonempty lane supports. The vanishing residual certified by the cut therefore reads
\[
                  \Delta\big((x-a)+(y-b)\big)=0 .
\]
The field determinant \(\Delta\) is nonzero. Consequently **\(a+b=f\)**, even for overlapping or foreign representative records. If the representative also respects the original split, physical projection gives \(a=x\) and \(b=y\). A pair of native anchors respecting the split cannot cover a mixed minimum. Two matched pairs respecting it and having different sums have squared edit distance at least \(\mu\), since this distance is the squared norm of the difference of their native sums. These statements concern discovery by proximity; the same cut can exclude other planes without obtaining a minimum. [Quadratic cut and clean-pivot variant](TRANSVERSE_NATIVE_PLANE_CUTS.md)

## Radius and number of actual matched words

For either transverse test, a certified neighborhood of edit budget \(E\) containing any disjoint trial of positive total energy at most \(B\) satisfies
\[
                             E< B/(4d^2).
\]
For the whole-pair inequality take \(s_L,s_R\) occupied lanes on the two sides, so the number of nonzero two-lane minors is \(s_Ls_R\) and the total energy is at least \(s_L+s_R\). Use \(s_Ls_R\le(s_L+s_R)^2/4\). For a clean-pivot certificate apply the same inequality on the unchanged sites of its chosen set. Its certified minor count is at most the actual count there, and its anchor energy on the chosen set is at least the sum of the occupied clean-site counts. In either case the geometric inequality holds even when the disjoint trial is above the first shell.

Project the representative onto the direct sum of the prescribed child blocks. Every covered disjoint word lies at squared distance at most \(E\) from the resulting physical center. If \(2E<\mu\), the number \(M\) of distinct native words it can contain is at most
\[
                          M\le \frac{\mu}{\mu-2E}.
\]
For displacements \(v_i\) from that center, sum the pairwise squared distances. The sum over unordered pairs is \(M\sum_i\|v_i\|^2-\|\sum_i v_i\|^2\le M^2E\), while every distinct pair contributes at least \(\mu\).

On the large split-prime interval \(2^{n/4}\le p<2^{n/4+1}\), almost every admissible prime has \(\mu>.03425n\), simultaneously for every primitive native root. At \(t=1/56\), the elementary bound
\[
  \log_2(1+2t/(1-t^3))+.03425\log_2(1/t)<.249529
\]
counts all coefficient words through that radius with exponent below \(1/4\). Each nonzero word contributes only \(O(\log n)\) rational primes of the required size by its nonzero field norm. The same prime count in the degree-\(n/2\) parity subfield gives minimum \(>.040n\) there: at \(t=1/24\) the exponent per original dimension is \(\tfrac12\log_2(1+2t/(1-t^3))+.040\log_2(24)<.242\). Multiplication by \(X\) gives the identical bound on the odd half. The exceptional proportion in these two tests is exponentially small by the split-prime count. [Norm and prime counting argument](RAMIFIED_BLOCK_TRANSFER.md)

Set \(B=.067310n\). On these primes a transverse neighborhood containing any such disjoint trial therefore contains at most 57 actual native words for \(d=1\), and at most one for \(d\ge2\). This bound allows arbitrary prime-dependent centers, including adaptive choices.

## Actual occupied pairs through this cap

The signed Johnson bound gives exponentially many distinct native differences through \(B\). For clarity, the source uses signed constant-weight words of weight \(k=\lceil .03604n\rceil\). A largest syndrome bucket has size at least \(2^{(.009871-o(1))n}\). In the graph joining distinct words with normalized inner product greater than \(.06618\), an independent set has size at most \(2^{(.009844+o(1))n}\). The greedy independent-set bound supplies a vertex with at least \(2^{(.000027-o(1))n}\) neighbors. Subtracting that fixed vertex produces distinct native words whose digits have magnitude at most two and whose squared norm is at most \(.0673097456n+O(1)\). [Signed Johnson bounds](SIGNED_JOHNSON_JOIN.md) · [Signed-slice rate and independent-set bound](BIRTHDAY_SYNDROME_SEARCH.md)

For the fixed even–odd partition, first restrict the constant-weight source to exactly \(\lfloor k/2\rfloor\) even sites and \(\lceil k/2\rceil\) odd sites. These central hypergeometric weights cost only a polynomial factor in cardinality, and the same independence bound applies to the subset. On each half the source radius squared is at most \(.01802n+O(1)\). At a fixed half syndrome all distinct source words are separated by squared distance \(>.040n\) on the typical primes above. The displacement bound just proved shows that each such half-syndrome fiber contains at most 11 source words for large \(n\). Thus at most 22 neighbors of the selected vertex yield a pure difference: if one half agrees with the vertex, the other lies in its fixed half-syndrome fiber. All the remaining differences are genuinely mixed. Both child syndromes are nonzero since their total energy is below \(2\mu\). This proves an exponential occupied set in the canonical split **over the budget splits summing to \(B\)**. It also satisfies equal child caps \(B\), with the sharper joint cap \(B\). This argument gives no equal-cap \(B/2\) conclusion for the canonical split.

For a fixed partition into contiguous halves of the cyclic lane order, for fixed or polylogarithmic \(d\), one can also enforce equal child caps \(B/2\). As the starting lane of the half-window is advanced by one, its energy changes by at most \(4d\) on these differences. Opposite starts have complementary energies. Some physical rotation has both halves within \(4d\) of half the total energy. The positive linear slack between \(.0673097456n+O(1)\) and \(B\) absorbs this error. Both halves are nonzero for large \(n\), since the total is at least \(\mu\); their matched syndromes are nonzero since each half costs less than \(\mu\). The change of orientation loses at most a factor \(2n\) in the number of distinct words.

It follows that covering **all** the above occupied pairs through the joint cap with certified transverse neighborhoods costs at least \(2^{(.000027-o(1))n}\) neighborhoods. This is a lower bound on complete neighborhood coverage, even if selecting each center were free. It does not lower-bound a selector that needs only one true minimum, an algorithm which tests an entire union implicitly, or a tree that uses a different kind of cut on unvisited branches.

## Prime information needed even for approximate centers

A weaker proposal could try to put a center near a minimizing pair before decoding its unknown residual syndrome. For integral edits, \(\|(x-a)+(y-b)\|_1\le q(x-a)+q(y-b)\le E\). With the transverse radius at \(B=.067310n\), the integer search volume about the sum of any one center is at most
\[
            t^{-B/(4d^2)}\left(\frac{1+t}{1-t}\right)^n .
\]
This has binary exponent below \(.140336n\) at \(d=1,t=1/128\), and below \(.043498n\) at \(d\ge2,t=1/512\). Consider a uniform selector which obtains at most \(h\) bits of prime-specific information before emitting quasipolynomially many centers; this bound must apply to its entire emitted list, not just to each lookup table. Across all inputs its list of centers is covered by \(2^{h+o(n)}\) choices. Each nonzero affordable candidate within those volumes covers only \(O(\log n)\) hard primes by its norm. To cover a constant fraction of those primes, even under hypothetical perfect residual decoding, one needs \(h\ge(.109664-o(1))n\) at \(d=1\), or \(h\ge(.206502-o(1))n\) at \(d\ge2\). The all-input problem gives access to the complete prime and root; this last result specifically limits schemes that discard most of that information before choosing their centers.
