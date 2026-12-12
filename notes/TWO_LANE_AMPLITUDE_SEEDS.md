# Selecting a native modular amplitude from two physical lanes

Let \(n=mb\) be dyadic, \(X^n=-1\), \(Y=X^b\) and \(F=\mathbb Q(Y)\) of degree \(m\). Write \(f=\sum_{j=0}^{b-1} X^j f_j(Y)\) with integral coefficient blocks and \(q(f)=\sum_j q(f_j)\le B\). Fix the native equation \(f(\omega)=0\bmod p\), where \(\omega\) has order \(2n\) modulo the odd prime \(p\), and let \(\theta=\omega^b\). A supplier gives arbitrary scalar entries \(g_j\in\mathbb F_p\) and predicts
\[
       f_j(\theta)=g_j+c\beta^j
\]
at its matching lanes. The amplitude \(c\in\mathbb F_p\) is unknown. The mode \(\beta=\omega^a\) has odd exponent. Hidden relative modes cost at most \(b\) trials since their exponents satisfy \(a\equiv-1\bmod 2m\); an arbitrary hidden odd exponent costs at most \(n\) trials. The supplier can give its entries directly in the residue field. No bound on an integral reference lift enters this construction.

## A pair gives a specified short lift

Choose a dyadic \(D\mid b\) with \(p^{D/n}\ge3\sqrt B\). The ensuing guarantee uses a pair of matching lanes in one residue class modulo \(D\). The sufficient count is more than \(D\) matching lanes. In particular this count requires \(D<b\). Put \(E=\mathbb Q(Z)\), \(Z=X^D\), \(d=n/D\), \(N=b/D\), so \(Z^N=Y\). The kernel of evaluation \(Z\mapsto\omega^D\) is a conductor ideal of index \(p\). In the ordinary coefficient metric it is semistable because its canonical first Harder–Narasimhan subspace is invariant under irreducible scalar rotation. Its least normalized determinant is \(p^{1/d}\). The released list decoder B(a) at parameter three therefore finds the unique integral element of coefficient length at most \(\sqrt B\) of any named residue, or returns an empty result, with its stated bounded error. Two eligible elements would have a difference of length at most \(2\sqrt B<p^{1/d}\), contrary to norm divisibility. The same conclusion holds in \(F\) since \(p^{1/m}\ge p^{1/d}\). Repetition and a union bound cover all calls in the search. [Semistability, decoding radius and original theorem](SPLIT_PRIME_DESCENT.md)

For every \(j<k\) congruent modulo \(D\), ask the decoder in \(E\) for the actual input residue
\[
                     g_k-\beta^{k-j}g_j.
\]
If both predictions match, the required lift is
\[
          h=f_k-Z^u f_j,\qquad u=a(k-j)/D .
\]
The slots \(0,u\bmod N\) in the power basis over \(F\) are distinct: \(a\) is odd and \(0<k-j<b\). Signed rotation is isometric. Thus \(q(h)=q(f_k)+q(f_j)\le B\). From a returned lift require all other slots to vanish, read \(f_k\) in slot zero, and read \(-f_j\) in slot zero of \(Z^{-u}h\). These operations include the signed wraps. The pair now gives a concrete amplitude
\[
                 c=\big(f_j(\theta)-g_j\big)\beta^{-j}.
\]
A correct pair produces the true amplitude on every lane, including lanes outside its class. An incorrect pair produces at most one trial amplitude. One may then ask the named-residue decoder in \(F\) for all affordable blocks on this supplier's entire table. The pair stage makes at most \(\binom b2\) calls per tested supplier and mode, each quasipolynomial in the input bits. It enumerates neither physical pilot blocks nor scalar amplitudes modulo \(p\).

## Propagating amplitudes between suppliers

Suppose a distribution on a written inventory of instantiated suppliers gives the correct modular value weight at least \((1+\epsilon)/2\) at each of a good set \(I\) of lanes, \(0<\epsilon\le1\). Different suppliers may account for different lanes. Take an odd \(L\ge2\epsilon^{-2}\log(2b)\). Hoeffding's inequality and the union bound give an ordered sample of \(L\) occurrences with a strict majority simultaneously on all good lanes. Enumerate the supplier and mode of each occurrence, allowing repetition and independent amplitudes. Let \(C_j\) be the occurrences correct at \(j\) in a witnessing sample. Every \(C_j\) for \(j\in I\) has more than half the occurrences.

If two good lanes are in one \(D\)-class, their correct sets intersect, so the pair stage seeds a true amplitude on at least one occurrence. This holds if \(|I|>D\). At every good lane, all occurrences in \(C_j\) agree on one scalar. Form the graph on the union of these sets with edges joining occurrences that agree on such a lane. Since every two good sets intersect, this graph is connected. It has a spanning tree on at most \(L\) occurrences, rooted at the seeded occurrence. Try all such subsets, rooted trees, and edge labels \(j\). An edge from a parent with known amplitude \(c_u\) determines its child's amplitude exactly:
\[
      c_v=\big(g_{u,j}+c_u\beta_u^j-g_{v,j}\big)\beta_v^{-j}.
\]
One may discard the edge if its scalar has no affordable physical lift. Every genuine edge survives. Give inactive occurrences arbitrary amplitudes. On the witnessing tree all strict majorities on \(I\) remain correct, even if some of their suppliers have no true amplitude in an individual pair list of their own. This removes any extra allowance for losing weak suppliers.

Compute each scalar majority and request its unique physical block in \(F\). If every lane is good, these calls give the full word. For at most \(h\) arbitrary missing lanes, try their positions and arbitrary affordable physical blocks on all but one of them. The original evaluator then determines the residue in \(F\) at the last lane, so a single B(a) call completes it. Handle zero missing lanes directly. The final step costs at most \((1+b)^{O(h+1)}(2\lfloor\sqrt B\rfloor+1)^{m\max(h-1,0)}\) times a quasipolynomial per call. Thus one missing lane has no factor exponential in its physical degree.

There is a stronger endpoint if all missed lanes lie in one unknown \(D\)-class. Try \(j_0\bmod D\) and retain the decoded majorities off that class, discarding a trial if a required block is missing or unaffordable. Inside the class write
\[
              U=\sum_{j\equiv j_0\bmod D}X^{j-j_0}f_j\in O_E .
\]
The known outside word \(v\) gives the *original* residue \(U(\omega^D)=-\omega^{-j_0}v(\omega)\). Distinct physical slots give \(q(U)\le B\). One call in \(E\) recovers the whole class, including as many as \(b/D\) unknown blocks and any covered blocks that were dropped. The seed needs a matching pair of good lanes as before. Check the original prime, nonzero condition and total energy of every final word.

For a supplier inventory of size \(G\), the search before the final completions has at most \((1+2nG)^L(bL)^{O(L+1)}\) trials up to polynomial factors. This pays for amplitude seeds, all erroneous trees and edge choices. No enumeration of a physical block alphabet is needed when the final erasure occupies one class. Polylogarithmic \(L,\log(2+G)\) give quasipolynomial total cost in that case, including at large physical block degree. A covered global minimum makes the cheapest verified output globally optimal. Coverage by the supplied modular tables on arbitrary inputs remains unproved. [Physical majority construction](NATIVE_RELATIVE_MODE_AGREEMENT.md)

## One recovered block supplies all the other lists

The pair decoder also gives both endpoint readings. Try each recovered pair endpoint as a pilot \((j_*,v_*)\). For *every* written supplier and trial mode set \(c=(v_*-g_{j_*})\beta^{-j_*}\). Add each affordable physical block decoded from this table to its lane's list. Under a distribution with correct weight strictly greater than one half on each good lane, a correct same-class pair supplies a true pilot. For every other good lane \(j\), the sets of instantiated suppliers correct at \(j_*\) and at \(j\) intersect. The fitting amplitude for their common supplier is exactly the one computed at the pilot. Thus the resulting list contains \(f_j\) for every good \(j\). The positive margins can be arbitrarily small. More generally the same proof requires only an attainable true pilot and a supplier that fits that pilot together with each retained lane, possibly a different supplier at each lane.

Each list has size at most the number of supplier-mode pairs, bounded by \(nG\). Try all tuples of listed blocks off the erased class and apply the original congruence to complete it as above. The total cost at the tested cap is \((1+nG)^{O(b+1)}\operatorname{poly}(b,n)\) times the cost of one decoding call, including the search for a pilot and the location of the erasure. With polylogarithmically many lanes and \(\log(2+G)\) polylogarithmic, this is quasipolynomial even as the correct weights approach one half. For larger \(b\), the preceding tree cost depends on the sampled occurrence count \(L\).

## What the replays test

In the degree-32 and degree-64 native benchmarks, the builder masks each of the 32 signed LLL reference tables from the majority replay by a different modular mode and amplitude. Both are generated from the fixed pseudorandom seed 20261204. The receiving algorithm gets only the scalar tables and native parameters. It tries every relative mode, asks the pair queries, and retains each reconstructed table with more than \(D\) individually affordable blocks. All 32 hidden physical references are recovered, and the receiver verifies that no additional long table was produced. Neither input has even one affordable raw supplier entry before correcting its amplitude. These constructed masks test blind acquisition. Independent random supplier entries serve as a control for coverage.

| Native input \((n,p,\omega)\) | \(D\) | Pair queries | Distinct recovered physical templates after three-reference majority | Two-change templates giving a minimum | Distinct minima obtained |
|---|---:|---:|---:|---:|---:|
| \((32,5953,2840)\) | 8 | 4,096 | 1,199 | 144 | 56 |
| \((64,67073,1266)\) | 16 | 16,384 | 1,519 | 20 | 12 |

Here \(m=2\) and the cap is four. The finite B(a) backend stores the 13 actual Gaussian words and 89 actual degree-four words through the cap, keyed by residue, and checks injectivity. The table size is independent of the native prime. Uniform selection among the distinct majority templates before two-block repair therefore gives success probabilities \(144/1199\) and \(20/1519\). Independent random tables with the same dimensions give zero long tables in both controls.

A separate planted test at \(n=32,p=5953,\omega=2840\) checks the spanning-tree step and a whole-class erasure. The three modes are written and their amplitudes are withheld. At \(m=1,D=8\) the class \(j=0\bmod8\) has four unknown physical sites. The known test minimum \(1+X^5+X^{16}+X^{19}\) has two nonzero digits in that class. Outside it the first two suppliers each miss a different occupied lane. The third supplier hits precisely the sites \(1,5,19\), all in different classes. The pair search seeded the planted amplitudes of the first two suppliers and missed the third. Taking products of the three individual seed lists with an optional zero gave four assignments and no solution. Equality-edge propagation priced 3,712 edge trials and 78 distinct completed amplitude assignments. One admissible class decode recovered the planted minimum. The verifier checked the returned set against independent full-shell enumeration. This example tests the stated synchronization mechanism with supplied correlated tables; it provides no construction of a covering supplier on a general prime. [Run the exact pair, synchronization and random-control replays](../code/experiments/two_lane_amplitude_seeds.py)

The single-pilot version examined all 28 distinct recovered pilot readings on the same input. It tested 28 complete outside tuples and performed 28 class decodes. The distinct output was the same verified minimum.

## How often unrelated modular tables supply even one pair

For \(G\) independently uniform tables, fix two distinct lanes, a supplier and a mode. Its difference \(g_k-\beta^{k-j}g_j\) is uniform in \(\mathbb F_p\). The number of *physical* pairs of blocks through combined budget \(B\) is at most \(2^{2m}\binom{2m+\lfloor B\rfloor}{2m}\), by counting absolute values of total sum at most \(B\) and their signs. Each such pair fixes one residue for the table difference. A union bound over all choices, including all odd modes, bounds the probability of even one compatible pair by
\[
         \binom b2\,nG\,2^{2m}\binom{2m+\lfloor B\rfloor}{2m}/p .
\]
This bound allows the target and the supplier to be chosen after seeing all the data. If \(B=O(n)\), \(p\ge2^{n/4}\), \(b\to\infty\) and \(\log G=o(n)\), the probability is at most \(2^{-n/4+o(n)}\) because \(m=n/b\) and the ball factor has logarithm \(O((n/b)\log(2+b))\). Thus the random controls test a source that provably fails throughout this range. The masked reference experiment retains arithmetic correlations between entries.

Unrelated suppliers can give different affine two-lane equations along one physical tree. Even without a seed, each priced pair yields a physical affine line or a singleton, and the original native check can select the last value. [Exact edge pricing and native check](NATIVE_PAIR_EDGE_TREES.md)

An alternative for the canonical two-block split searches independent lower-field unit corrections on the two physical halves. On the degree-64 input at 92801 both corrections are needed to improve the incumbent. [Unit correction and complete controls](LOWER_FIELD_UNIT_ARM_JOIN.md)
