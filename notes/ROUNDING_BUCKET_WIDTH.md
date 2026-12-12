# Physical grade pruning leaves wide signed rounding buckets

Let \(n\) be dyadic and let \(P=\ker(\sigma:\mathbb Z^n\to\mathbb F_p)\), where \(\sigma(x)=x(\omega)\) at a specified primitive \(2n\)-th root. Write \(q(x)=\|x\|_2^2\), let \(\mu\) be the true positive minimum, and put \(h=\lceil\mu/2\rceil\). Consider a guide rounding chart in which the first half \(u\) is restricted by the guide and \(q(u)\le h\), and the opposite \(y\) has all its ordinary integer digits and \(q(y)\le h\). A physical pair has the exact difference grade \(q(u-y)=\mu\). A native pair also satisfies \(\sigma(u-y)=0\).

The following obstruction applies to a literal residue-indexed signed transfer. It permits arbitrary dependence of the guides, rounding restrictions on \(u\), and spatial split on the full prime and root. Before the native merge, one may even discard every half-record that has no opposite physical half with the required total energies. On almost every hard-band prime, any chart containing a native pair still has \(2^{n/32768-o(n)}\) distinct residue records at one exact half-grade tuple on one side of every spatial split. This includes charts with only one native pair. The proof uses the actual winning pair as a witness for physical extendibility. [Signed bucket transfer](MIDPOINT_ROUNDING_CONCENTRATION.md#signed-readings-on-the-entire-rounding-cube)

## The companion must use more than one digit type

Fix a native pair and write \(f=u-y\). Use \(\beta=.067310\), so \(\mu\le\beta n\) in the hard band for all sufficiently large \(n\). Take the two groups

\[
 I_0=\{i:u_i=0\},\qquad I_1=\{i:|u_i|=1\}.
\]

On \(I_0\) a type means the integer \(y_i\); its mode is zero because \(|I_0|\ge n-h\) and \(y\) has at most \(h\) nonzero coefficients. On \(I_1\) a type means \(\operatorname{sgn}(u_i)y_i\). Take a most frequent type \(m\) there, or set \(m=1\) if that group is empty. Let \(s_j\) count the sites in group \(I_j\) not in its mode. There is no restriction on the remaining sites \(|u_i|\ge2\).

Put \(\delta=1/8192\) and \(k=1-m\). Suppose \(s_0+s_1\le\delta n\), and define a bulk word by deleting these at most \(\delta n\) physical digits from \(f\). On its good \(I_0\) sites the bulk word is zero. On its good \(I_1\) sites it is \(k\operatorname{sgn}(u_i)\). There are at most \(h/4\) sites with \(|u_i|\ge2\). This gives three cases.

* If \(k\) is even, all odd coefficients of \(f\) lie in the exceptional sites or where \(|u_i|\ge2\). This gives at most \(h/4+\delta n<n/60\) odd coefficients for large \(n\), excluded on almost all primes in the hard band by the minimum parity bound.
* If \(k=\pm1\), the bulk word satisfies \(s_{\rm unit}+4s_{\rm high}\le h\), where \(s_{\rm unit}\) counts physical coefficients of magnitude one and \(s_{\rm high}\) counts those of magnitude at least two. Each unit consumes at least one unit of the anchor energy, and each higher digit occurs where \(|u_i|\ge2\) and consumes at least four. The bulk word also has energy at most \(\beta n\).
* For all other odd \(k\), \(|m|\ge2\). Each good \(I_1\) site then consumes at least four units of the opposite energy. The bulk support is at most \(h/4+h/4=h/2\), with the same cap \(\beta n\).

The second and third cases give upper bounds on **physical difference words**, rather than pairs or anchors. They therefore allow arbitrarily prime-dependent anchors. For the second count, use the generating weights \(z^{q(f)}w^{s_{\rm unit}+4s_{\rm high}}\) with \(z=.999,\ wz=1/57\). The tail satisfies \(\sum_{b\ge2}z^{b^2}\le z^4/(1-z^5)\). The resulting upper exponent to base two before restoring the exceptions is

\[
 \frac{\beta}{2}\log_2 57
 +\frac{\beta}{2}\log_2(1/z)
 +\log_2\!\left(1+\frac2{57}+\frac{2}{57^4(1-z^5)}\right)+o(1)
 <.246161+o(1).
\]

For support density \(s\), selecting sites, signs and a weak composition of at most \(\beta n\) bounds the number of words by exponent

\[
             K(s)=H_2(s)+s+(s+\beta)H_2\bigl(s/(s+\beta)\bigr)+o(1).
\]

Here the composition is a bound on the digit sum, using \(\|f\|_1\le q(f)\). The third case has exponent at most \(K(\beta/4)<.200806+o(1)\). In either case restoring the exceptional sites and digits adds at most \(K(\delta)<.003174+o(1)\); this uses the same signed composition bound and does not charge \(\log n\) bits separately for each exceptional value. The total exponents are less than \(.2494+o(1)\) and \(.205+o(1)\), respectively.

For a nonzero physical word on these lists, the absolute field norm is a nonzero integer of magnitude at most \((\beta n)^{n/2}\), by Parseval and AM–GM. Any primal evaluation zero at any input root makes \(p\) divide that norm. It can have only \(O(\log n)\) distinct divisors \(p\) in \([2^{n/4},2^{n/4+1})\). The hard band has \(2^{n/4-o(n)}\) split primes, so the union of exceptional primes from these two lists has vanishing relative size. The parity exclusion in the first case holds on a set with the same density-one property. The union bound is uniform over the choice of primitive root. Hence on almost every such prime every native pair at the stated caps satisfies \(s_0+s_1>\delta n\). [Linear first-shell cap](SIGNED_JOHNSON_JOIN.md) · [Parity and hard-prime count](MIDPOINT_PARITY_FIBERS.md#a-linear-parity-support-bound-on-hard-primes)

## From the winning pair to many extendible half-records

Choose a group whose nonmodal count \(s\) exceeds \(\delta n/2\). Its integer types can be partitioned into two disjoint pools of types each containing at least \(\lfloor s/2\rfloor\) members of the group, counting multiplicities. To see this, add complete types until their total first reaches \(s/2\). The largest whole type has size at most the group size minus \(s\), so the remaining pool also contains at least \(s/2\), up to integer rounding.

At any spatial split, choose a side containing at least half the sites in that group. Take \(2l\) positions there, with \(l=\lfloor s/4\rfloor\), and take \(l\) original members of each pool. For every \(l\)-subset of the chosen positions assign the first pool's chosen values to that subset in fixed order and the other pool's values to its complement in fixed order. Use one fixed assignment of the remaining types outside those \(2l\) positions. On \(I_1\), undo the sign adjustment when placing the opposite digit. These operations preserve the first-half word \(u\), the global multiset of opposite types in each group, and the actual energies on both sides of the spatial split. Indeed on \(I_0\) the two relevant costs are both \(y_i^2\); on \(I_1\), type \(v\) contributes \(v^2\) to \(q(y)\) and \((1-v)^2\) to \(q(u-y)\). All candidates agree on the other side and extend to a physically valid pair with exact original difference grade \(\mu\). No test of physical grade compatibility can discard these records before comparing the original residue.

The \(l\)-subsets produce \(\binom{2l}{l}\) distinct partial opposite words at the same three spatial half grades. Any two with the same partial original residue give a nonzero native difference after zero padding, so their squared distance is at least \(\mu\). Their individual energies are at most \(h\), whence their integer inner product is at most \(h-\mu/2\le1/2\), and therefore nonpositive. There are at most \(2n+1\) such partial words at one residue. For nonzero words, normalize their Gram matrix \(G\) to unit diagonal. Off-diagonal entries lie in \([-1,0]\); the nonnegative sum of all entries and the inequality \(G_{ij}^2\le -G_{ij}\) give \(\operatorname{tr}(G^2)\le2\operatorname{tr}(G)\). Cauchy–Schwarz on the eigenvalues then bounds their number by twice the dimension. An additional zero word costs one.

Since the anchor remains fixed, distinct partial opposite residues give distinct partial difference residues. Thus the literal transfer must retain at least

\[
                  \binom{2l}{l}/(2n+1)
                     \ \ge\ 2^{n/32768-o(n)}
\]

keys at one half-grade tuple. The same lower bound applies after any relabeling that preserves distinct original residues. The nonnegative unmarked count is positive in every one of these keys; cancellation of the signed marks cannot remove their unmarked records. The theorem concerns explicit tables and the separate physical pruning described here. Symbolic contraction or a coupled arithmetic constraint that uses the actual native equation can reduce a different intermediate state.

There is also a degree consequence for a single mask of the original additive residue. The other spatial side is fixed throughout the permutation family, so the full physical labels include the same number of distinct residues. A polynomial in that residue over \(\mathbb F_p\), or an extension field, that agrees with the native indicator on the entire physical chart is nonzero at the genuine pair and vanishes at all distinct foreign labels exhibited by the family. Its degree is at least \(2^{n/32768-o(n)}-1\). The same holds for the numerator of a rational mask whose denominator is nonzero at the attained labels. For a polynomial in one raw integer evaluation before modular reduction, distinct residues already give distinct raw integers, so an analogous bound holds in characteristic zero. This test is for one residue-dependent mask on the chart, leaving factored circuits and joint physical readings as distinct possibilities.

## Exact replay with a unique native pair

At \(n=16,p=4166689,\omega=3129791\), the input LLL incumbent is \(15\). The existing signed bucket scheduler tests four guide orbits before obtaining a unique pair at difference energy \(14\) and caps \(7,7\). The replay charges those exact transfers. The recovered anchor has eleven zero positions, with opposite types consisting of two positive units, two negative units and seven zeros there. The 1,980 permutations of these entries keep both original half capacities and the exact difference grade; exactly one gives an original native pair. Every balanced spatial split has a side with at least six zero-anchor sites. Placing all four units at those sites gives at least 90 distinct residue keys at an exact common spatial half-grade tuple, with the opposite spatial side fixed. The replay verifies this over all 957 possible zero-site sets on that larger side, and checks the entropy constants using ball arithmetic. [Replay](../code/experiments/rounding_bucket_width.py)

Arithmetic edge pruning, supporting permutation orders and signed aggregates give input-priced alternatives on covered charts. [Progression cuts](NATIVE_AP_EDGE_SEPARATORS.md) · [Permutation gap cuts](PERMUTATION_WRAP_GAPS.md) · [Signed next-window selection](AGGREGATE_SYMBOL_WINDOWS.md)
