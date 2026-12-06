# Choosing a physical window from a signed root histogram

Let \(x\in\{0,1\}^D\) be an injective address of a physical record. Let \(w(x)\) be its signed rational weight, after aggregating all histories with that address. The input operation used below returns the exact histogram
\[
 H_a(j)=\sum_{a\cdot x=j\bmod\ell}w(x)
\]
for a supplied \(a\in\mathbb F_\ell^D\) and one prime \(4D<\ell=O(D)\). A constant shift of the score only permutes the bins. If \(w\) is a signed sum of independently represented populations, add their histograms on the same addresses. Each population can emit the bits in its own order. The operation costs one \(\ell\)-state additive register on a transfer that already prices the population. A digit emitting several bits can contribute their weighted sum in one transition. Encoding the original words instead of the derivations requires the prescribed aggregation or a canonical representation.

## One measurement after an exactly cancelled root

If \(w\ne0\), a uniform \(a\) gives at least one nonzero bin with probability at least \(1-D/\ell\). If in addition \(\sum_x w(x)\ge0\), some bin is strictly positive on the same event. This includes total zero and a single positive record amongst exponentially many candidates.

Indeed \(P(Z)=\sum_x w(x)\prod_{i:x_i=1} Z_i\) is a nonzero multilinear polynomial of total degree at most \(D\). Distinct physical addresses give distinct monomials. Put \(Z_i=\exp(2\pi i a_i/\ell)\). The grid polynomial identity bound gives \(\Pr[P(Z)=0]\le D/\ell\). The bound follows by induction on the variables, separating the highest power of the last variable and applying the univariate root bound when its coefficient survives. But \(P(Z)=\sum_j H_a(j)\exp(2\pi i j/\ell)\). Therefore the algorithm only has to test the rational bins for zero or for positivity. No numerical separation between a tiny complex amplitude and zero is required. An empty signed support always gives an all-zero histogram. [Polynomial identity testing on a finite grid](https://people.seas.harvard.edu/~salil/cs225/spring07/lecnotes/lec2.pdf)

One fixed nonzero bin also permits deterministic descent using this same operation. For a literal prefix \(\pi\), set \(m_\pi(x)\) to the number of differences from its prescribed bits. It is affine in \(x\), and \(m_\pi=0\bmod\ell\) exactly on the prefix. Write \(H_g\) for the histogram of an affine scalar score \(g\), and \(S=\sum w\). For any bin \(j\),
\[
 \ell\sum_{g(x)=j,\,m_\pi(x)=0}w(x)
   =\sum_{u\in\mathbb F_\ell} H_{g+u m_\pi}(j)-S+H_{m_\pi}(0).
\]
A record with nonzero mismatch hits the named residue for exactly one multiplier. A record with zero mismatch hits for every multiplier or for none. This proves the identity also for negative weights. Starting from a positive bin, compute its mass on the zero child of the current prefix. Subtraction gives the one-child mass. At least one child stays positive. After at most \(D\) steps recover a literal \(x\) with \(w(x)>0\). Keeping a nonzero child instead recovers an arbitrary nonzero-weight record if no sign condition is available. The price is \(O(D\ell+\log(1/\xi))\) scalar histogram calls, including repeated independent root tests to give failure probability at most \(\xi\) on nonempty signed support.

## Two physical views

On a common physical candidate set \(E\), let \(A,B\) be the records passing the respective two checks, and suppose both together characterize the desired records. Take
\[
 w=1_A+1_B-1_E.
\]
Its positive records are precisely \(A\cap B\), and its negative records fail both checks. If the input establishes \(|A|+|B|\ge |E|\), the preceding algorithm returns a verified joint record whenever one exists, at the cost of separate marked root histograms of \(A,B,E\). If the intersection is empty under that inequality, \(w\) vanishes identically. Failure on a nonempty intersection has the stated one-sided probability. In particular if both checks accept half of \(E\), a single common record is recoverable even when none of the three unmarked counts singles it out. The two child diagrams may have different traversal orders since the common score is additive. Separate counts over different physical objects do not define these three histograms.

The sign condition matters. For arbitrary \(A,B\) with \(|A|+|B|<|E|\), a nonzero signed bin can be entirely double failures. An input-checkable certificate or an alternative signed measure is needed to turn such a measurement into a preserving window.

Negation gives an exact native example of the balance condition. Take a nonzero-word grade closed under \(x\mapsto-x\), an integer discrepancy with \(d(-x)=-d(x)\) whose zero is the desired comparison, and an odd orientation \(t(x)\in\{-1,1\}\), such as the sign of the first nonzero physical digit. The strict tests \(2d(x)+t(x)>0\) and \(-2d(x)+t(x)>0\) each accept half the grade. Every word with \(d(x)\ne0\) passes exactly one. At zero discrepancy the signed weight is \(t(x)\). Thus the two marginal histograms suffice on this grade if their respective strict inequalities can be priced. An inexpensive pointwise evaluation of a sign does not bound the cost of summing it on all physical addresses.

There is a shorter preparation for this symmetric case. On the actual split prime row let \(p=2m+1\), let \(s(x)\) be the native residue, and fix the single interval \(I=\{1,\ldots,m\}\) once, before selecting any word or prefix. For an arbitrary physical-address predicate \(P\), write \(N_I(P)\) for the number of records satisfying \(P\) and \(s(x)\in I\), and \(N_E(P)\) for its unrestricted count. Then
\[
                  N_{\rm native}(P)=N_E(P)-N_I(P)-N_I(P\circ(-1)).
\]
Indeed \(I\) and \(-I\) partition the nonzero residues, and negation is a bijection of \(E\). The same formula uses \(d(x)>0\) for an odd integer discrepancy. A vector equality in a signed integral frame can be packed into one such discrepancy: take a balanced radix greater than twice the maximum absolute coefficient and use positional encoding of the discrepancy vector. Its sign is an ordinary comparison of the two packed keys, and its vanishing is their full equality. The bit height of the packed key is charged.

For prefix counts each of the three terms needs only the zero bin of one small additive mismatch counter. Negating a digit inside the mismatch lookup works if physical digits are emitted locally. For a strictly bit-additive interface one can include both the original and negated digit encodings in the address so that negation permutes their positions. This doubles its length. Exact prefix counts give deterministic witness or emptiness, and conditional square-root rotations prepare the uniform physical state, to any specified gate precision. A measured half-circle count on the entire grade already determines the unmarked native count by the same identity. Thus an exact broad half-circle pricer on the original physical grade would itself be substantial arithmetic progress.

For a scalar cut with opposing raw scores \(a,b\), one can see the price directly. If each side attains \(M\) common values \(s_1<\cdots<s_M\) on a Cartesian chart, the matrix of \(1[a\ge b]\) restricted to these representatives is triangular with ones on its diagonal. It has rank \(M\) over every field. For \(1[a>b]\) the same minor has rank \(M-1\). More generally the rank of \(1[a\ge b]\) is exactly the number of distinct nonempty initial segments of the sorted right scores selected by left scores. Successive distinct row vectors differ on disjoint nonempty intervals. This rules out a bounded sum of separated linear contractions for arbitrary left and right weights across such a cut. Different transfer orders, the unweighted native instance, and cuts with few interleavings are still possible.

## Deterministic readout with written marginal transfers

Suppose each of a fixed number \(c\) of marginal diagrams reads the physical bits exactly once in its own fixed order. In each layer replace every edge weight \(v\) emitting bit \(b\) at site \(i\) by \(vZ_i^b\). Summing paths gives its physical generating polynomial, even with several histories per address. The joint signed polynomial is a sum of \(c\) read-once oblivious arithmetic branching programs (ROABPs). Its diagrams can use different orders. Deleting the edges inconsistent with a named physical prefix preserves these properties. Theorem 3.2 of Gurjar, Korwar, Saxena and Thierauf decides whether such a sum is identically zero in \(W^{O(2^c)}D^{O(c)}\) field operations at width \(W\) and individual degree one. [Deterministic identity testing for a sum of ROABPs](https://www.cse.iitb.ac.in/~rgurjar/papers/sumROABP.pdf)

Apply this identity test at the root. An identically zero result is an exact emptiness certificate when the desired records are precisely the positive ones and the total is nonnegative. Otherwise retain a nonzero restricted polynomial at each bit until one obtains a physical record \(y\) with \(w(y)\ne0\). If \(w(y)<0\), the complement of this one record has strictly positive total. Compute ordinary signed prefix totals by running each pinned diagram with \(Z_i=1\), subtracting \(w(y)\) exactly on prefixes containing \(y\). Positive descent now returns an actual positive record. This gives deterministic witness or emptiness on the balanced two-view chart with three written transfers, with no need to put the diagrams into a common variable order.

For bit cost, rational transition weights may be cleared by a common positive denominator per layer, followed by a common rescaling of the diagrams. The bit lengths of those denominators and a bound on the logarithm of the sum of absolute path weights are polynomial in the written diagrams. Compute the white-box identity tests over successive small prime fields whose product exceeds twice the resulting absolute coefficient bound. A nonzero integer coefficient survives in some tested field. Prefix restrictions only reduce the absolute path-weight bound. This pays polynomial bit complexity for constant \(c\) and polynomial written width, and quasipolynomial cost for quasipolynomial written width. An implicit tower transfer must still provide the requisite access or an independent exact histogram price.

## Foreign differences on a donor tensor

There is a separate sufficient condition that avoids finding a rare prime multiplier. Draw an actual pair of physical donors, put \(D_0=u-v\) and \(Q=\|D_0\|^2\in\{0,\ldots,H\}\), and take the wanted threshold \(B\ge1\) integral. Let \(h\) denote the original prime row modulo \(p\). Suppose some integral lift \(b\equiv t h\bmod p,\ t\ne0\), satisfies
\[
 \mathbb E\,G_b>0,\qquad
 G_b=Q\big(B+1-Q-(B+1)(b\cdot D_0)^2\big).
\]
The algorithm need not know \(t\), \(b\), or their density amongst all scales. On the *same* donor law use the fixed nonnegative weight \(V=Q(B+1-Q)^2\) and let \(L=\max(B,H,1)\). On the desired set \(T=\{D_0\in\ker(h\bmod p),\,1\le Q\le B\}\) one has \(G_b\le V\). On its complement with \(V>0\), either \(Q\ge B+2\) or the nonzero integer \(b\cdot D_0\) has magnitude at least one. In both cases \(G_b\le-Q\le-V/L^2\). At \(V=0\) one still has \(G_b\le0\). Consequently
\[
             \frac{\mathbb E[V1_T]}{\mathbb E V}>\frac{1}{1+L^2}.
\]
Neutral native mass at \(Q=B+1\) can be arbitrarily large. Its entire contribution to the sampling weight is zero. For two half-budget donors \(H\le2B\). Conditional masses of \(V\) have physical degree six. For independent donors they can be computed by expanding their separate marked moments on each address prefix. Exact weighted sampling followed by the original membership and energy checks finds a genuine difference in expected \(O(1+B^2)\) trials in the half-budget case. The actual conditional moments and numerical cap are part of this cost.

If the donor law is already supported through \(B\) and \(B\) is the first positive native grade, a sharper bound follows. Weight by \(Q^2\). Every desired difference has \(Q=B\), \(G_b\le B\), and every nonzero foreign difference has \(G_b\le -Q^2\). Positivity gives \(\mathbb E[Q^2 1_{T^c}]<B\,\Pr(T)=\mathbb E[Q^2 1_T]/B\). The success probability on this law exceeds \(B/(B+1)\). This last bound needs actual support through \(B\), which two separate half caps alone do not guarantee.

At the first positive native grade one can remove the upper bound on the donor energies and use **only quadratic moments**. Retain \(Q\equiv B\bmod2\) and sample with weight \(Q\). Every discarded record has \(G_b\le0\), as a positive value requires a native word with \(Q=B\). Among retained records, a true word has \(G_b\le Q\). A nonzero foreign record through \(B\) has \(G_b\le-Q^2\), and an overbudget record has \(Q\ge B+2\), hence \(G_b\le-Q\). Positivity of the original expectation gives
\[
 \mathbb E[Q\,1_T]>\mathbb E[Q\,1_{\{Q\equiv B\bmod2\}\setminus T}].
\]
The probability of drawing an actual minimum exceeds one half. The parity is the sum of the donors' individual energy parities because their cross term has a factor two. On exact splits with \(q(u)+q(v)=B\) it holds automatically. More generally a single extra parity counter on each side suffices for an integral Gram matrix. A positive guard on an affordable chart remains a sufficient hypothesis, and no multiplier has to be located or supplied.

For a general native input the Hadamard frame supplies no proof that such a positive signed guard, or the two-view cardinality inequality above, holds on an affordably priced chart. The independent routing theorem gives windows that preserve every physical parent, while its marginal work still depends on the attained population. [Full allocation statement](LARGE_DIGIT_ALLOCATION_WINDOWS.md) · [Coherent signed readout](STREAMING_HADAMARD_STATE_PREPARATION.md) · [Input selection of the multiplier when its reading is needed](MOMENT_SELECTED_PRIME_MULTIPLIERS.md)
