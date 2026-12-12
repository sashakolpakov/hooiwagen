# Refreshing the starting vectors after an artificial cut

The [agreement-window search](AGREEMENT_WINDOW_SEARCH.md) can choose its next two starting vectors from the exact minima of its own children. On the native split-prime family, \(t\) such adaptive rounds cost \(C^t\operatorname{poly}(n,S)\) for an absolute constant \(C\), including deterministic acquisition of starting vectors from the input. Thus \(O(\log n\,\log^\ast n)\) rounds fit in \(n^{O(\log^\ast n)}\operatorname{poly}(S)\); polylogarithmically many rounds fit in quasipolynomial time. Whether a shortest vector is reached within that radius remains open.

## One round and its descendants

A state is a pair of actual nonzero words \(g,h\in P\). Use the three integral features \(1,g,h\), window width \(W=7\), and the twenty normalized four-offset patterns in \([0,6]\). For each pattern construct the child in the original ideal. One can intersect the kernels from **all** left relations: the rank-inclusion proof applies to each of them. Its integer dimension is at most twelve, already from any one relation. Both \(g\) and \(h\) belong to every child since their columns occur in the feature matrix itself.

Compute **all** shortest nonzero vectors of each child by exact SVP and sphere enumeration at the minimum. An LLL first-length bound pays for the entire search independently of the numerical incumbent energy. Each child has at most \(3^{12}\) minimizing vectors by packing in its span. Every output has squared energy at most \(\min(q(g),q(h))\). If the lifting test holds, one round finds an original vector of no greater energy than any shortening by a regular two-parent comparison from \(g,h\), including every leaf assignment. Original vectors outside the represented family can also be used.

Use any ordered pair from the retained lists and the old pair as the next state. There are at most \(C=(2+20\cdot3^{12})^2\) successors. Equal-energy replacements are included. After \(t\) rounds the tree has at most \(1+C+\cdots+C^t\) states per starting pair. Each state works in original coordinates, so its bit cost stays polynomial in the original input and incumbent bit lengths. Zeros at leaf evaluations of a retained word are allowed; a modular path needs nonzero denominators at its chosen parents. The child computation itself has no such divisions.

For fixed original ring rank \(s\) the [auxiliary-modulus version](AGREEMENT_WINDOW_SEARCH.md#an-artificial-comparison-modulus-for-the-original-fixed-rank-problem) gives the same adaptive accounting directly on the supplied module and metric. Use \(1,g_i,h_i\) separately for each component. The \(20^s\) pattern tuples give children of dimension at most \(12s\), all containing the two state words. Compute in the supplied integral lattice basis. Start, for example, with all pairs of its nonzero basis vectors. The initial energy and the inverse Gram bound the coordinate bit lengths of all descendants. A sufficiently large comparison modulus can be chosen from those bounds; the actual children depend only on the features. For fixed \(s\) the branching factor is constant and the original couplings are retained. Degrees smaller than the required window are fixed-dimensional base cases.

## A deterministic native starting pool

Using the native prime itself as the comparison modulus requires checking the lifting margin. The HNF input can exceed that margin, and quasipolynomial short-basis preparation would exceed the requested initialization time. The permissible heights for **one** refresh are much larger than polynomial in \(n\).

Fix \(d=512\). For \(n\ge d\), intersect \(P\) with the first \(d\) coefficient positions. This lattice has rank \(d\) and index \(p\) in \(\mathbb Z^d\), since the constant coefficient evaluates to one. Two of the \((\lfloor p^{1/d}\rfloor+1)^d>p\) coefficient tuples in that box have the same evaluation. Exact \(d\)-dimensional SVP therefore finds a nonzero word \(u\) with
\[
                          \|u\|\le \sqrt d\,p^{1/d}.
\]
Use LLL and exact sphere enumeration, with a large absolute \(2^{O(d^2)}\) factor. There is no scan of the box. The \(n\) rotations of \(u\) are independent because multiplication by \(u\) is invertible over \(K\). Express each column of the original HNF basis rationally in the rotation basis and subtract the rounded integer combination of the rotations. Together the rotations and these remainders generate the **whole** ideal. Each remainder has length at most \(n\|u\|/2\).

The [regularization procedure](AGREEMENT_WINDOW_SEARCH.md#prime-dependent-starting-words) gives at most \(2n+1\) generators regular away from \(\omega\). Their lengths are at most \(2n^4\sqrt d\,p^{1/d}\): use at most \(2n\) generators, coefficients at most \(n\) in the regular combination, and a shift by at most \(n\) times that combination for each generator. Start all pairs once. This is deterministic polynomial bit work on the prime input; numerical energies can be exponential.

Take \(B_0=\lceil4dn^8p^{2/d}\rceil\). All descendant energies are at most \(B_0\). With features \(1,g,h\), the minor bound satisfies
\[
                         \log U\le(3/d)\log p+O(\log n).
\]
Two factors come from the anchor lengths and one from the word being covered. The cycle has \(n/2\) starts and \(\binom{7}{4}=35\) unnormalized patterns. The lifting test needs \(\lceil n/70\rceil\log p>n\log U\). In fact \(U\le384d^{3/2}n^{27/2}p^{3/d}\), using \(\|g\|_1\le\sqrt{nq(g)}\) for each anchor and the ceiling in the archimedean bound for the target. The margin holds for all sufficiently large native inputs since \(\log p=\Theta(n)\) and \(3/d<1/70\). It holds for every descendant without further regularization.

There is an effective fallback. For \(n<d\) solve the original fixed-dimensional instance. Otherwise test \(p^{1/70-3/d}>384d^{3/2}n^{27/2}\) by clearing the exponents. If it fails, \(p\) is polynomial in \(n\) for fixed \(d\), so the [exact cyclic distance transform](JOINT_SYNDROME_SEARCH.md) solves the original problem in \(O(np)\) arithmetic operations. Both the dimension-512 initialization and this polynomial have large constants.

## Allowing a long intermediate between refreshes

One can compose a fixed number \(b\) of two-parent comparisons before a refresh, using the two state words as the available companions. Intermediate energies within this block are unrestricted. At its end the three features appear in at most \(2^b\) linear combinations. Take \(W=3\cdot2^b+1\). There are at most \(\binom{W-1}{3}\) children of rank at most \(2(W-1)\), and both old words belong to all of them. Choosing a fixed \(d>6\binom W4\) gives the same native initialization and lifting margin.

Between blocks, only the two old words and the children's minimizing vectors pass to the next round. A useful longer intermediate can be lost at that boundary. The [two-step modular example](REPEATED_MODULAR_CUTS.md) illustrates why charging a whole block before replacing its endpoints can matter.

## A shortest vector reached on the second round

Take \(n=16,\ p=1889,\ \omega=1456\), with original coefficient norm, and start with \(g=X+433,\ h=X^5-914\). The twenty children in the first round have best squared length six. Their combined lists contain 24 distinct words. Keep \(h\), pair it in turn with each of the 24 words, and compute the children again. The best squared length falls to five. Independent enumeration of the full original ideal through squared length six gives minimum five and 64 minimizers. These are exact child searches in the input ideal. This finite example exercises the refresh operation directly and does not require the asymptotic lifting margin. [Executable PARI/GP replay](../code/experiments/agreement_window.gp)

A different regular generating pair on the same degree-16 ideal gives a closed set of 64 vectors that misses every minimum under any number of minimum-only refreshes. Allowing a longer child vector escapes. Arbitrarily long intermediates can be searched symbolically at quasipolynomial cost when one successful derivation uses polylogarithmically many independent directions. A uniform bound for a genuinely input-dependent starting pool remains open. [Closed set, escape and total-cost proof](AGREEMENT_DERIVATIONS.md)
