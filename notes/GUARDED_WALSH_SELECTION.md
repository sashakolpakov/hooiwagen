# Acquire a useful parity from a guarded physical chart

Take a written layered physical graph, a local binary digit reading \(b_i(x)\), and a signed integer score \(w(x)\) whose positive leaves give verified original targets. One example is \(w=1-z^2\), with \(z=(a x-y)/M\) integral on the guarded graph. The exact physical energy, raw residue and coarse score are part of the graph in that example. This method finds useful parity masks without a written mask menu. It charges a collision bound that can be measured before the mask search. [Carry and prefix moment prices](GUARDED_CARRY_EXTREMA.md) · [Previous native switch ambiguity](GUARDED_MOMENT_JOINS.md)

## Price a whole subtree of Walsh frequencies

For literal bits \(b(x)\in\mathbb F_2^d\), set
\[
 F(z)=\sum_{b(x)=z}w(x),\qquad
 \widehat F(u)=\sum_x(-1)^{u\cdot b(x)}w(x),\qquad S=\widehat F(0).
\]
The signed masses in the two bins of mask \(u\) are \((S+\widehat F(u))/2\) and \((S-\widehat F(u))/2\). If \(S\le0\), either bin is positive exactly when \(|\widehat F(u)|\ge1-S\). Once a positive bin is found, add its one parity counter to the physical suffix transfer. Retain positive signed prefix mass to recover an actual word.

For a prefix \(v\) of \(k\) mask bits, orthogonality gives the exact squared energy of all its extensions,
\[
\begin{split}
 \mathcal E(v)&=\sum_{u_{>k}}\widehat F(v,u_{>k})^2\\
 &=2^{d-k}\sum_{x,x'}w(x)w(x')
 (-1)^{v\cdot(b_{\le k}(x)+b_{\le k}(x'))}
 {\mathbf 1}_{b_{>k}(x)=b_{>k}(x')}.
\end{split}
\]
The energy is an exact transfer on two synchronized copies of the physical graph. At a prefix site use the fixed sign on the two local digits. At a suffix site require the two local bits to agree. If \(w\) is a fixed-degree polynomial in additive marks, carry the ordinary moments of the two independent mark vectors. For \(w=1-z^2\) a degree-two moment array on each copy suffices. There is no table indexed by masks or by native prime residues.

Prune a mask prefix when \(\mathcal E(v)<\tau^2\). At a full mask the energy is \(\widehat F(u)^2\). This lists every coefficient of magnitude at least \(\tau\), or can stop at the first such coefficient. At any depth the energies of the mask prefixes sum to \(\mathcal E(\varnothing)\). Thus there are at most \(1+2d\lfloor\mathcal E(\varnothing)/\tau^2\rfloor\) price calls, including failed branches. Parseval gives the measured root value \(2^d\sum_z F(z)^2\). With \(\tau=1-S\), a completed negative search certifies that no single parity bin has positive signed mass. It leaves other physical tests available. The cost is quasipolynomial when the doubled graph, moment dictionary and measured ratio fit that budget.

One can first propagate the binary affine hull of the actual local readings on the graph, keeping a representative and a basis of differences at each state. Project to any pivot coordinates of its direction space. This projection is one-to-one on the hull, and every original mask restricts to an affine parity of those pivot bits. It therefore preserves every two-bin split up to interchanging sides. It also reduces the dimension appearing in the energy bound without compiling nonlocal marks into the digit transfer.

## More spectral moments and several joint guard bits

The same identity prices \(\sum_{u_{>k}}\widehat F(v,u_{>k})^{2j}\) on \(2j\) synchronized copies. Replace suffix equality by a zero XOR of the local bits across the copies. Branch pruning uses \(\tau^{2j}\), and the resulting bound uses the measured root power sum rather than the squared energy. Pay the larger graph product. This can reduce mask-search width even when the squared-energy test is too diffuse.

For several jointly pinned parities, a bin with mask space \(U\) and values \(\beta\in U^*\) has signed mass
\[
                    2^{-\dim U}\sum_{u\in U}(-1)^{\beta(u)}\widehat F(u).
\]
Suppose a bin of codimension at most \(k\) has signed mass at least \(\Delta>0\). Acquire all masks of magnitude at least \(\tau<\Delta\). In the unknown \(U\), span just the acquired masks and restrict \(\beta\) to their span \(U'\). The terms lost from the numerator have magnitude in total less than \(2^{\dim U}\tau\). Hence the weaker bin using \(U'\) is still positive. Enumerate all spans of at most \(k\) acquired masks and their sign assignments and verify the actual signed sums. This pays \(2^{O(k)}(1+\lvert\mathcal H_\tau\rvert)^{O(k)}\) trials beyond the acquisition. For integer \(w\) one can take \(\Delta=1\). The positivity search then needs a sparse enough measured spectrum at that absolute scale.

## Recover an affine hole in an actual switch language

Consider a written physical graph over \(r\) switch bits, each assignment having at most one path, with a known map from assignments to physical words. The missing assignments have exact counts on any literal prefix and any one parity. Subtract the graph count, which uses a two-state counter, from the elementary cube count. Find one missing assignment by positive prefix descent. For each basis normal of its current affine hull, ask for a missing point on the opposite side. Any such point increases rank. After no normal succeeds, the acquired hull contains the entire missing set. Its measured cardinality certifies that the missing set is exactly the affine space \(a+U\) when it equals \(2^{\dim U}\). There are \(O(r^2)\) count and prefix queries. At polylogarithmic hole dimension one can enumerate only the missing assignments and verify their original target and energy. This enlarges the tried physical set in a controlled way even when the given chart itself is empty.

The model also supports parity selection without listing a large hole. On the full cube let \(w(b)=\sum_J c_J(-1)^{J\cdot b}\) have known Fourier support, for example the polynomial expansion of a fixed-degree weight in affine switch digits. After removing \(a+U\), the resulting spectrum is
\[
       2^r c_u-2^{\dim U}\!\!\sum_{J:\,u+J\in U^\perp}
                                        c_J(-1)^{(u+J)\cdot a}.
\]
Outside the written support of \(c_u\), the magnitude is constant on each coset of \(U^\perp\). Test all support masks and one outside representative from every coset touched by that support. Finding an outside representative takes at most one more coset index than the support size. This is a complete single-parity test on a certified affine-hole input. Both the support hypothesis and the actual graph counts enter the price.

## Why repeating the same low-information summaries can fail

Extend the earlier even/odd native switch construction. For a query modulus \(M\), allocate more than \(d+b\) core switches whose raw increments vanish modulo \(M\). After any \(b\) literal physical pins, at least \(d+1\) free core switches are still quiet. The residue-bin indicator ignores these switches. Every mixed moment monomial of total degree at most \(d\) in additive readings misses one of them. Its parity-weighted sum therefore vanishes in each individual residue bin, so the two chart summaries agree there.

To make the attained raw hulls agree in each bin as well, reserve \(b+1\) positive and \(b+1\) negative quiet extra switches for this modulus. Extremize using those quiet switches after fixing any other feasible settings. Both extrema are attained in the common part of the two languages. For the difference gcd, turn one free quiet extra switch on in every assignment, preserving the bin and pins. Every score difference changes by at most one copy of that switch's increment, and the increment itself is a difference in the common part by holding a second quiet extra switch on. Thus the actual strides agree too. Allocate separate quiet blocks for each modulus in a written finite bank, using the same-sign prefix-sum collisions of the earlier construction. A bank of joint products needs its own block budget. This statement is a limitation of the specified summaries on input graphs. The Walsh and hole tests inspect information beyond those summaries.

## Native replays

The two grades and guard parameters were selected experimentally. The replay obtains the raw carry, mask and integral lift from the corresponding input, without a given winning carry. It scans the Cauchy-bounded integer carries in increasing absolute value. The independent complete physical audits run after selection. [Exact Walsh replay](../code/experiments/guarded_walsh_selection.py)

| \(p\) | Energy | Root signed mass | Acquired sign sites | Positive bin mass | Prefix-energy tests | Pair updates |
|---:|---:|---:|---|---:|---:|---:|
| 113 | 5 | \(-88\) | \(1,6\) | 3 | 37 | 133,772 |
| 881 | 7 | \(-1199\) | \(1,3,7\) | 2 | 108 | 87,562 |

All single-digit literal bins are nonpositive in both charts. On the \(p=881\) chart there is also no positive parity with fewer than three sign sites. The recovered words have their original raw carries exactly equal to the targets and are shortest at their respective primes.

At \(p=113\) carry zero is the successful first trial. At \(p=881\) the carry-zero chart has no positive parity and is exhausted in 103 mask-prefix prices and 53,458 pair updates. The next carry, \(-1\), succeeds. Thus this run pays 211 mask-prefix prices and 141,020 pair updates across both carries. Failure of the parity test on carry zero certifies the measured dictionary, rather than excluding all words at that carry.

In the \(p=47809\) odd switch chart with 124 accepted assignments out of 128, the affine-hole learner makes 36 exact count queries. It certifies a two-dimensional missing plane and tries its four assignments, finding one energy-eight native word. The learner receives the written diagnostic DFA, whose omitted plane is a property discovered by the count queries. The physical switch chart itself was constructed from an audited shortest support. [Affine-hole replay](../code/experiments/native_switch_affine_hole.py)

An arbitrary input can leave both a large measured spectral width and a missing set that is no small affine hole. No coverage theorem here forces one of these tests to succeed on the general native family.
