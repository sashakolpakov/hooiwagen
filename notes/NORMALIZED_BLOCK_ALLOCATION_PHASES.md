# One unit of initial weight per represented physical word

In the balanced coefficient tower, many pairs \(u+v=f\) represent the same word. The local Hadamard windows can be chosen while keeping an **exactly computable allocation multiplicity for each unknown parent**. Consequently a physical-prefix transfer can prepare the represented parents with uniform weight, and a half-word Fourier mark has a specified normalization. The correction below uses no catalog of complete words.

### Choose grades deterministically as the blocks close

Fix a partition, a cap \(B\), and nonzero \(f\) with \(q(f)\le B\). Designate the first block of maximum energy as pivot. In the transfer, try its index and its integer energy in \([1,B]\), test both as the blocks are read, and process it last. Earlier-index blocks must have strictly smaller energy. This uses one branch per actual word. The half-word bounds are \(C=\lceil B/2\rceil\).

For each nonpivot block in a fixed order, compute its total energy \(b_j\) from its local physical digits. Among whole-site subsets choose an energy \(e_j\) of largest multiplicity, with a fixed tie rule. Complementation has the same multiplicity at \(b_j-e_j\). Give the left child one of these two energies, choosing the orientation that minimizes the absolute cumulative left-minus-right imbalance, again breaking ties deterministically. Starting from imbalance zero gives

\[
      |\Delta_{j+1}|=\bigl||\Delta_j|-|2e_j-b_j|\bigr|
              \le \max(|\Delta_j|,b_j)\le b_{\rm pivot}.
\]

At the pivot both unused capacities are nonnegative: before it the larger child has energy at most \((q(f)-b_{\rm pivot}+|\Delta|)/2\le q(f)/2\). The two unused capacities sum to at least the pivot energy. To obtain a canonical split, put whole pivot digits on the left in a fixed order until the next would exceed its capacity. Put all subsequent digits on the right. At the crossing digit the two remaining capacities are nonnegative and sum to at least its square. The integer square-capacity inequality gives a same-sign split. Choose a fixed one. If the entire pivot fits on the left, use that assignment. Thus at most one site is shared in the whole word.

The nonpivot block family has at least \(2^{s_j}/(b_j+1)\) left occupation vectors at its chosen energy. The local hashing proof therefore applies directly to these canonical grade families. Use no hash restriction on the guessed pivot. On a favorable partition of the support the loss of one block is \(O(\log^2 n)\) bits. For polynomial energy and \(s\gg\log^2 n\), the net allocation saving remains \(s-o(s)\). Choosing the pivot consumes at most \(mB\) branches, and the deterministic or randomized map acquisition uses no physical minimum. [Simultaneous local hash coverage](BALANCED_ALLOCATION_HADAMARD_WINDOWS.md)

### Correct the multiplicity at block closure

Let the written local filters be fixed before this pricing pass. For a nonpivot physical block \(f_j\) and incoming imbalance, compute the number \(D_j\) of distinct whole-site assignments that obey its chosen energy and local filter. Include each mask once in an OR of filters. When \(D_j=0\), discard the transition. Give each of its eligible assignments weight \(1/D_j\). The next imbalance, both child energies and the pivot decision depend only on the physical blocks, independently of the choice among these \(D_j\) assignments. Consequently

\[
 D(f)=\prod_{j\ne{\rm pivot}} D_j,
 \qquad
 \sum_{u+v=f\ {\rm admitted}}\ \prod_{j\ne{\rm pivot}}D_j^{-1}=1
 \quad\text{whenever }D(f)>0.                                  \tag{1}
\]

A support cap \(L_*=O(\log^2 n)\) per block is compatible with the favorable colorings. Enumerating its possible signed parent blocks and their subset masks costs \((2+n(B+1))^{O(L_*+1)}\), even when its ambient set of sites is large. This remains true with a physical prefix fixed. Original additive control states, the cumulative energy, the imbalance and the first-maximum checks are included in the transfer. Other constraints on the parent retain their own costs. Exact rational arithmetic is affordable: the local denominator is at most \(2^{L_*}\), and a product of at most \(m\) local weights has a common denominator dividing \(\operatorname{lcm}(1,\ldots,2^{L_*})^m\), of quasipolynomial bit length. Equivalently compile each whole local block as a transition with its rational weight.

For a restriction solely on \(f\), each represented word still contributes exactly one, giving physical prefix counts, unranking and uniform preparation to any requested rotation precision whenever the restricted transfer is priced. On multiple colorings this assertion applies to each member. Summing colorings may count a parent more than once. One may also start with a priced nonnegative parent weight which is then preserved in (1). The factor-of-two savings when choosing the bins are taken on the **pre-renormalization** allocation or cycle weights. Normalization afterward prices the actual distinct parents. Each occupied bin could contain the same parents.

### What Hadamard orthogonality gives on the surviving initial state

In the native coefficient model let \(\sigma\) be the original prime row, \(\chi_t(s)=\exp(2\pi i ts/p)\). For a represented \(f\), put

\[
 \Phi_t(f)=\mathbb E[\chi_t(\sigma u)\mid f],
\]

using the uniform choices in (1). For each fixed \(f\) this is the pivot's phase times a product of local conditional phase means. Each numerator is computed from the eligible assignments at the block and divided by its \(D_j\). In quantum terms, preparing those uniform assignments controlled by the physical word, applying the character, and unpreparing gives \(\Phi_t(f)\) in the zero-work component. Thus different marked copies on the same word have genuinely normalized conditional means. If a new restriction on a *half-word* residue is subsequently imposed, (1) weights the fraction of admitted splits satisfying it. It does not count the parent once merely because that fraction is positive.

Take two independent admitted splits of the same \(f\). Character orthogonality gives the exact identity

\[
  \frac1p\sum_t |\Phi_t(f)|^2-\frac1{D(f)}
      =\Pr[\sigma u=\sigma u',\ u\ne u'\mid f].                 \tag{2}
\]

Every difference counted on the right is native. The pivot split is identical. Elsewhere a digit of each left word is either zero or the corresponding whole digit of \(f\). Hence \(0<q(u-u')\le q(f)-b_{\rm pivot}\). A positive excess gives a strictly shorter native difference, sampled at exactly that probability when the parent and its two splits can be drawn. If \(B\) equals the native minimum, (2) is zero for every represented nonzero word, including foreign parents. In particular the distinct half-syndrome count for this one parent is exactly \(D(f)\), without ever listing those syndromes.

### A shorter-word test before selecting a parent

Fix any nonzero multiplier \(a\bmod p\). In each nonpivot block compute its eligible half-word residues in this gauge while its local records are available. Put them on a shortest cyclic arc of integer width \(w_j\), measured in unit residue steps, with a fixed tie convention. Lift to this arc and compute the variance \(V_j\) under the local uniform assignment law, counting all assignments including aliases. The pivot phase is fixed. Write \(W=\sum_j w_j\), \(V=\sum_j V_j\). The number of possible complete half-syndromes is at most \(\min(p,1+W)\) by adding the lifted intervals. Variance adds at fixed \(f\) by conditional independence. If \(V>0\), an interval of length \(4\sqrt V\) around the mean of the lifted sum has probability at least \(3/4\). It contains at most \(1+4\sqrt V\) integers. Cauchy–Schwarz bounds the collision probability from below by \(9/[16(1+4\sqrt V)]\). Modular reduction can only increase collisions. For \(V=0\) the lifted sum is constant.

Thus for any priced normalized law on represented nonzero parents the probability that two independent allocations give a strictly shorter native difference is at least

\[
 \left[\max\!\left(\frac1p,\frac{9}{16(1+4\sqrt{\mathbb EV})}\right)
                  -\mathbb E(1/D(f))\right]_+ .                  \tag{3}
\]

The function \(v\mapsto(1+4\sqrt v)^{-1}\) is convex, as a convex decreasing function composed with a concave function. This gives (3) from (2). The two quantities in (3) can be computed **before** drawing a parent: \(V\) adds one locally computed scalar mark, and \(1/D(f)\) multiplies one more reciprocal factor per block. The bound concerns the actual input-defined gauge and windows. It may be zero.

There is also an exact deterministic exit when a small width cap \(K\) is available. In the physical parent transfer keep cumulative \(W\le K\), retaining the largest partial product of the \(D_j\) per original state and cumulative width, with one backpointer. Both the future admissibility and all future multipliers must depend only on the retained state. The canonical grades, support guards, total energy, pivot and imbalance satisfy that requirement. If any represented parent has \(D(f)>1+W(f)\) at this width, the transfer finds one. At that named parent, subtract each local arc's start and add the local integer offsets, keeping two distinct assignment histories per partial sum if available. There are at most \(K+1\) sums per layer. More complete histories than final sums force two with equal total. Their half-syndromes agree, so (2) supplies the shorter native word. This bypasses an exponentially large product of local choices. Other constraints requiring a wider parent graph retain their actual price.

Across different parents, a cycle may still see correlations that (2) does not measure. The canonical weighting makes those correlations well defined and separates them from the diagonal term. A bound on the work needed to find an informative cross-parent window, or on the exact prime test after all the block cuts, is still required for a general cycle-search bound.
