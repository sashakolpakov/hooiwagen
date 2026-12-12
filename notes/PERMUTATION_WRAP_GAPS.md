# Exact native cuts from gaps in sorted permutation scores

Let \(P=\ker(\sigma:\mathbb Z^n\to\mathbb F_p)\), where \(\sigma(f)=f(\omega)\) at the original split prime \(p\). A physical chart prescribes an integer multiset of digit types on each of several groups of sites. Within a group these types can be permuted freely. A fixed sign at each site converts its normalized type \(z_i\) to its physical digit. Additional physical guards are checked on the final candidates.

The purpose is to avoid a literal original-residue table. A supporting integer inequality, even at a positive slack, gives an exact short list or equations on whole groups of physical sites. The arithmetic of the input can choose the inequality and its unwrapped coefficient order. [Width obstruction for separate half-grade pruning](ROUNDING_BUCKET_WIDTH.md)

## Get a preserving inequality with a known endpoint

For each \(t\ne0\bmod p\), use a raw score

\[
 E_t(z)=\sum_i a_i z_i,\qquad a_i\equiv t\epsilon_i\omega^i\bmod p ,
\]

where \(\epsilon_i=\pm1\) is the fixed physical sign of the site. The named original target \(\sigma(f)=s\) permits exactly the raw values congruent to \(ts\). For every group start with its sorted signed residue weights in \([0,p-1]\). Cut the order at any attained gap and add \(p\) to all the weights below the cut. The lifted weights still implement the original prime. This gives every circular order on that group from one multiplier, without sweeping \(p\) offset values. Groups can choose different cuts. There are at most \(\prod_j(1+|I_j|)\) choices for a gauge on groups \(I_j\). The weights lie in \([0,2p)\), and the attainable raw range has length \(O(pB)\) when the physical word has squared energy at most \(B\). Thus there are \(O(1+B)\) possible wraps per gauge and no scan through the prime.

At fixed wrap values, any real linear combination of the raw rows is an equality. Ordinary inequalities can be added with nonnegative coefficients. In a chart for first-shell \(f\), a written native \(g\) distinct from \(f\) gives \(2\langle g,f\rangle\le q(g)\), since \(f-g\) is nonzero native. At a trial grade \(B\) with certified lower bound \(\mu_0\), replace the right side by \(q(g)+B-\mu_0\). Handle the exceptional word \(f=g\) directly. For a named anchor and a sought \(f=u-y\), this is an affine inequality in the companion \(y\). These are exact original-metric tests. [Affine move tests on a whole anchor family](WHOLE_ANCHOR_QUOTIENT_TRANSFER.md)

Use a resulting upper inequality \(c\cdot z\le b\) with rational coefficients and sort its weights ascendingly within each group. Write \(z_i^*\) for the descending order of that group's given types. This is the minimum assignment by the rearrangement inequality; let \(M=c\cdot z^*\) and \(D=b-M\). If \(D<0\), the whole profile and wrap arm is empty. Otherwise, in the group's sorted order put

\[
                 D_j=\sum_{i\le j}(z_i^*-z_i).
\]

These are nonnegative integers. The total deficit is zero at the last site of the group. Summation by parts gives the exact identity

\[
            c\cdot z-M
               =\sum_{\rm groups}\sum_j(c_{j+1}-c_j)D_j\le D.
\]

Every individual site gap greater than \(D\) forces \(D_j=0\). The prefix must contain the \(j\) largest types, with their exact multiplicities. This follows because a prefix with a smaller type and a larger omitted type would have strictly smaller sum. Thus a positive-slack inequality can still split a group into blocks of prescribed multisets. Price the remaining block permutations by their explicitly computed multinomial product when it fits the budget. The formula also gives a literal affine cut on the physical digits by fixing their signed prefix sum. With one-hot type variables the same cut fixes every type count in the prefix. Intersect these forms from unrelated orders by linear algebra. At a remaining one-hot affine dimension \(d\), choose \(d\) free physical bits, try their \(2^d\) values, reconstruct the rest, and check the exact assignments and all original constraints.

## A short list without counting all blocks

Sort the adjacent nonnegative weight gaps over all groups together. If the sum of the smallest \(k+1\) is strictly larger than \(D\), at most \(k\) prefix deficits can be positive. A changed site lies next to such a deficit, because when its entering and leaving deficits are both zero its digit agrees with the endpoint. Every word admitted by the inequality therefore differs from \(z^*\) at at most \(2k\) sites. Enumerate the sites and permute their old values within each original group, keeping all the others fixed. This costs at most \(\sum_{j\le2k}\binom nj j!\) tests, independently of the numerical raw weights and the size of the full profile. It can also be combined with any individual gap cuts before making the list. Ties count as zero gaps in the displayed test. For a single nonzero native gauge before taking combinations, signed root weights at distinct physical sites never tie modulo \(p\), since the powers \(\epsilon_i\omega^i\) are distinct for \(0\le i<n\).

The useful raw targets of one gauge can be generated directly. If \(T\) is the sum of the smallest \(k+1\) gaps, only test raw wraps with \(0\le D<T\) from either endpoint. List the corresponding arithmetic progression entries in those two intervals. A wide residue spread in the rest of the profile costs no terminal table. If the goal requires the entire profile, the remaining arms still need to be priced. A verified word in any short arm is an exact original witness.

## Acquiring combined directions

Write \(r\) for the number of raw equalities and ordinary inequalities in one bank. On fixing the wrap tuple, both \(c\) and \(b\) are linear in \(r\) coefficients, with nonnegative coefficients required for inequalities. For each pair of sites in a group compare their two weights. Also compare every two possible oriented differences of weights. The \(O(n^4)\) resulting homogeneous rational hyperplanes have \((1+n)^{O(r)}\) cells. Between these hyperplanes, the data needed for every endpoint minimum, prefix, and gap order are fixed. Enumerate the cells and their boundaries by rational hyperplane arrangement, or use the closures of the full-dimensional cells and a compatible weight order when ties occur. On a fixed cell, \(M\), all gaps, and the sum of any prescribed first \(k+1\) gaps are linear functions of the coefficients. Test the strict inequalities for emptiness, a forced prefix, or a short list by rational linear programming. Homogeneity permits replacing a strict positive linear margin by a margin of at least one on the respective cone. True equality directions remain available by taking signed coefficients on the exact raw equations.

This finds every cut of the stated form from all affordable wrap and lifted-row choices in the bank, including a combined direction that was not written. It does not require a witness with which to choose an exposed face. If the total number of fixed groups, group type values and bank rows is polylogarithmic, the cut and wrap enumeration are quasipolynomial in the native polynomial-cap setting. The type alphabet or actual type-count catalogue is charged separately. One can guess a total of \(h\) distinct permitted values at cost polynomial in the alphabet size to degree \(h\) and try their integral counts up to the physical cap. Each recovered candidate is tested at the original prime and original energy. Dense inputs need not provide any close wrap or small remaining rank from the selected banks.

## Apply it before naming an anchor

For a midpoint guide \(g\), group the **difference digits** by \(|g_i|\) and use the sign of \(g_i\) for normalization, with sign one at zero. In a fixed profile the presence of an adjacent-rounded pair through the two original half caps is invariant under these normalized group permutations. Given one normalized list of types, a permutation acts on its choices for both halves in the same way, preserving the two costs and the allowed rounding digits. Thus test an arbitrary representative by a two-energy dynamic program and discard the entire non-admissible profile without any prime counter. At a genuine difference \(f\) read one valid physical anchor and companion by the same dynamic program. To get a signed bucket contribution instead, put the original signed markers on that transfer and sum over all admissible allocations of \(f\). If different processed wrap cells name the same \(f\), use its contribution once. A complete collection of priced arms yields the exact desired bucket, while even one positive arm suffices for a witness. [Original signed allocation counts](FOLDED_MIDPOINT_MARKERS.md)

## Exact native checks

Use \(n=16,p=4166689,\omega=3129791\), the exact-Gram LLL incumbent \(15\), trial grade \(14\), and caps \(7,7\). The fixture is the fourth lexicographic input guide orbit from the original rounding-width replay. Test all eligible type profiles of the written chart, all circular group cut tuples, and the multipliers

\[
                t=\lfloor p/2\rfloor\,(\omega^i-\omega^j)^{-1}\bmod p
\]

on the prescribed input pair menu. These choices depend on the original prime and root and need no price of a native bucket. At each shape restrict the wrap search to positive slack below the sum of the three smallest gaps. The replay uses a bounded-list cutoff and seeks a verified native witness. It leaves other arms unresolved.

In the named-anchor control the anchor is the canonical signed rotation of the lower endpoint of \(Jg\), obtained directly from the guide. The original 59,400-companion type profile admits a positive-slack arm of at most 16 candidates. In the separate run that keeps the whole guide and names no anchor, an admissible profile of 88,200 physical differences reduces to at most six candidates at slack 246,458. Only two blocks retain any choice, on positions \(\{7,8,13\}\) and \(\{9,10\}\). The sum of the three smallest gaps bounds the number of positive prefix deficits by two, so every one of those candidates is within four changed physical sites of its rearrangement endpoint. The original prime and half-cost checks recover a genuine vector of squared length 14. Independent original-ball enumeration certifies the unrestricted minimum and 32 physical minima.

The named-anchor run prices 37 admissible profiles, 120 multipliers, 6,600 rotated orders, and 21,096 small-gap raw wraps, with 40,580 distinct prime verifications after deduplication. The full-guide run prices 747 admissible profiles, 43 within-group multipliers, 4,214 rotated orders, and 340,875 small-gap raw wraps, with 440,480 distinct prime verifications. The scan charges unsuccessful phase and profile attempts. Its finite work is larger than selecting the known useful phase in advance. The theoretical saving concerns the size of an acquired short list, independent of the number of ordinary residue keys in its profile. [Exact replay](../code/experiments/permutation_wrap_gap.py)

An entire arithmetic progression of scales can be checked when the signed roots have few wraps after removing their group offsets. [Exact phase sweep](PERMUTATION_PHASE_SWEEP.md)
