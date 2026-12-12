# A conditional minimum for blocks with exchange symmetry

A full-rank lattice \(L\) is given in integral coordinates on a rational direct sum of blocks, with a positive definite rational Gram matrix \(G\). The blocks may be the projected children of a conductor cut. The operation below computes the minimum and prepares its physical state even when both the conductor quotient and the affordable projected Gram readings are large. Its input certificate is a group of block permutations preserving the actual lattice and its Gram matrix. The [Gram interface bound](GRAM_INTERFACE_PREPARATION.md) gives a different test on the same chart.

## A finite list of differences from the input

Identify equal-dimensional blocks in a written chart using the same integer coordinates. For each transposition \(S_{ij}\) of such blocks, test \(S_{ij}^t G S_{ij}=G\) and \(S_{ij}L=L\). The second test is an integer basis membership test in both directions. The accepted swaps partition the blocks into classes since \((ik)=(ij)(jk)(ij)\). A class \(C\) of size at least two, with block dimension \(m_C\), has the full permutation symmetry. By integer normal form compute the full-rank lattice
\[
 A_C=\{v\in\mathbb Z^{m_C}:(v,-v)_{ij}\in L\}
\]
for one pair in the class, with all other blocks zero. Transpositions identify \(A_C\) for every pair in this class. Each physical word has \(x_i-x_j\in A_C\) since its difference from its transposition belongs to \(L\). In particular, all blocks in the class have the same label in \(\mathbb Z^{m_C}/A_C\).

Set \(Q_C=G_{ii}-G_{ij}\), a positive definite symmetric matrix. Indeed the diagonal and off-diagonal blocks are constant within this class by the Gram test, \(G_{ij}=G_{ji}=G_{ij}^t\), and restriction to a difference direction is \(2Q_C\). All pairings with a third block cancel when taking a difference. Writing \(u=x_i-x_j\) gives the exact physical exchange identity
\[
 q(x+(-v,v)_{ij})-q(x)
   =2q_{Q_C}(v)-2\langle u,v\rangle_{Q_C}
   =\big(q_{Q_C}(u-2v)-q_{Q_C}(u)\big)/2 .
\]
Every such move with \(v\in A_C\) preserves membership in \(L\) and all common labels. Consequently, on a shortest nonzero word, \(u\) minimizes \(q_{Q_C}\) in \(u+2A_C\), unless a strictly improving move yields exactly the zero word. In that exceptional case \(x=(v,-v)_{ij}\), so the only possible minimum comes from a shortest vector of \(A_C\) for \(Q_C\). This argument remains valid when minimizing subject to any subset of the common labels.

Compute the list \(\mathcal D_C\) of all closest representatives in every coset of \(A_C/2A_C\). There are \(2^{m_C}\) cosets and at most \(2^{m_C}\) ties per coset. Two distinct ties with equal coefficient parity in a basis of the translate lattice have an admissible midpoint of strictly smaller squared norm. For instance, exact fixed-dimensional convex integer feasibility, binary search on the integralized energy, and bisection of coordinate boxes at the winning energy enumerate these ties. Coordinate bounds follow from the inverse Gram matrix and any representative's energy. This costs \(2^{\operatorname{poly}(m_C)}\operatorname{poly}(S)\) for input bit size \(S\). Shortest exceptional vectors can also be read from the nonzero parity classes. A shortest vector in \(2A_C\) would be divisible by two in \(A_C\).

In a nonexceptional minimum two different block values in the same class cannot coincide modulo \(2A_C\), because zero is the unique closest representative of the zero coset. Thus there are at most \(2^{m_C}\) distinct values. Choose the lexicographically smallest actual block \(v_C\) as reference and describe the class by unordered multiplicities of offsets in \(\mathcal D_C\) from \(v_C\). The zero offset must occur and every other offset must be lexicographically positive. Sorting the blocks makes the description unique. Overenumerating patterns that fail a pairwise difference condition is harmless if they are pruned by that condition, or if their actual words are tested and duplicate exceptional cases are removed. For a disjoint implementation require every pairwise offset difference to belong to \(\mathcal D_C\). An exceptional two-block word has a nonzero difference in \(2A_C\), so it lies outside these patterns.

## Price all labels before choosing a target

Fix offsets and multiplicities in every class, and put them in sorted order. The original word now has the form \(x=P v+d\), where \(v\) consists of one integral block \(v_C\) per class. Singletons contribute an unrestricted block and have the sole offset zero. Compute the affine inverse image of \(L\) under this map in integer normal form. It may be empty. Pull back the original \(G\) on its affine lattice and minimize there. To exclude the zero physical word, a disjoint split by its first nonzero coordinate and sign suffices. Also price the exceptional two-block words separately and test their original restrictions. These tests give the exact nonzero minimum. A possibly cheaper incumbent can be used throughout.

This procedure gives a symbolic conditional minimum on the product of the common-label quotients. For prescribed \(\tau_C\), add the affine constraints \(v_C\equiv\tau_C\bmod A_C\). To price every label
\(\tau=c+Hz\) from a bounded integer box in one call per pattern, impose those same congruences on \(v,c+Hz\) and optimize over both \(v,z\). More general linear integer constraints on \(v,z\) are allowed if they only restrict the common labels and auxiliary witnesses. The inverse image is an integer affine lattice cut by those inequalities. Normal forms eliminate the congruences. Thus the degree of the convex objective remains two and the integer dimension increases by at most \(\dim z\). The sizes of the label groups and boxes enter only through bit lengths. An upper energy cap gives a finite feasibility test or emptiness on a requested window. At a supplied feasible point its energy also gives the upper bound required to compute a minimum.

For a convex branch with a fixed pattern, the number of **distinct minimizing physical translations** is at most \(2^h\), where \(h\) is the number of integer variables in that affine lattice. Choose one witness per translation. Equal coefficient parity for distinct translations would give an admissible midpoint and strict improvement by positive definiteness on the physical translations. There can be many witnesses for the same translation. Bisection on the physical coordinates alone, with convex integer feasibility at the computed energy, recovers each minimizing translation exactly once. This also works with a fixed incumbent and on the disjoint branches used to exclude zero.

For \(k\) classes, block dimension at most \(m\), and \(N\) blocks, all patterns cost at most
\[
 (N+1)^{O(k2^m)}\,2^{O(km2^m)} .
\]
Multiply this by \(2^{\operatorname{poly}(km+\dim z)}\operatorname{poly}(S)\) for the pricing and ranking. The chart itself must be supplied or acquired from a charged input menu. The result is quasipolynomial for \(k,\dim z=\operatorname{polylog}S\) and \(m=O(\log\log S)\). To prepare the uniform minimum state, weight each successful translation by the product of the class multinomial coefficients and unrank a permutation of each multiset. The physical word determines its sorted offsets, multiplicities, translation and permutation ranks, giving the inverse. Exceptional words can be ordered directly. This constructs the state from the input and the conditional optimizer with no guess of a winning conductor label.

## A split Gaussian prime with two large projected lists

In the original Gaussian ring-rank-two lattice take \(x,y\in\mathbb Z[i]\),
\[
   L=\{(x,y):(x-y)(\omega)=0\bmod p\},\qquad
   q(x,y)=a|x+y|^2+|x-y|^2 .
\]
Here \(p\equiv1\bmod4\) is prime, \(\omega^2=-1\bmod p\), and \(a\) is a positive integer. Multiplication by \(i\) on both blocks makes this a dyadic module, and the displayed Gram form is invariant under that action. Swapping \(x,y\) negates the prime check and preserves \(q\). Both the common-label group and the block conductor quotient have order \(p\). The exchange lattice is \(A=(p,i-\omega)\) because 2 is invertible modulo \(p\). The input incumbent \(x=y=1\) has cost \(4a\). Minimizing over real \(y\) at fixed \(x\) gives \(4a|x|^2/(a+1)\). At \(a=p\), the corresponding projected list contains all integer \(x\) in the disk of squared radius \(p+1\), hence has \(\Theta(p)\) distinct Gram readings since the cross block is \((p-1)I\).

For every common residue \(t\), let \(C_t=(t,0)+A\). For a difference \(d=y-x\) from the input dictionary the conditional cost is
\[
    |d|^2+4a\min_{x\in C_t}|x+d/2|^2 .
\]
Exclude \(x=0\) when \(d=0\), and compare the exceptional opposite blocks at \(t=0\). This formula describes the entire conditional minimum by a fixed list of Gaussian closest-vector problems. When all labels are allowed, minimize over all integral \(x\) in each term. Sorting the two blocks leaves five affine prices on the large input.

For \(p=2^{255}-19,\ a=p,\ \omega=2^{(p-1)/4}\bmod p\), the input-only run took 52 binary Gauss updates, 12 candidate prices on 6 parity-coset lines, 5 normal affine prices and 4 exceptional vectors. The dictionary had 9 differences. Checking the 32 distinct physical candidates gave eight distinct words, with verified rank and inverse rank, all at energy \(2p\). Both their sums and differences are nonzero. The largest coefficients of one returned word have 127 bits. As an independent check, every nonzero difference in \(A\) has squared norm at least \(p\) because \(p\) divides its Gaussian norm. If the sum vanishes, its difference is in \(2A\) and costs at least \(4p\). A vanishing difference costs at least \(4p\) on a nonzero word. When both are nonzero the cost is at least \(2p\). The replay also compares the complete nonzero minimum shell at 30 small parameter choices against direct physical enumeration, and compares 70 separate conditional shells with every original physical word through an independent cap. [Exact replay](../code/experiments/exchange_fiber_state.py)

This positive family tests the original fixed-rank module objective at an exponentially large split prime. For the ordinary coefficient-metric rank-one lattice with check \(\sum x_i\omega^i=0\bmod p\), a literal transposition of two physical digits fixing a third fails the lattice test: preservation would scale the check by some \(\lambda\in\mathbb F_p^*\), the fixed digit forces \(\lambda=1\), and the transposed weights are distinct. Acquiring small exchange classes on another chart, or pricing the remaining native words by another operation, is a separate coverage condition.

## Dense original Gram matrices in growing dyadic degree

The same certificate gives a polynomial family with fixed ring rank two and arbitrarily many sites. Write \(R_n=\mathbb Z[\zeta_{2n}]\) in its basis of \(\ell=n/2\) sites over \(\mathbb Z[i]\), with \(n\) dyadic. Impose \(y_j-x_j\in A\) at each site. This extends the Gaussian split prime to \(R_n\) and has full index \(p^\ell\). Set \(D=\sum_j(y_j-x_j)\). For an integer \(M\ge1\), \(C\) adds the same pair \((MD,MD)\) to every site. It preserves \(D\), so its inverse subtracts that pair and it preserves the entire lattice. Supply the Gram form
\[
 q_M=\sum_j\left(p|x_j+y_j+2MD|^2+|y_j-x_j|^2\right).
\]
The action \(C^{-1}J_0C\) for ordinary signed root rotation \(J_0\) is an integral isometry of the input Gram and has its original cyclotomic type. In the displayed coordinates the Gram couples all sites. At the direct cut into the \(x\) and \(y\) halves, the conductor quotient has order \(p^\ell\). With an input cap \(4p\), take two \(x\) sites \(u,-u\), all other \(x\) sites zero and \(y=-x\) as a real extension. Its cost is \(8|u|^2\). Distinct such \(u\) give distinct cross-Gram readings as the shear terms involve the common sum and cancel on zero-sum differences. Thus even this two-site slice gives \(\Theta(p)\) affordable projected readings for \(\ell\ge2\).

Every whole-site transposition passes the input checks. The exchange algorithm has one class of block dimension four, independent of \(n,p,M\). For a fixed pattern the exact difference metric on the exchange lattice is \(q_{\rm site}=p|x+y|^2+|y-x|^2\). An input-only lower bound for any partial pattern is the sum of the already assigned pairwise squared distances in this metric, divided by \(\ell\). The identity \(\sum_{i<j}\|z_i-z_j\|^2=\ell\sum_i\|z_i-\bar z\|^2\) and the orthogonal exchange/constant decomposition prove it. Each individual squared distance is also at most twice the energy cap.

A replay using the written family parameters computes the full four-dimensional parity dictionary by Gaussian CVPs, prunes patterns by these inequalities and prices the allowed common translations. For a fixed offset pattern, let \(\delta_j\) and \(s_j\) be its site differences and sums, with unknown common difference \(d\in A\). The physical differences are \(d+\delta_j\). After adding the even shear \(2MD\), the common sum variable \(s\) ranges over \(s\equiv d\bmod2\). Within each of the four parities of \(d\) in \(A/2A\), minimize \(\sum_j|d+\delta_j|^2\) by a binary CVP and \(\sum_j|s+s_j|^2\) by coordinate rounding. The actual physical translation is recovered by subtracting \(MD\) in each component.

At \(p=2^{255}-19,\ M=2^{80}+1\), the replay with four and eight sites found 81 dictionary differences. It priced 14 and 10 fixed patterns respectively, with 150 and 110 candidate physical prices in those patterns. Both runs returned energy \(2p\). All 32 and 64 distinct attaining words, respectively, passed physical membership, original energy, multiset rank and inverse-rank checks. Every input site is nonzero in every such word. Independently, \(C\) maps this family to an orthogonal sum of Gaussian pairs, so its shell consists of exactly one occupied site in those transformed coordinates and all \(8\ell\) inverse images in the supplied coordinates. This family demonstrates high glue and large Gram readings at increasing degree. Its prime ideal comes from the Gaussian subfield. [Dense site replay](../code/experiments/exchange_site_state.py)
