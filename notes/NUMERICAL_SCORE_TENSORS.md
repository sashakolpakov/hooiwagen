# Exact conductor joins by the binary digits of the score

For the native input of degree 16 with \(p=65537\) and \(\omega=2\), an exact count certifies minimum squared norm 5, counts 32 minimizers, and returns an integral witness. The largest numerical score rank in that computation is 13. These ranks can also be exponential on the manuscript's dense prime family. The algorithm below identifies where this cost enters and how a target-specific exterior test can reduce it. [Executable replay](../code/experiments/native_score_qtt.py)

## The numerical count matrices

Take centered integer lifts \(w_i\equiv\omega^i\bmod p\), a squared-norm cap \(B\ge1\), and \(R=\lfloor\sqrt B\rfloor\). Shift each digit's score to \(z_i(d)=w_i d+R|w_i|\), put \(O=R\sum |w_i|\), and choose \(2^L>2O\). At each node \(v\) of the even/odd conductor tree let \(F_v(s,e)\) count physical words of exact grade \(e=\sum_{i\in v}d_i^2\le B\) and shifted score \(s=\sum_{i\in v}z_i(d_i)\). Set all other entries to zero. At the root test \(s=O+y\) for integers \(y\equiv r\bmod p\) with \(|y|\le B\max_i |w_i|\), since \(|d|\le d^2\) for integral digits. Centered weights give at most \(B+1\) candidate integers. With other written lifts charge the actual number of candidates.

Over a prime field \(\mathbb F_\ell\) define the rank at bit \(j\) by
\[
r_{v,j}=\operatorname{rank}_{\mathbb F_\ell}
  \big[F_v(u+2^j h,e)\big]_{0\le u<2^j,\,(0\le h<2^{L-j},\,0\le e\le B)}.
\]
The matrix indexes the bits of the numerical sum after counting the physical digits. A tensor train represents the count by
\[
F_v(s,e)=A_{v,0}(s_0)\cdots A_{v,L-1}(s_{L-1})\,U_v(:,e),
\qquad s=\sum_j 2^j s_j .
\]
Its internal dimension at \(j\) can equal \(r_{v,j}\). A leaf starts with one state per \(d\in[-R,R]\), tests the bits of \(z_i(d)\), and sends that state to terminal grade \(d^2\).

## Exact construction and cost

At a binary merge use an addition carry \(c\in\{0,1\}\). The block from \(c\) to \(c'\) of the core at output bit \(b\) is
\[
\sum_{u+v+c=b+2c'} A_{\mathrm L,j}(u)\otimes A_{\mathrm R,j}(v),
\qquad u,v\in\{0,1\}.
\]
The initial and final carries are zero by the width bound. Multiply the two terminal grade polynomials modulo \(Y^{B+1}\). The raw bond at boundary \(j\) is at most \(2r_{\mathrm L,j}r_{\mathrm R,j}\).

Sweep forwards, vertically stacking each pair of bit matrices, factoring through a row basis and absorbing that basis into the next core. The prefix evaluation map at every boundary then has full column rank. Sweep backwards from the terminal matrix, factoring the horizontal concatenations through column bases. If \(P,S\) are the prefix and suffix evaluation matrices at the current boundary, \(P\) is injective, so \(\operatorname{rank}(PS)=\operatorname{rank}(S)\). Backward factoring retains precisely this dimension and preserves injectivity on the retained columns. The two sweeps therefore give the actual unfolding ranks without tabulating the matrices.

Let \(D\) be the largest compressed rank over nodes and the chosen CRT primes and \(H=\max(2R+1,2D^2,B+1)\). Ordinary elimination and grade convolution take \(O(nLH^3)\) field operations per prime. Keeping all compressed nodes costs \(O(nLH^2)\) field elements. Each root score evaluation costs \(O(LD^2+(B+1)D)\). A raw-rank cap may be doubled until construction succeeds. With a fixed resource cap, a stopped pass leaves its characteristic unresolved.

Use a CRT product larger than an upper bound \(M\) for the number of affordable physical words. The bound \((2R+1)^n\) suffices, and a one-variable energy convolution gives a sharper bound. Sum each grade over its allowed raw targets modulo each completed prime and reconstruct in \([0,M]\). A deterministic sieve supplies a panel with cardinality and prime bit lengths polynomial in \(\log(2M)\). A capped implementation may use a subset only if its completed product still exceeds \(M\). These bounds give quasipolynomial bit cost when \(B\) is polynomial in the input size, the row and bit width have polynomial descriptions and \(D\) is quasipolynomial. The replay uses small primes and bounds each modular inner product to keep signed 64-bit arithmetic exact.

## Recovering an integral witness

An integer grade count in \([1,M]\) has a nonzero count at some raw target and completed prime. At this target contract the two children with the sum carry and select a grade pair with nonzero count modulo \(\ell\). For that pair, let \(C(t)\) count matches with left score at most \(t\). Implement this extra condition with a three-state comparator. Read from low to high, overwriting the previous comparison when the new digits differ.

Maintain an integer interval \([a,b]\) with \(C(b)-C(a-1)\ne0\bmod\ell\). At midpoint \(m\), retain the left part if \(C(m)-C(a-1)\ne0\bmod\ell\), or the right part otherwise. After at most \(L\) steps both child scores are fixed and the product of their counts is nonzero. Recurse and verify the original word's energy and congruence. This uses \(O(nL)\) contractions, each costing \(O(LH^3)\) field operations. It works even when some nonempty subintervals have count zero modulo the chosen prime.

## Pricing a whole frontier

Suppose disjoint priced subtrees partition the coordinates, with \(m\) trains. Write \(W=\max_j\prod_a r_{a,j}\) and \(r_{\max}=\max_{a,j}r_{a,j}\). For a fixed target, at each bit process the axes one at a time, adding their digit to the incoming carry. Keep the \(O(m)\) possible partial sums. At the end of the bit keep those of the required parity and divide by two. Process axes whose ranks stay constant or decrease first. The product of the intermediate bond dimensions is then bounded by the larger of the two endpoint products. Multiply the terminal grade polynomials one axis at a time. Per target this uses
\[
 O\big(Lm^2 W r_{\max}+mW(B+1)^2r_{\max}\big)
\]
field operations and \(O((m+B+1)W)\) workspace beyond the supplied trains. Their construction must be included in a total bound.

If an intermediate conductor node is the union of \(m_u\) complete frontier pieces, its sum across a bit boundary passes an incoming carry in \([0,m_u-1]\). Its grade-aware rank is therefore at most \(m_u\prod_{a\subseteq u}r_{a,j}\) there. In particular every such intervening node costs rank at most \(nW\) when each supplied train has positive ranks. This limits what changing a contraction order alone can gain from a cheap common frontier.

## A native instance with small ranks

At boundary \(j\), put the weights divisible by \(2^j\) in a high group and the remaining weights in \(I\). The shifted high-group scores are multiples of \(2^j\). The low group's score is in \([0,2R\sum_{i\in I}|w_i|]\). For each fixed low-group grade and carry, its count as a function of the low bits multiplies a function of the high bits and total grade. Consequently
\[
 r_{v,j}\le (B+1)\left(1+\left\lfloor
            2R\sum_{i\in I}|w_i|/2^j\right\rfloor\right).
\]
For \(w_i=2^i\) the low-weight sum is less than \(2^j\) on every subtree.

On \(n=16,p=65537,\omega=2,B=5\), the implementation used 18 score bits and the characteristics \(101,103,107,109\). Their product exceeds the full domain of 174,881 words. The exact native counts at grades zero through five were \(1,0,0,0,0,32\). It returned \(-1-2X^{15}\), with raw evaluation \(-65537\). At raw target zero, clipping the even child's grade-four table by the complementary grade-one extrema and stride leaves 576 attained keys. Its zero extension has at least 1,152 nonzero backward differences at each order one through eight. All numerical ranks in the full run were at most 13. The replay also compares every score and grade on 25 small inputs to exhaustive enumeration, exercises joint frontiers of 2, 3 and 67 axes, and verifies reconstructed integral words. [Replay and safeguards](../code/experiments/native_score_qtt.py)

## An exponential rank in the hard interval

Take dyadic \(n\) tending to infinity and split primes \(p\in[2^{n/4},2^{n/4+1})\). In the unconditioned odd child, let \(e=\lfloor n/1024\rfloor\), \(j=\lfloor n/8\rfloor\). The number \(N_e\) of grade-\(e\) words is at least \(2^e\) by varying signs on \(e\) fixed sites. Since \(\sum_{d\in\mathbb Z}64^{-d^2}\le65/63\),
\[
 N_e\le 64^e(65/63)^{n/2}<2^{n/32}.
\]
Two distinct words differ by a nonconstant odd polynomial \(f\) of degree less than \(n\), with coefficient \(\ell_1\) norm at most \(2e\). Equality of low bits gives raw difference \(d'=2^jk\), \(|k|\le ep/2^j\). Equality of high quotients gives \(|d'|<2^j\). The score offset cancels in each difference. Across the whole prime interval these alternatives give at most \(2^{n/8+o(n)}\) candidate integers \(d'\) per pair. Any collision at any primitive root implies
\[
 p\ \bigm|\ N_{\mathbb Q(\zeta_{2n})/\mathbb Q}\big(f(\zeta_{2n})-d'\big).
\]
This norm is nonzero because \(X^n+1\) is irreducible and \(f\) is nonconstant. Its bit length is \(O(n^2)\) by the archimedean bound \(|d'|+2e\), giving at most \(O(n)\) divisors in the prime interval. Union over all ordered pairs and all candidate differences excludes at most \(2^{3n/16+o(n)}\) primes. The test interval contains \(2^{n/4-o(n)}\) split primes. [Prime count and primal minimum estimates](RAMIFIED_BLOCK_TRANSFER.md#the-remaining-large-quotient)

For each remaining prime and each primitive root, all \(N_e\) entries have distinct low labels and distinct high labels at the fixed grade. The unfolding contains a permuted identity of order \(N_e\) over every characteristic. Any cap \(B\ge e\) retains this submatrix. This rules out uniform quasipolynomial cost through these unconditioned centered-score tensors in this bit order.

## Target-dependent exterior restrictions

An extension takes a Boolean numerical train \(M_v(s,e)\) at each node that accepts every local score and grade used by a genuine complete word at the given target. Multiply each convolution by its mask before final recompression, with bitwise Kronecker products and entrywise multiplication at the common terminal grade. The raw bonds grow by at most the corresponding mask ranks. Induction preserves all target words and all counted root paths have physical witnesses. At a selected admissible node its restricted children can be used for witness recovery by the preceding procedure.

For a fixed total grade and interior grade, subtracting the exterior score extrema from the target yields an interval mask with a constant number of comparison states. Taking a direct sum over interior grades costs \(O(B+1)\) in rank. If preservation is guaranteed only at one total grade, repeat the target computation for every grade being certified. The existing fixture uses unconditioned trains. The outstanding selection problem is to acquire masks at quasipolynomial cost that preserve a true minimum, certify the smaller grades and bound all intermediate ranks.
