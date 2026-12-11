# Exact cyclic residue minima from two-site relations and mixed radices

Let \(q>1\) be odd, let all \(u_i\) be units modulo \(q\), and put \(\Lambda=q\mathbb Z^N+\mathbb Z u\). For a nonzero label \(k\bmod q\), its least grade is \(E(k)=\sum_i[k u_i]_q^2\), using centered integers. The least of these grades is \(\mu\). Ordinary SVP on \(\Lambda\) also compares the zero-label minimum \(q^2\). A cyclic marked numerator has \(N=rn\) and taps \(u_{j,i}=a_jt^i\), with dyadic \(n\ge2\) and \(t^n=-1\bmod q\). The arguments below use the entire common label. [Cyclic compiler and original-word recovery](SAME_RANK_CYCLIC_CUBE.md)

## A graph of physical coordinate ratios

The earlier two-site forest solver acquires pair relations, deletes edges, uses a common rotation to bound the number of deletions and solves the resulting sections by parity-class CVP. Here thresholds allow the deletion of a vertex together with all its incident edges, and the original cap decides which deletion masks to visit. [Earlier modular forest search](CYCLIC_PIVOT_PREFIX_SEARCH.md#optimizing-whole-words-on-a-forest-of-modular-relations)

Choose positive rational thresholds \(h_i\). Each selected edge \(ij\) carries two nonzero integers \(b,c\) satisfying
\[
 b u_i=c u_j\pmod q,\qquad |b|h_i+|c|h_j<q.
\]
Written edges are tested directly. An input-only choice tests a Gauss shortest vector of the rank-two congruence lattice for every pair, retaining it when it passes. One can also optimize the threshold test exactly: minimize \(h_i|b|+h_j|c|\) over both nonzero coordinates by fixed-dimensional integer linear programming in the four orthants, using the congruence-lattice basis. This costs polynomial bit time for every pair and tests every eligible support at the supplied thresholds. Thresholds themselves can be supplied or chosen explicitly, as in the applications below.

At integer cap \(U\), enumerate subsets \(S\) with \(\sum_{i\in S}(\lfloor h_i\rfloor+1)^2\le U\). For any centered word through the cap its actual set \(S=\{i:|x_i|>h_i\}\) occurs. Every edge outside this set satisfies \(b x_i=c x_j\) over the integers: the difference is a multiple of \(q\) with magnitude less than \(q\). Impose all these homogeneous equalities in the original lattice by HNF. Each connected component of the graph after deleting \(S\) has at most one rational coordinate parameter, even with inconsistent ratios around some cycles. Thus the resulting section \(L_S\) has rank at most
\[
 d_S=|S|+\#\{\text{connected components of }G-S\}.
\]
It contains the protected word. The section may also contain words with different threshold patterns, all of which belong to the original lattice.

Compute the exact shortest word of \(L_S\setminus q\mathbb Z^N\) by choosing a shortest representative of each coset of \(2L_S\) in \(L_S\) and checking the label. A minimizing outside word \(x\) has only \(\pm x\) as possible shortest representatives in its own coset. Indeed, if \(y\ne\pm x\) in this coset has length at most that of \(x\), both \((x\pm y)/2\) belong to \(L_S\) and are strictly shorter. Their sum is \(x\), so at least one is outside. This proof also handles composite \(q\) and every tied physical direction. Each representative costs one exact CVP in the actual Euclidean metric. Reprice a winning label by centering its coordinates. [Deterministic single-exponential Euclidean CVP](https://doi.org/10.1137/100811970)

The cost through \(U\) is \(\sum_S 2^{O(d_S)}\operatorname{poly}(N,\beta,\log(2+U))\), including failed masks and bit operations. Positive summands allow a direct budgeted subset traversal with polynomial overhead per emitted subset. If desired this can be priced at the unknown \(\mu\): for a fixed graph and thresholds the sum of explicit upper work budgets is nondecreasing in the cap. Use the monotone predicate “a label through the cap exists or the structural budget overflows,” bisect below the score of label one, and double the budget whenever its first positive cap overflows. Once the budget covers the true first cap, that cap gives a verified winner. [Budgeted search on monotone cap predicates](CYCLIC_PIVOT_PREFIX_SEARCH.md)

This criterion can fail for every choice of thresholds. For infinitely growing dyadic degrees use a prime \(p\asymp2^{n^2}\) and a unary orbit for which every nonzero two-site modular relation has coefficient height greater than \(H=\lfloor (2^{n^2})^{1/9}\rfloor\). These primes and the bound \(\mu\ge p^{2-2/n}\) follow from the cited small-projection theorem with \(S_0=2\). For any accepted edge at least one endpoint satisfies \(h_i<p/H\). Hence \(S=\{i:h_i<p/H\}\) meets every edge and is itself admitted by the norm budget, since \(n(p/H+1)^2<\mu\) for large \(n\). Its section has full rank \(n\). This concerns the enumeration that admits masks by their scalar cost bound. Additional tests on actual simultaneous residues could remove masks. [Simultaneous sparse-relation and minimum bounds](PRIME_PIVOT_PREFIX_DENSITY.md#a-prime-good-for-all-small-projections)

## A full mixed-radix modulus

The one-site case has minimum one at the labels giving a coordinate of magnitude one. Assume \(N\ge2\) and order all sites on a signed cycle with positive integer multipliers \(m_l\ge2\), \(0\le l<N\), and impose \(x_{l+1}=m_l x_l\bmod q\), with \(x_N=-x_0\). Suppose \(q=1+\prod_l m_l\). The multipliers are units, and a chosen unit tap fixes the label. On marked input the multipliers may repeat with period \(r\), with \(t=\prod_{l<r}m_l\). The order and multipliers are testable directly from modular divisions of the written taps, incorporating the seam sign. Write \(R x=(m_lx_l-x_{l+1})_l\). It is invertible over \(\mathbb Q\) and \(|\det R|=q\).

**Every minimum is one of the \(2N\) vectors \(\pm q R^{-1}e_l\).** Compute the columns, compare their exact squared lengths and return the least, including all minimizing columns when requested. Each column is integral and has a coordinate of magnitude one by the cyclic recurrence, so has nonzero label. This gives a deterministic polynomial-bit algorithm, including when the individual radices and \(q\) are binary-large.

A hidden permutation and independent coordinate signs can also be recognized. Fix any anchor \(u_j\); sort the magnitudes \(y_i=|[u_j^{-1}u_i]_q|\) in increasing order. In a full mixed-radix cycle these are exactly the successive prefix products from the anchor, beginning with one. Each product prior to the last edge is at most \((q-1)/2\), so sign and centering preserve its magnitude. Conversely, test that the first magnitude is one, every successive ratio is an integer at least two, and the quotient of \(q-1\) by the final magnitude is an integer at least two. Sorting and flipping the signs now give the full signed cycle: its closing multiplier sends the last magnitude to \(q-1=-1\bmod q\). This is a polynomial-bit recognition test on the unordered signed input. All winning labels are among \(\pm u_i^{-1}\bmod q\), because a single-carry column has a coordinate of magnitude one. Evaluate that list on the original taps.

To see the single-carry formula, move the signed seam to an edge with largest radix \(M\) by a signed cyclic relabeling. The lift starting at \(x_0=1\) has positive coordinates equal to the successive prefix products. Its last coordinate is \((q-1)/M\), and going backwards shrinks by at least two. This gives an attained cap \(U<4q^2/(3M^2)\). Each row of \(R\) has squared norm at most \(M^2+1\). For distinct rows, the absolute inner product is at most \(M\), including the two-site cycle where it is \(|m_0-m_1|\). Hence every two-row submatrix has squared operator norm at most \(M^2+M+1\). Two nonzero carries in \(R x/q\) would require \(\|x\|^2\ge2q^2/(M^2+M+1)\), above \(U\) when \(M\ge3\). The single nonzero carry must be \(\pm1\) by the one-row bound. Invertibility excludes zero carries.

For \(M=2\) all radices equal two, and \(U=(4^N-1)/3<q^2/3\). The bound \(\|R\|\le3\) gives \(\|Rx/q\|^2<3\). Two disjoint carries cost at least \(2q^2/5>U\). Any remaining possibility with multiple carries has exactly two adjacent ones, each \(\pm1\), including \(N=2\). A single-carry column, up to a signed cyclic shift or reversed coordinate order, is \(v=(2^{N-1},\ldots,1)\). The absolute inner product with its adjacent signed shift is \(\left|2(4^{N-1}-1)/3-2^{N-1}\right|<U/2\). Every sum or difference of two adjacent columns therefore has grade greater than \(U\). This also establishes the claim in the constant binary case. [Scalar radix precursor](PATH_RADIX_COMPLEMENT.md)

The graph test also has an explicit threshold here. Use the cycle edges and set every \(h_i=q/(M+2)\). The cap above gives fewer than \((4/3)(1+2/M)^2\le16/3\) exceptional vertices. Removing at most five vertices leaves at most five components, and the empty mask leaves one. Thus the graph method already has polynomial cost on this family.

With modulus only dividing \(1+\prod_l m_l\), a single-carry inverse column has exact denominator \((1+\prod_l m_l)/q\), since one cofactor of its column is a unit integer. Thus the one-carry proof has a genuine full-modulus hypothesis.

## Three different radices with a large complementary index

Let \(n=4^s\), \(s\ge1\), and let \(v\ge4\) be any even integer. Repeat \((2v,v/2,v)\) for \(n\) periods, set \(t=v^3\), and use
\[
 h=v^n+1,\qquad q=(t^n+1)/h=v^{2n}-v^n+1 .
\]
The track starts are \((1,2v,v^2)\). All are units, \(t^n=-1\bmod q\), and \(h\) is the omitted factor of the determinant. Put \(N=3n\). In \(x_{l+1}=m_lx_l-q c_l\), use unit carries on the last edge and on edge \(N-n-1\), with all others zero. Iteration and \(x_N=-x_0\) give
\[
 (t^n+1)x_0=q(1+v^n),
\]
because the last \(n\) radices have product \(v^n\) when \(n\equiv1\bmod3\). Thus \(x_0=1\), and the entire lift is integral. It supplies a nonzero-label cap \(U\le2q^2/(v/2-1)^2\), since \(\|R x\|\ge(v/2-1)\|x\|\). One may simply use the directly evaluated smaller cap \(E(1)\).

Every winner satisfies \(R x/q\in\mathbb Z^N\) and
\[
 \|R x/q\|^2\le 2((2v+1)/(v/2-1))^2\le162 .
\]
List all integral carries through this constant squared norm by signed unit sums. For each carry recover the unique rational lift with \(R^{-1}\), test its integrality and nonzero common label, and compare exact original costs. This takes \(N^{O(1)}\operatorname{poly}(\log q)\) bit time throughout the family. The ordered ratios and cap are input-derived. On the same words the crude squared carry budget based on the within-track ratio alone, \((t+1)^2\mu/q^2\), is at least \(v^6/(2v+1)^2\), by \(\|Rx\|\ge q\) for any nonzero-label word. The complementary index \(h\) can grow exponentially even at fixed \(v\). This comparison is specific to those two operator-norm budgets. The signed carry enumeration is the existing integral clearer method applied to the heterogeneous cross-track matrix. [Carry-ball enumeration on the original cyclic numerator](PATH_RADIX_COMPLEMENT.md#testing-the-actual-carry-ball)
