# Near one selectable Hadamard bit per occupied site

Let \(f\in\mathbb Z^n\) have squared coefficient energy \(B\) and support size \(s\). It can be a shortest word of any input sublattice. Use the balanced coefficient tower with parent \(f=u+v\), each child of energy at most \(\lceil B/2\rceil\). A change of sign in the second child gives the difference convention. An allocation assigns each whole digit to one child, with at most one site allowed an integer split of the same sign. On a block, write \(z_i=1[u_i\ne0]\). A binary linear map of \(z\) gives a tuple of Walsh parities.

**Window theorem.** For \(B=\mathrm{poly}(n)\) and \(s\gg\log^2 n\), a quasipolynomial input bank offers block windows with total net saving \(s-o(s)\) bits. For a fixed word of this support, at least one partition in the bank preserves a balanced allocation of the word for **every subsequent choice of bins** under the rule below. Neither the word, its support, a shared prime label nor its child grades are used in choosing the bins. For any nonnegative additive population of allocation records whose restricted sums are affordable, choosing bins by their actual prices leaves cost at most \(2^{-s+o(s)}\) times the starting cost on that partition. There is a simpler randomized single-partition version with the same asymptotic saving and high probability for each fixed word. The deterministic bank's acquisition and testing costs are additional. The little-oh is uniform in this regime for fixed polynomial bounds on \(B\).

### A Cartesian family inside the balanced allocations

For any partition into \(m\) blocks let \(s_j\) count the occupied sites in block \(j\). There are at least \(2^s/(s+1)\) legal allocations under the two caps. One proof takes the \(2^s\) paths from each whole-site assignment to its complement toggling sites in a fixed order. A path hits a legal vertex or crosses the balance point at a single digit of magnitude \(c\). In the latter case the remaining integer capacities \(A,D\) satisfy \(A+D\ge c^2\) and \(\lfloor\sqrt A\rfloor+\lfloor\sqrt D\rfloor\ge c\), so the digit can be split. Assign each path its first such output. A vertex has at most \(s+1\) preimages, and a split fixes the crossing edge, with at most two preimages. [Full capacity argument](BALANCED_SPLIT_SHELL_COUNT.md)

Fix a most frequent shared-site pattern, specifying no shared site or its location and its left digit. The sign of that digit is fixed by \(f\). On the remaining sites, independent fair whole-site choices give a legal split with probability at least \(1/C\), where

\[
             C=(n+1)(1+n\lceil\sqrt B\rceil).
\]

Write \(s'_j\ge s_j-1\) for the residual support. For uniform choices there let \(p_j(e)\) be the probability of left energy \(e\) on that residual block. For \(\kappa=[2Cm(B+1)]^{-1}\), the chance of drawing any block energy whose own probability is below \(\kappa\) is at most \(m(B+1)\kappa=1/(2C)\). Some legal allocation therefore has \(p_j(e_j)\ge\kappa\) in **every** block.

Fix these energies in the proof. Each block's set \(X_j\) of attainable left occupation vectors at its energy has

\[
                         |X_j|\ge\kappa 2^{s'_j}.                 \tag{1}
\]

Distinct whole-site assignments have distinct occupation vectors, also after inserting the fixed shared digit. Every element of \(\prod_j X_j\) extends to an allocation of the same \(f\) at the same two total child energies: every residual right energy is the block's residual energy minus \(e_j\). This product property is what permits repeated cuts after earlier prices have already been used. The construction covers the two stated sublevel caps. A separately prescribed child grade or a coupled half-word residue would need its own coverage argument.

### Linear hashing on one unknown set

For any subset \(X\subseteq\mathbb F_2^D\) of size \(N>0\) and a uniform \(r\)-by-\(D\) binary matrix \(H\),

\[
   \Pr[H(X)\ne\mathbb F_2^r]\ \le\ \min(1,32(r+1)2^r/N).       \tag{2}
\]

The linear hashing literature gives stronger pointwise guarantees on fiber sizes. The following covering proof suffices here. [Dhar and Dvir, *Linear Hashing with ℓ∞ guarantees and two-sided Kakeya bounds*](https://theoretics.episciences.org/13338/pdf)

For \(r\ge1\) let \(l=r+\lceil\log_2(r+1)\rceil+1\). Hash first to \(l\) bits by a uniform matrix \(H_0\). For an independent uniform target the expected number of hits is \(N2^{-l}\), with variance at most this mean by pairwise independence of the hit indicators. Hence the expected fraction \(q_0\) of missing bins is at most \(2^l/N\). Adjoin \(t=\lceil\log_2 l\rceil\) independent uniform translations, replacing the image each time by its union with its translate. Given missing fraction \(q\), the expected next missing fraction is \(q^2\).

Condition on \(0<q_0<1/8\). Except with probability at most \(8q_0\), all steps satisfy \(q_i\le\omega_i q_{i-1}^2\) for \(\omega_i=2^i/(8q_0)\), by Markov's inequality. Iteration gives \(q_t^{1/2^t}\le q_0\prod_{i\le t}\omega_i^{2^{-i}}<1/2\), using \(\sum_{i\ge1}i2^{-i}=2\). Thus \(q_t<2^{-l}\), so all bins are present. The cases \(q_0=0\) and \(q_0\ge1/8\) satisfy the same failure bound directly. Since \(t\le l-r\), extend the translation span to the kernel of a surjective projection \(P:\mathbb F_2^l\to\mathbb F_2^r\), using only the translations. If the enlarged image covers, \(PH_0(X)\) covers. Conditional on \(P\), \(PH_0\) is a uniform binary matrix. Averaging and using \(8\cdot2^l\le32(r+1)2^r\) proves (2). The zero-bit case is immediate.

### A product of bins chosen after pricing

Fix a support-size guess \(s_0=s\), and try all \(1\le s_0\le n\) if needed. For fixed inverse-polynomial failure probability \(\eta\), set \(L=\lceil\log_2^2(2n(B+1)/\eta)\rceil\) and take \(m\) the largest power of two at most \(s_0/L\). Use this construction when \(s_0\ge L\). Independently color the sites by \(m\) colors. With probability at least \(1-\eta/2\), every \(s_j\) is at least

\[
        h=\left\lfloor \lambda-\sqrt{2\lambda\log(2m/\eta)}\right\rfloor,
                    \qquad \lambda=s_0/m\in[L,2L).
\]

This is the binomial lower tail and a union bound. Choose the largest \(r\ge1\) satisfying \(32(r+1)2^r\le(\eta/(2m))\kappa 2^{h-1}\), or zero if the range is empty. Draw one local matrix per block. By (1), (2) and a union bound, with total probability at least \(1-\eta\), **every tuple** of the \(m\) local \(r\)-bit bins contains an allocation of \(f\). In particular, a choice can depend on every hash, the prime and all earlier bin prices. The total \(mr\) is at least \(s-O(m[\sqrt{L\log(2m/\eta)}+\log(n(B+1)/\eta)+\log(L+1)])=s-o(s)\). For the small-support branch, supports through \(O(L)\) can be tried directly with the cost of the original fixed-support lattice search charged in that dimension.

At each block choose the cheapest of its \(2^r\) bins under the current restrictions on earlier blocks. Their nonnegative costs sum to the current cost. For histories with several allocations this puts each *history* in one bin. Iterate to get the factor \(2^{-mr}\). To keep a joint cycle, copies may also use the same new bin: the monochromatic cells are disjoint and their costs sum to at most the current cost. This version requires a genuine cycle that can satisfy the same chosen bin in all copies.

A coefficient-grade transfer can reorder digit sites to close one color at a time, carry an \(r\)-bit counter inside a block, enforce its bin at the end, and reset the counter. It need not carry all \(mr\) bits. If the prime weights are used, they are permuted with the physical sites. Other inherited constraints may have substantial width in this order. Their actual width, the cost of a complete price and the overhead of asking for all bins must be included. Occupation is digit-local even for digits of large magnitude.

### Deterministic bank

For clarity take \(B\le n^{O(1)}\) and constant desired coverage confidence in designing the parameters. Write \(L\asymp\log^2(2n)\) as above. Enumerate a \(k\)-wise independent family of site colorings for \(k\) an even integer of order \(\log(2n)\). Evaluate all polynomials of degree below \(k\) over \(\mathbb F_{2^a}\), \(a=\lceil\log_2(n+1)\rceil\), at distinct sites and take the \(\log_2 m\) requested output bits. An irreducible polynomial can be found by testing the \(2^a\) monic possibilities. The family has quasipolynomial size.

For every fixed support of the guessed size one coloring has all \(s_j\) between \(h_-=\lfloor\lambda-C_0\sqrt{\lambda k}\rfloor\) and \(h_+=\lceil\lambda+C_0\sqrt{\lambda k}\rceil\), for a sufficiently large absolute \(C_0\). Indeed the centered \(k\)-th moment of a block count agrees with that of a binomial. The latter is bounded by \([C_1(\sqrt{k\lambda}+k)]^k\): integrate the binomial tail \(2\exp[-c\min(x^2/\lambda,x)]\) against \(kx^{k-1}\) and use the factorial bounds in the Gaussian and exponential integrals. Markov at the stated threshold and a union bound suffice since \(\lambda\ge L\gg k\). Work at large \(n\) or enlarge the absolute small-input fallback.

For each coloring and block, enumerate the possible local sets \(X\) used in (1) with support at most \(h_+\), digits of magnitude through \(\lfloor\sqrt B\rfloor\), an optional fixed shared digit, and a residual energy. Enumerate their indicators explicitly and retain sets of size at least \(N_*=\kappa 2^{h_--1}\). Their number \(M\) and enumeration work are at most \((2n(B+1))^{O(h_++1)}\). They are defined by possible local digits and costs, never by a native target. Empty pattern lists may use any single map.

Choose \(r\) as large as possible with \(64(r+1)2^r\le N_*\), using \(r=0\) if necessary. Enumerate a family of local matrices whose columns at any \(h_+\) sites are independent uniform \(r\)-bit vectors. The same polynomial construction works over a binary field with degree at least \(\max(a,r)\), using polynomials of degree below \(h_+\). Even exhaustive construction of the field is quasipolynomial here. On every listed pattern (2) applies, since other columns have zero input. At least half the matrices map it onto the full output. By testing surjectivity on the explicit patterns, greedily choose maps covering at least half the remaining patterns each time. At most \(k_*=O(1+\log(M+1))\) selected maps cover them all.

For each of these maps choose its cheapest bin under the *same* earlier block restrictions. Retain the union of the chosen bins in that block. The cost fraction is at most \(k_*2^{-r}\). The true set in (1) is onto for at least one selected map, so this union intersects it however the prices break ties. The product in (1) preserves a common balanced allocation through all the unions. All \(k_*r\) local bits, if needed to evaluate the union, are polylogarithmically many, since \(h_+=O(\log^2 n)\). They are dropped at that block's end. The total charged saving at the favorable coloring is \(m(r-\log_2 k_*)=s-o(s)\). Every other coloring in the bank must be charged too. This is a deterministic covering menu, with at least one favorable member for each fixed word; it does not identify that member by a minimum oracle.

### Tensor copies and the remaining cycle cost

Suppose a positive priced cycle population records \(t\) physical copies. A genuine cycle on the repeated parent \(f\) survives independent reallocation of each copy, for example if its coupling constraints read only the assembled words and the two sublevel caps. Then the surviving family contains \((\prod_j X_j)^t\). Different cost-selected bins can be used in every copy. At \(t\,m\) consecutive choices the positive price falls by the product of their individual factors. The deterministic arrangement gives a factor at most \(2^{-t(s-o(s))}\) on the favorable coloring. In an aligned transfer the current block needs at most \(t k_*r\) extra live bits, still polylogarithmic for polylogarithmic \(t\). Prefix enumeration is affordable when its positive restricted prices and remaining record count are affordable. A shared *half-word* syndrome or a phase cancellation can change under reallocation. A signed cycle sum is not a positive population price.

There is a sharp distinction when the desired cost is the number of distinct assembled words. Holding one nonzero sign fixed and flipping the remaining \(s-1\) signs of a shortest \(f\) produces \(2^{s-1}\) distinct prime residues in the native coefficient model: a collision would make the nonzero integral half-difference native with energy strictly below \(B\). All these words have identical occupation options. Thus the allocation saving alone need not lower that part of the cycle cost. Synchronized copies with the *same assembled word* can sometimes price distinct survivors directly through their allocation multiplicities. [Distinct-parent price and proof](HADAMARD_ALLOCATION_PARENT_COUNTS.md)

If a uniform bound on the favorable member's post-cut price is \(T\), cap every residual search at \(T\), and test the whole quasipolynomial bank. A cheaper member on another coloring might miss the minimum. On the promised range this scheduling charges at most the bank size times the capped search and the price computation, including all misses. A failure to finish a member elsewhere gives no unconditional emptiness certificate.

### An orbit window for the full invariant metric

There is a separate guarantee without coefficient-metric assumptions. In an integral lattice \(L\) with isometry \(J\) and \(J^n=-I\), \(n\ge2\) a power of two, every shortest \(f\) has more than \(n/2\) linearly independent rotations in \(L/2L\). Indeed \(T=1+J\) is nilpotent modulo two and the dimension of the cyclic span equals the length of the nonzero chain from \(\bar f\) under \(T\). If that length were at most \(n/2\), then \((1+J^{n/2})f\in2L\). Consequently \(y=(1-J^{n/2})f/2=f-(1+J^{n/2})f/2\) lies in \(L\). The isometry \(J^{n/2}\) squares to \(-I\), so its inner product with its argument is zero and \(q(y)=q(f)/2\). This contradicts shortestness. Powers of \(T\) and successive rotations have the same span by triangular change of basis.

Choose a random linear map on the bits of an integral lattice basis with \(Q=2^r\) output values. For the independent rotations its values are independent uniform, so the probability that **any** bucket misses this one minimum orbit is at most \(Q\exp[-(n/2+1)/Q]\). Even a bank of \(N\) marginally uniform maps allows an arbitrary map and bucket to be selected after comparing their input prices, with failure at most \(NQ\exp[-(n/2+1)/Q]\) for a fixed shortest orbit. This buys roughly \(\log_2 n-O(\log\log(nN))\) parity bits in one original word when the bound is small. Testing or enforcing an arbitrary parity on lattice-basis coordinates in a particular tower transfer has its own cost. Independent tensor rotations give a product of such choices when the copies may rotate independently. One common orientation cannot generally realize more than \(2n\) disjoint nonempty bins.

The stronger near-support-size coverage theorem applies to balanced coefficient allocations before imposing extra constraints on half-word labels. It gives a total residual search bound when the chosen nonnegative cycle price dominates the remaining work, its restricted prices are affordable, and its post-cut size is quasipolynomial. The unrestricted prime-dependent cycle price remains open.
