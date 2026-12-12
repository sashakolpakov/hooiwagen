# A recursive list bound for protected one-hot floors

Alexander Kolpakov

Let \(d=2^\ell\mid n\), with \(n\) dyadic, and put
\(R_j=\mathbb Z[X^{2^j}]\subset R_0=\mathbb Z[X]/(X^n+1)\).
The physical squared norm is the sum of squared power-basis coefficients. There are \(d\) labeled blocks, one in each residue class modulo \(d\). Each block offers at most \(H\) signed monomials, all in its class, and a word uses exactly one per block. The menus may be restricted further. Sets of signed sites in finer classes as in the Sidon construction satisfy these hypotheses. Fix an arbitrary written affine ideal coset \(a+I_0\subset R_0\) of finite index; it may depend on the source instance. We count and find its floor words.

Write \(Y_j=X^{2^j}\) and split \(R_j=R_{j+1}\oplus Y_j R_{j+1}\) in the power basis. For \(0\le j<\ell\), let \(I_{j+1}\) be the even-coefficient projection of \(I_j\) and put
\[
 A_j=I_j\cap R_{j+1},\qquad D_j=d/2^j,\qquad
 \mu_j=\min_{0\ne u\in A_j}\|u\|^2 .
\]
The odd-coordinate projection also equals \(I_{j+1}\): multiplication by \(Y_j\) is a bijection of \(I_j\) and sends \((u,v)\) to \((Y_{j+1}v,u)\). The pure odd lane is \(Y_jA_j\). In particular all nodes at depth \(j\) have the same difference ideal \(I_j\) for their projected affine coset, even though their offsets and menus may differ. HNF of the ordinary coordinate projection computes \(I_{j+1}\); integer kernel and HNF give \(A_j\). One can equivalently form every projected ideal directly from the written source basis, with polynomial bit complexity. No factorization or minimum oracle is required for constructing the lists.

**Theorem.** Call a depth weak when \(\mu_j<D_j\), and let \(b\) be the number of weak depths. Every node in the coefficient tree, including the root, has at most
\[
              L=\exp\!\big(2^b[\log\max(2,H)+\ell\log(2n)]\big)       \tag{1}
\]
words realizing its local menus and projected affine coset. Listing every root word costs \(O(dH+dL^2)\operatorname{poly}(\text{written bits},n)\) deterministic bit operations, including rejected joins. For \(b=0\) this is quasipolynomial when \(H\le2n\). If \(n\le\exp((\log(s+2))^K)\) for fixed \(K\), retaining \(2^{c s}\) distinct words at one offset for fixed \(c>0\) requires
\[
                       b\ge\log_2 s-O_K(\log\log(s+2)) .              \tag{2}
\]
Thus such a fiber has strictly cheaper pure-axis words at this many distinct projected levels. The claims concern a specified affine floor, including planted or input-dependent offsets.

**Proof.** Fix one child's word in a node of depth \(j\). Every vector \(v\) in the remaining child has \(\|v\|^2=D_j/2\). Two different completions differ by a pure-axis member of \(I_j\), so their squared distance is at least \(\mu_j\). The same argument holds after exchanging the children. For \(M\) possible completions the distance-sum identity gives
\[
 M(M-1)\mu_j/2
 \ \le\ M\sum_v\|v\|^2-\Big\|\sum_v v\Big\|^2
 \ \le\ M^2D_j/2 .
\]
If \(\mu_j>D_j\), there are at most \(\mu_j/(\mu_j-D_j)\le D_j+1\) completions, since the squared norms are integers.

At equality the completion vectors have nonpositive pairwise inner products. Normalize them to unit length and let \(T\) be their Gram of size \(M\). For off-diagonal entries \(-1\le T_{ab}\le0\), so \(T_{ab}^2\le -T_{ab}\). Since \(\sum_{ab}T_{ab}\ge0\), this gives \(\operatorname{tr}(T^2)\le2M\). Consequently \(M\le 2\operatorname{rank}T\le 2n/2^{j+1}\). This includes signed symbol menus and needs no assumption on common signs.

Let \(L_j\) be the largest of one and the actual node list lengths at depth \(j\). A nonweak depth satisfies \(L_j\le2nL_{j+1}\) by fixing one child; a weak depth always satisfies \(L_j\le L_{j+1}^2\). At the leaves \(L_\ell\le\max(1,H)\). Each weak step doubles the logarithm while each other step adds at most \(\log(2n)\). Iterating these two inequalities gives (1) at every depth, and taking binary logarithms again gives (2) since \(d\le n\) and \(H\le2n\) in the stated monomial layout.

The algorithm computes each projected center by coefficient restriction. At a leaf it tests all of that single block's permitted signed monomials for coset membership. At an internal node it tries the Cartesian product of its two actual child lists, interlaces the coefficients, and checks the full parent coset by HNF. The split representation is unique. Every admissible word survives and an inconsistent pair is discarded immediately. The tree has \(d\) leaves and \(d-1\) joins; (1) bounds both child lists at every join. Thus the asserted time includes pairs tried even at empty parent lists. Knowing the intermediate minima is sufficient to predict a small run; the implementation need not determine them.

There is a useful version for small numerical deficits. At depth \(j\) put \(t_j=\max(0,\lceil(D_j-\mu_j)/2\rceil)\). With one child fixed, pin any \(t_j\) blocks in the other child, at cost at most \(H^{t_j}\) patterns. After removing the common blocks the remaining vectors have squared norm \(D_j/2-t_j\), and differences still have squared norm at least \(\mu_j\ge D_j-2t_j\). Their pairwise inner products are nonpositive, hence each pattern has at most \(2n\) completions by the same rank bound (at residual radius zero it has at most one). Consequently all node lists also have log size at most
\[
          \log\max(2,H)+\ell\log(2n)+\log\max(2,H)\sum_{j<\ell}t_j .
\]
Even with many weak levels, a total deficit \(\sum_j t_j=O(\log n)\) permits deterministic quasipolynomial enumeration.

The projections use the full written lattice, so odd prime powers, dyadic checks, mixed residue degrees, and a graph-dependent offset are all allowed. The earlier one-level bound partitions a coset into translated products using the index of an extended lower ideal. Here the projection recursion tests full compatibility at every join, and the distance used at each step is that of the pure-axis ideal. Enumerating a protected normalized root-tag floor decides a first-minimum threshold only when every possible accepting word has already been proved to have that form. A construction requiring just one witness in a small chosen fiber is outside the cardinality implication (2). [Single-level lane bounds](MIXED_PRIME_LANE_BUDGET.md) · [Affine odd-fiber list decoding](ODD_FIBER_RANK_AND_FLOOR_LISTS.md) · [Conditional uniform reduction](UNIFORM_PLANTED_CRITICAL_WINDOW.md)

## What a weak word supplies upstairs

Given an actual nonzero \(u\in A_j\), put \(h=2^{j+1}\) and take the rational span of \(u,Xu,\ldots,X^{h-1}u\) inside the original physical coefficient space. These vectors have disjoint lanes and are independent. Integer kernels and HNF compute the full rank-\(h\) intersection of this span with \(I_0\), including fractional combinations that are integral upstairs. Ordinary exact SVP on its induced rational Gram returns the least nonzero source word in the span in \(2^{O(h)}\operatorname{poly}(\text{written bits},\operatorname{bits}(u))\) time. At early depths with \(h=O(\log^2 n)\), this is within the strict quasipolynomial budget. The result is an actual incumbent and becomes an exact global answer if its computed cost meets an independent lower bound. [Ordinary exact SVP](https://doi.org/10.1137/100811970)

The local cost of \(u\) alone gives no uniform upper bound upstairs. For an arbitrarily large prime \(p\equiv1\bmod 2n\) take a primitive root \(\omega\) of order \(2n\) and \(I_0=(p,X-\omega)\). Every element of \(R_1\) is an even-coordinate projection of \(I_0\): one can choose a constant odd-coordinate partner by solving one linear congruence modulo \(p\). Thus \(I_1=R_1\), and every subsequent pure axis contains \(u=1\). Yet every nonzero \(x\in I_0\) has \(p\mid N(x)\) and \(\|x\|^2\ge |N(x)|^{2/n}\ge p^{2/n}\) by Parseval and arithmetic–geometric mean. The projected word by itself neither fixes a winning lift nor bounds its cost in the original metric.
