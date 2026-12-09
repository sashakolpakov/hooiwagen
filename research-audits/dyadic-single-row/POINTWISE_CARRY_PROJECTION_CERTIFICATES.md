# Exact output projections for one input label

Alexander Kolpakov

Consider the Euclidean systematic graph \(L=\{(x,y)\in\mathbb Z^{2n}:y\equiv Hx\bmod Q\}\), including the dyadic cyclotomic graph in its coefficient basis. Given \(x\), let \(r\) be the coordinatewise centered representative of \(Hx\), with either sign at a tie. The cheapest integral output costs \(\|r\|^2\). A rational subspace chosen from \(r\) can certify this exact cost even after the output is projected to much smaller dimension. All logarithms in the complexity bounds below may be taken to base two.

## An exact certificate

First change the signs of the output coordinates so that \(r\ge0\). Write \(r=\sum_j2^j1_{B_j}\) using its binary digits. Within each \(B_j\), partition the indices by next-fit into nonempty groups \(G\) with \(\sum_{i\in G}r_i\le Q/2\). This is always possible because \(r_i\le Q/2\). Each pair of consecutive bins has combined mass greater than \(Q/2\), so at most \(1+4\|r\|_1/Q\) bins are needed per digit.

For each group from digit \(j\), set \(u=1_G\) and \(\lambda_u=2^j/(u^{\mathsf T}r)\), retaining repeated rows as separate summands. The matrix \(A=\sum_u\lambda_u uu^{\mathsf T}\) satisfies \(Ar=r\) and \(0\preceq A\preceq I\). Indeed for any real \(z\), weighted Cauchy gives
\[
 (u^{\mathsf T}z)^2\le (u^{\mathsf T}r)\sum_{i:r_i>0}u_i z_i^2/r_i .
\]
Multiplying by \(\lambda_u\) and summing charges each active \(z_i^2\) exactly once, by the digit expansion. For every \(y\equiv r\bmod Q\), each integer \(u^{\mathsf T}y\) is congruent to \(u^{\mathsf T}r\in[0,Q/2]\), so \(|u^{\mathsf T}y|\ge u^{\mathsf T}r\). On the span \(E\) of the rows this yields
\[
 \|\operatorname{proj}_E y\|^2\ \ge\ y^{\mathsf T}Ay\
 \ge\ r^{\mathsf T}Ar=\|r\|^2 .
\]
Equality is attained by \(y=r\), since \(Ar=r\) puts \(r\) in \(E\). Undo the coordinate signs on every row. The zero residue needs no rows. This construction costs polynomially many bit operations and has rank at most the smaller of \(n\) and \(O((1+\|r\|_1/Q)\log(2+\|r\|_\infty))\).

For a threshold \(b=B-\|x\|^2\), a negative \(b\) rejects immediately. If an output coordinate already has \(r_i^2>b\ge0\), that coordinate alone certifies rejection. Otherwise, when \(\|r\|^2>b\), keep coordinates up to the first partial squared sum greater than \(b\). This sum is at most \(2b\). Apply the certificate only on the retained coordinates, ignoring the rest. When \(\|r\|^2\le b\), apply it on the full residue. In both cases the exact threshold decision takes a projection of rank
\[
 O\!\left((1+\sqrt{2nb}/Q)\log(2+\min\{Q,\sqrt{2b}\})\right),
\]
capped by \(n\). A zero threshold is covered by the coordinate test.

Higher-radix digits improve the bound at large \(Q\). For the retained absolute residue \(r'\) choose an integer \(D\ge2\) with \((D-1)\|r'\|_1\le Q/2\), if possible. Expand \(r'=\sum_jD^j u_j\) with nonnegative integer digit rows. Each nonzero row now satisfies \(u_j^{\mathsf T}r'\le Q/2\) without splitting. The same weighted Cauchy proof with \(\lambda_j=D^j/(u_j^{\mathsf T}r')\) gives one row per digit. The graph has covolume \(Q^n\); Minkowski gives \(\mu(L)=O(nQ)\). At or below this cap, \(\|r'\|_1=O(n\sqrt Q)\). For \(n^2\le Q\le n^4\) the binary bound gives \(O(\log n)\) rows. For each fixed \(\eta>0\) and \(Q\ge n^{2+\eta}\), a radix of order \(\sqrt Q/n\) gives \(O_\eta(1)\) rows. Thus \(O(\log n)\) holds for every \(Q\ge n^2\), regardless of its bit length.

## Optimizing one fixed projection over every input

Given any named integer row bank, retain linearly independent rows of a matrix \(U\) spanning its real row space \(E\), of rank \(k\). Compute a column-HNF basis \(D_0\) of \(U\mathbb Z^n\) and put \(V=D_0^{-1}U\). Then \(V\mathbb Z^n=\mathbb Z^k\). For every \(x\), the attainable normalized syndromes of \(y\) are exactly \(VHx+Q\mathbb Z^k\). Their squared projected length is the quadratic form with matrix \((VV^{\mathsf T})^{-1}\). This normalization keeps the original integer readout lattice even for nonsurjective or dependent supplied rows.

Put \(F=\operatorname{im}(VH\bmod Q)\). Store, for each reachable syndrome and nonzero flag, the least squared input cost and a predecessor. Introduce the coordinates \(x_i\) one at a time, trying all \(Q\) residues and their least squared integer lifts. At residue zero allow both zero and a nonzero lift of cost \(Q^2\); tied least lifts at other residues may use either sign. For each final \(d\in F\) the cheapest projected output follows from one exact rank-\(k\) CVP on \(d+Q\mathbb Z^k\) in the stated metric. If the physical zero word is excluded, price \(x=0,\ y\ne0\) separately by its exact minimum \(Q^2\). Every other branch requires the nonzero input flag. This gives a global lower bound on the first grade and a minimizing input for the relaxation; a feasible completion attaining the bound certifies the first grade. For \(k=0\) the projected cost is zero.

The direct implementation costs \(|F|(nQ+2^{O(k)})\operatorname{poly}(\text{bits})\). The numerical \(Q\) factor can be removed. When adjoining a column \(a\) of order \(o\), group reachable predecessor states by coset modulo \(\langle a\rangle\) using integer normal forms. Each such coset contributes exactly \(o\) successor states. In cyclic coordinates the nonzero-prefix update is the squared distance transform \(\min_j\{E_j+\operatorname{dist}_{o}(h-j)^2\}\). Use the three translates of every occupied position, subtract the common \(h^2\), and scan the lower envelope of the resulting lines; store the predecessor and the selected signed displacement. The zero prefix has only one state. Its cheapest activating displacement to \(ha\) is a least nonzero lift of \(h\bmod o\), of magnitude \(o\) at \(h=0\). This also handles \(a=0,\ o=1\). Summing each new image size across the \(n\) steps gives total cost
\[
 |F|\,(n+2^{O(k)})\operatorname{poly}(\text{input bits}),\qquad |F|\le Q^k .
\]
Thus one rank-\(O(\log n)\) bank is jointly affordable for polynomial numerical \(Q\); large \(Q\) may also admit a small actual image. [Squared distance transform on syndrome cycles](SPARSE_SYNDROME_FIRST_MINIMUM.md) · [Related site-syndrome trellis](DYADIC_PHASE_SYNDROME_SELECTION.md)

The rows in the first construction depend on the centered residue. The last algorithm optimizes a supplied common bank. On the native \(Q=n^2\) family, a common projection of even a small linear number of directions can still admit exponentially many distinct input labels below the true minimum. Finding a globally winning label from the pointwise certificates requires an additional selection argument. [Common projections on the native graph](EXTENDED_NATIVE_GRAPH_PROJECTIONS.md)
