# Finding shortest words from complementary pairs in a scalar graph

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), \(K=\mathbb Q\otimes R\), and \(\bar X=X^{-1}\). Give \(R\) its coefficient squared norm \(q_0\). For any integer \(Q\ge2\), written in binary, and \(H\in R/QR\), give
\[
 L=\{(x,y)\in R^2:y-Hx\in QR\}
\]
the squared norm \(q_0(x)+q_0(y)\). A complementary pair is a nonzero word with \(x\bar x+y\bar y=C\in\mathbb Z\). The constant term is its squared length. The other coefficients record the summed signed autocorrelations at the nonzero lags.

From \(H,Q\) one can find the entire first shell in zero-error expected quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) time whenever the graph contains a complementary pair of squared length \(C\le Q\) with \((x,y)=R\). Here \(\beta\) is the input bit length. The algorithm also works without primitivity when the odd part of \(C\) is \(O((\log(2n))^{1/4})\), using the corresponding constant in its catalogue bound. Neither the pair nor \(C\) is supplied. On arbitrary graphs the procedure returns a verified whole first shell or reports that its finite search did not cover the input.

The earlier rational-line calculation recovers the field line under a size condition and identifies its saturated coefficient ideal. A complementary-pair construction over a place above 3 uses a supplied pair to constrain the short words. Here the algorithm finds the line and its ideal model from the graph and includes affordable words outside that line. [Rational-line recovery](../../DYADIC_GRAPH_RATIONAL_LINE.md) · [Earlier complementary floor](../lee-local-density/COUPLED_GOLAY_FLOOR.md)

## Computing the line and its metric

For a field line \(U\subset K^2\), put \(P=L\cap U\) and \(g_P=\operatorname{covol}(P)^{2/n}\). The analogous ambient quantity is \(Q\) since \([R^2:L]=Q^n\). If \(U,V\) are distinct field lines, their saturated lattices together span a sublattice of finite index in \(L\). Its volume is at most the product of the two volumes, so \(g_{L\cap U}g_{L\cap V}\ge Q^2\). Consequently a line with \(g_P\le Q\) attains the least normalized determinant among nonzero marked spaces. At equality several spaces can qualify. Use the algorithm returning all least-determinant marked subspaces and try each line, keeping its ordinary saturated basis. At rank two there are at most three returned spaces, counting the ambient space when it qualifies. This is the expected quantum quasipolynomial step. [All least-determinant subspaces](ALL_EQUAL_SLOPE_SUBSPACES.md)

Fix an integer \(M\ge2\). For every \(m\le M\) try the ideals \(mR\subseteq A\subseteq R\) as coefficient lattices. Their index is their absolute ideal norm. If \(P\) is \(R\)-linearly isometric to \(A\) with squared metric \(s^2q_0\), then
\[
           \det G_P=(s^2)^n N(A)^2,\qquad g_P=s^2N(A)^{2/n}.
\]
The scale \(s^2\) must be rational, since \(m\in A\) has integral squared energy in \(P\). Test the rational \(n\)-th root exactly. Express \(P\) as coefficient ideal \(I\) in any rational field chart on \(U\), with squared norm \(\operatorname{Tr}(\alpha z\bar z)/n\). In the displayed graph one obtains \(\alpha=a\bar a+b\bar b\) directly from the chosen field column \((a,b)\). A chart from \(A\) to \(P\) requires a generator of \(I A^{-1}\) with absolute square \(s^2/\alpha\). First test the required ideal product with its conjugate, then use the deterministic prescribed-generator algorithm. A successful generator gives the actual rational matrix of the chart and its adjoint. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373) · [Earlier similarity classification for \(m=2\)](../../BINARY_EQUIVARIANT_FRAME_AUDIT.md)

This catalogue can be generated in \(\operatorname{poly}(n,\log(2m))\exp(O(m\log^2(2m)))\) work per \(m\). At two the unique ramified prime contributes at most \(1+n v_2(m)\) choices. An odd \(p\mid m\) contributes \((1+v_p(m))^{n/f}\), where \(f=\operatorname{ord}_{2n}(p)\). For \(f=1\) we have \(2n\mid p-1\). For \(f=2^e>1\), the identity \(v_2(p^{2^e}-1)=v_2(p-1)+v_2(p+1)+e-1\) gives \(n/f\le(p+1)/2\). Factor \(m\) by trial division and \(X^n+1\bmod p\) by finite-field factorization, with polynomial dependence on numerical \(p\) sufficient here. Form products of the indicated prime ideals by integer normal forms. This counts rejected charts at split odd primes as well.

## Pricing the whole ball

Write \(T(x,y)=(-\bar y,\bar x)\). For the coefficient inner product the adjoint of multiplication by \(H\) is multiplication by \(\bar H\). The graph basis \((1,H),(0,Q)\) gives \(T(L)=Q L^\#\), where \(\#\) denotes the Euclidean dual. Also \(T(U)=U^\perp\), since the Hermitian product of \((a,b)\) with \((-\bar b,\bar a)\) vanishes. Orthogonal projection onto \(U\) gives \(\operatorname{proj}_U L^\#=P^\#\). Integrality on \(P\) is necessary, and every integral functional on \(P\) extends to \(L\) by primitivity. Thus
\[
                  \operatorname{proj}_{U^\perp}L=Q T(P^\#).
\]
This uses a scalar multiplier. For a matrix multiplier the transpose also enters the dual graph.

In the isometric coordinates \(P\simeq sA\), its dual is \(s^{-1}A^\#\), and \(A^\#\subseteq m^{-1}\mathbb Z^n\). The word \(m\in A\) gives a squared incumbent \(m^2s^2\). Enumerate integer vectors \(k\) representing \(k/m\in A^\#\). Their projected energy is \(Q^2\|k\|^2/(m^2s^2)\). For each one within budget, use the actual dual chart and integer normal form to find a lift in \(L\). Specifically, a rational chart matrix \(D\) satisfies \(D^\top D=s^2I\) and \(D A=P\). The physical projection to lift is \(QT(Dk)/(ms^2)\). The parallel coordinates of any one lift give a rational translate \(z+A\), measured in \(s\)-units.

Round \(z\) coordinatewise to an integer vector \(v\). Every point of the fiber has parallel coordinates \(z-v+e\), where \(e-v\in A\). For integer \(e_i\), \(|e_i|\le2|z_i-v_i+e_i|\), including rounding ties. Since \(s^2\le g_P\le Q\), the shared budget gives
\[
     \frac{Q^2}{m^2 s^4}\|k\|^2+\frac14\|e\|^2\le m^2 .
\]
It suffices to enumerate pairs with \(\|k\|^2+\|e\|^2\le m^4+4m^2\), checking dual membership, remaining budget, fiber membership and physical energy exactly. Integer vectors of squared norm at most \(b\) have coefficient one-norm at most \(b\). They can be listed in \((4n+1)^{O(b)}\) work by choosing up to \(b\) signed coordinate increments in the combined coordinates. Group the list by \(k\) to use one lift per admissible projection. Discard the zero word, deduplicate, and keep every tie at the best physical energy. The list covers the whole ball through a nonzero incumbent, including equal-cost off-line words.

The classical work after filtration costs \(n^{O(M^4)}\operatorname{poly}(\beta)\) for \(M\ge2\), including the catalogue. Choosing \(M=2+\lceil(\log_2(2n))^{1/4}\rceil\) gives the stated order of growth, also with any fixed constant multiplying the fourth root. For the pure dyadic catalogue one can normalize \(A=(1-X)^aR\) to \(0\le a<n/2\) by the similarity \(1+X^{n/2}\). Its squared minimum in coefficient units is at most two. With \(m=2\) the shared budget becomes \(\|k\|^2+\|e\|^2\le8\). [Normalized dyadic ideal models](../../BINARY_EQUIVARIANT_FRAME_AUDIT.md#the-rank-one-similarity-classification)

## Why flat autocorrelations suffice

For a complementary word \(w=(x,y)\), its saturated scalars form the inverse of the integral ideal
\[
                     J=(x,y,(Hx-y)/Q).
\]
Indeed a scalar must make all three displayed elements integral. The line metric in this chart is exactly \(C q_0\), and the rotations of \(w\) are mutually orthogonal. Hence \(g_P=C/N(J)^{2/n}\le C\). If \(C\le Q\), our subspace search includes this line. When \(J=R\), its coefficient template is the full cube, irrespective of the factorization of \(C\). In particular \((x,y)=R\) suffices.

In general \(C=x\bar x+y\bar y\in J\bar J\subseteq J\). Write \(C=2^j m_0\) with \(m_0\) odd. Every odd valuation of \(J\) is at most its valuation in \(m_0R\). Multiplying \(J^{-1}\) by \(m_0\) makes those valuations nonnegative and at most those of \(m_0R\). At the unique prime \((1-X)\) above two, multiply by \(2^e\) with integer \(e\) so that the valuation lies in \([0,n-1]\). The result is an ideal between \(2m_0 R\) and \(R\), and this scalar change only rescales the squared metric. The catalogue with \(M\ge2m_0\) detects it. For a dyadic \(C\) the catalogue \(m=2\) always suffices.

## Solving with small ordinary orthogonal summands

There is a second way to price the same projected lattice and its affine fibers. Compute the ordinary indecomposable orthogonal components of the saturated least-determinant line \(P\). Multiplication by \(X\) permutes them transitively, since the sum over any orbit is a rational marked subspace of a field line. Write \(P=B_1\perp\cdots\perp B_g\), with isometric blocks of rank \(d=n/g\). One can verify a returned decomposition using its integral bases, orthogonality and the cyclic permutation. A verified transitive decomposition of the stated size suffices even without an indecomposability check. The published decomposition routine has bounded-error quantum quasipolynomial cost. The extra search has that success convention when used for acquisition; every positive output has been checked. [Decomposition algorithm and the mark on each block](../../INDECOMPOSABLE_REDUCTION.md)

Write \(\mu_B\) for the squared minimum of one block, obtained in \(2^{O(d)}\operatorname{poly}(\beta)\) work, and use it as the parent cap. All blocks have squared normalized determinant \(g_P\). The action of \(X^g\) on a block satisfies the irreducible \(Z^d+1\). Its \(d\) rotations of any nonzero word span and have identical length. By Hadamard, both the block and its dual have squared minimum at least their squared normalized determinant. Minkowski's cube bound also gives \(\mu_B\le d\,g_P\). In the projected lattice \(QT(P^\#)\) each nonzero block contribution therefore costs at least \(Q^2/g_P\ge g_P\). At most \(d\) projection blocks are occupied.

Enumerate their sites and integer budgets \(j_i=\lceil\text{cost}_i/g_P\rceil\). The sum of the budgets is at most \(2d\), and rational bounds can be compared by integer powers. In block \(i\), enumerate residue classes of the local projection lattice modulo \(v_i\) times that lattice, for \(v_i=\lfloor2\sqrt{j_i}\rfloor+1\). Within each class there is at most one point through local cost \(j_i g_P\), by the minimum-distance bound. One exact dimension-\(d\) affine closest-vector call finds it or excludes the class. The product of the \(v_i^d\) is \(2^{O(d^2)}\) since \(\sum j_i\le2d\). The site choices cost \(n^{O(d)}\) and all budget compositions cost \(2^{O(d)}\). [Residue-class ball enumeration](../lee-local-density/RAGGED_SUBFIELD_LANES.md)

In a projected fiber, find the closest parallel point by one affine closest-vector call per block. If it passes the remaining cap, every other feasible parallel point differs from it by a vector of \(P\) of length at most \(2\sqrt{\mu_B}\). Each changed block costs at least \(\mu_B\) in that difference, so at most four blocks change. In each, congruences modulo five times the block and dimension-\(d\) CVP give the whole difference list through \(4\mu_B\). Test all resulting total energies in the original metric. This gives the complete ball in \(n^{O(d)}2^{O(d^2)}\operatorname{poly}(\beta)\) after acquisition, and meets the target bound for \(d=O(\log(2n))\). It allows arbitrary ideal classes and metrics on the blocks. Coupling between their projected labels is enforced by the common integral lift from \(L\).

## A dense family and a failure of both tests

For \(n\ge4\), begin with \(f=g=1\). At \(j=1,2,4,\ldots,n/2\), replace the pair by
\[
               \bigl(f+2X^j g,\ -2f+X^j g\bigr).
\]
Each update multiplies \(f\bar f+g\bar g\) by five. At that step the two coefficient blocks occupy disjoint consecutive intervals, so after the last step each track has \(n\) nonzero coefficients. Multiply the second track by \(X^{-(n-1)}\). The first track is \(1\bmod2\), and the shift changes the second from \(X^{n-1}\bmod2\) to \(1\bmod2\).

The pair is primitive. The update determinant is \(5X^j\), a unit away from primes over five. In each residue field at five the matrix image is the line through \((1,-2)\). At the first step the first entry \(1+2X\) is nonzero since \(X\) has order \(2n>4\). At later steps the factor on the surviving line is \(1-4X^j=1+X^j\bmod 5\), which is nonzero for these \(j<n\). The unit shift preserves primitivity. Choose any dyadic \(Q>C=2\cdot5^{\log_2 n}\), and take \(H=g/f\bmod Q\), using the shifted \(g\). The inverse exists and \(H=1\bmod2\). All through-\(C\) words satisfy \(f y-g x=0\) in the field. This difference lies in \(QR\), and its coefficient length is at most \(\sqrt C\sqrt{q_0(x)+q_0(y)}\le C<Q\) by the complementary identity at every embedding. Primitivity makes the line \(R(f,g)\). Its full first shell is the \(2n\) signed rotations of the pair. Thus the algorithm covers graphs for which every coefficient on both tracks of every shortest word is nonzero.

For \(n\ge4\) take \(a=4M!\), \(H=1+aX\), and dyadic \(Q>2(a+2)^2\). Through the incumbent \(a^2+2\), the difference \(y-Hx\) has length at most \(\sqrt{1+(a+1)^2}\sqrt{a^2+2}<Q\), hence vanishes. A multiplier of coefficient squared length at least two costs at least \(2(1+(a-1)^2)>a^2+2\). Thus the first shell consists of the signed rotations of \((1,H)\), and its saturated line is the unique least-determinant space. These rotations form an integral basis. Each is shortest and belongs wholly to a single summand in any integral orthogonal decomposition of the line. Consecutive basis vectors have nonzero inner product, so the whole basis belongs to one summand and \(d=n\).

Let \(\Delta\) denote the determinant of the line Gram \(G_U=(a^2+2)I+a(J+J^\top)\), with \(J\) the signed cyclic shift. The strict arithmetic-geometric mean inequality gives \(\Delta^{1/n}<a^2+2\), since the eigenvalues vary. For the other inequality put
\[
 \alpha=\tfrac12\bigl(a^2+2+\sqrt{a^4+4}\bigr),\qquad t=a/\alpha.
\]
The eigenvalue at a root \(z\) of \(Z^n+1\) is \(\alpha|1+t z|^2\). Their product gives \(\Delta^{1/n}=\alpha(1+t^n)^{2/n}>a^2+1\). Thus \(\Delta\) is not an \(n\)-th power. But \(G_U/2=I\bmod2\), so \(v_2(\Delta)=n\), and every odd prime divisor of \(a\) sees \(G_U=2I\). Some odd prime exceeding \(M\) must occur in \(\Delta\) to valuation not divisible by \(n\). At that prime the valuation of \((s^2)^nN(A)^2\) is divisible by \(n\) for every catalogue ideal. The construction has \(\log a=O(M\log(2M))\). Its direct solution above gives the scope of the obstruction: both searches can decline on the same input, although that input has an elementary first shell.

## Finite checks

The exact fiber implementation received a chart and compared its entire through-cap output with exhaustive enumeration in degree four. It recovered 16 shortest words at \(Q=2\), eight of them outside the supplied diagonal line. For \(Q=4\) the line was a proper dyadic ideal and the search found 24 shortest words. The dense pair at \(Q=64\) gave eight shortest words of squared length 50. A separate graph with \(H=1+6X,\ Q=256\) gave eight shortest words of squared length 38 and a line determinant with 7-adic valuation \(6\), excluding every level through four. Finally a classical LLL search received only \(H,Q\) on three dense examples. It verified primitive complementary certificates at degrees \(4,8,16\) and squared lengths \(50,250,1250\). The finite run used no quantum filtration or unit computation. [Executable checks](../../experiments/complementary_graph_fibers.py)
