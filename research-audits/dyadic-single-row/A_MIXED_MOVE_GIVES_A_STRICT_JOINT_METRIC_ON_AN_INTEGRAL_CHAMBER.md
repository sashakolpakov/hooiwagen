# A mixed move gives a strict joint metric on an integral chamber

Take \(L=R^2\) with the sum of its two coefficient squared norms, for \(R=\mathbb Z[\zeta_{2n}]\) of dyadic degree \(n\). Restrict attention to the written affine chamber \(x=(t,1)\), with \(t\) real in the constant power-basis coordinate and \(0\le t\le4\). One may include the original bound \(q(x)\le17\). The original first \((0,1)\) belongs to this chamber. The example tests the acquisition of a metric from a combined move on a known chamber. The original cubic lattice already has an elementary minimum algorithm.

Fix an ordinary integer \(b\ge5\). Take the marked integral automorphism \(A(z,w)=(w,z+bw)\), the ordinary correction lattice \(M=\mathbb Z u\), \(u=(0,-(b+1))\), and the tag \((1,t)\). The bound \(\|A\|\le b+1\) follows by writing it as a swap plus a rank-one track map. The minimum of \(M\) is \((b+1)^2>17\). Hence the [complete affine-move list](LOW_RANK_AFFINE_MOVES_AND_NECESSARY_INEQUALITIES_ON_FIRST_WORDS.md) includes this correction in polynomial bit cost for fixed \(b\). On the whole chamber,
\[
                 q(Ax+u)-q(x)=1-2t.
\]
The output has first coordinate one, including at \(t=0\). The necessary inequality leaves \(0\le t\le1/2\). Pure addition of any element of this \(M\) always preserves or increases the cost of each integral chamber point, as does \(A\) alone. Multiplication on both tracks by any nonzero \(a\in R\) multiplies the cost of an integral chamber point by \(q_0(a)\ge1\). All these separate comparisons and all integer-reading gap inequalities valid on the original affine lattice retain both \(t=0\) and \(t=4\).

The actual affine source for coefficient integrality is \(t\in\mathbb Z\). A linear polynomial \(c_0+c_1t\) takes values in \(R\) there exactly when \(c_0,c_1\in R\), by evaluating at zero and one. For any positive Hermitian local evaluation metric \(Q_v\) with averaged value at most one at both \(0\) and \(4\), Hadamard's inequality gives
\[
     16\det Q_v\le \|(1,0)\|_{Q_v}^2\,\|(1,4)\|_{Q_v}^2 .
\]
Taking geometric means over the embeddings and applying arithmetic-geometric mean to each column gives \(\operatorname{GM}_v\det Q_v\le1/16\). In particular the separate comparisons cannot certify a full determinant below one on the actual coefficient lattice equipped with the inverse evaluation metric. This bound even permits an independently chosen metric at each embedding. Any unary weighted ball covering both scalar tags has squared radius at least \(4\operatorname{av}(d)\) for local weights \(d\), by testing the difference of the endpoints. This exceeds the decoded squared radius \(2\operatorname{GM}(d)\) for their actual direction ideal \(R\).

After the mixed comparison take the single constant matrix \(Q=\begin{pmatrix}3/4&-1\\-1&4\end{pmatrix}\). It is positive definite with determinant two, and its evaluation on the real tag is \(1/2+4(t-1/4)^2\). A rational certificate using the original lower bound and the new comparison is
\[
        1-\bigl(1/2+4(t-1/4)^2\bigr)=1/4+2t(1-2t)\ge1/4 .
\]
Thus the normalized coefficient Gram has ordinary determinant \(2^{-n}\) on \(R^2\), giving a strict pass. Direct decoding also works on the resulting interval, whose only integer is zero. The argument exhibits a change from failure to success for a specified family of tests on actual integral candidates. It supplies no all-input choice of chamber or moves.
