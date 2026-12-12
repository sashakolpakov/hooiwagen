# Blind recovery of a short complementary line from integral Hermitian matrices

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\) with \(n\ge2\) dyadic, \(K=\mathbb Q\otimes R\), \(\bar X=X^{-1}\), and \(Q=2^t\ge4\). Use the squared coefficient norm \(q_0\). For \(H\in R/QR\) take the native graph \(L=\{(x,y)\in R^2:y=Hx\bmod QR\}\). A complementary word has \(x\bar x+y\bar y=S\) for a positive rational integer \(S\), which is also its physical squared grade.

**Theorem.** For every fixed integer \(b\ge2\), there is a deterministic polynomial-bit algorithm that finds a global shortest word of \(L\) under the following conditions. One complementary word has purely dyadic common ideal \((x,y)\), and its unknown grade satisfies
\[
                     S^b\le (Q/E)^{b-1}.
\]
Here \(E=2\) whenever \(H\equiv1\bmod 2R\). Its value on general input is computed below. With variable \(b\) the cost is \((2+b)^{O(b+1)}\operatorname{poly}(\beta)\), where \(\beta\) is the written input size. The algorithm can also certify a shortest word on other inputs. Its possible inconclusive outcome makes no assertion about the graph minimum.

The rational reconstruction method recovers a line at \(2S^2<Q\) for arbitrary \(H\), or from a supplied grade at a larger range. The earlier quantum filtration finds minimum-determinant lines at \(S\le Q\). Here the input is only \(H,Q\). The second power of \(Q\) in a linear constraint on the matrix entries makes every affordable candidate identify the same field line, including candidates without a supplied physical factorization. [Blind rational reconstruction and line pricing](BLIND_COMPLEMENTARY_LINE_RECONSTRUCTION.md) · [Quantum minimum-determinant comparison](COMPLEMENTARY_PAIRS_AND_GRAPH_FIBERS.md)

## An integral lattice of matrices

Choose any integral lift of \(H\). Form by integer normal forms the lattice of Hermitian matrices
\[
 M=\begin{pmatrix}T&\bar W\\ W&G\end{pmatrix},\qquad
 T=\bar T,\quad G=\bar G,\quad T+G=S\in\mathbb Z,
\]
with \(T,W,G\in R\), subject to
\[
 W-HT\in QR,\qquad G-H\bar W-\bar H W+H\bar H T\in Q^2R.       \tag{1}
\]
All these conditions are integral linear equalities or congruences. They are unchanged if the lift of \(H\) is changed by an element of \(QR\), by the first congruence and its conjugate. A complementary word contributes the matrix of its outer product, with \(T=x\bar x,\ W=y\bar x,\ G=y\bar y\). Its second expression in (1) is \((y-Hx)\overline{(y-Hx)}\).

Use the integral coefficient vector of \((T,W,\bar W,G)\), of squared length
\[
            \|M\|^2=q_0(T)+2q_0(W)+q_0(G).
\]
This is the normalized average of the squared Frobenius norms of the complex Hermitian matrices \(M_\sigma\) at the embeddings of \(K\). A complementary outer product has \(\|M\|=S\).

**Uniqueness through any radius \(C<Q\).** The shear with first row \((1,0)\) and second row \((-H,1)\), applied to the two sides of \(M\) by adjunction, puts both off-diagonal entries in \(QR\) and the bottom-right entry in \(Q^2R\). Hence \(\det M\in Q^2R\). For each complex Hermitian matrix, the product of the absolute eigenvalues is at most half the sum of their squares. Thus
\[
           |N_{K/\mathbb Q}(\det M)|^{1/n}\le \|M\|^2/2 .
\]
Every nonzero element of \(Q^2R\) has geometric-mean absolute value at least \(Q^2\). Consequently every matrix through \(C\) has determinant zero. A nonzero matrix of trace zero would have both eigenvalues zero at every embedding, which is impossible. After a sign change a nonzero matrix has positive scalar trace \(S\), is positive semidefinite at every embedding, and has \(\|M\|=S\).

For any two such positive matrices \(M,M'\), polarize the determinant in the additive lattice. The mixed determinant \(\det(M+M')-\det M-\det M'\) belongs to \(Q^2R\). At each embedding it is \(SS'-\operatorname{tr}(M_\sigma M'_\sigma)\), in \([0,SS']\). If both lengths are below \(Q\), its norm forces it to vanish. For two rank-one positive matrices this is equality of their image lines, so \(M/S=M'/S'\). All nonzero matrices of length below \(Q\) therefore lie on a single ordinary rational line, and any one of them reads out the same image line over \(K\).

## A blind search at the effective modulus

Put \(F=1+H\bar H\) and \(\pi=1-X\). Conditions (1) give \(FT=S\bmod QR\). Compute \(a=\min(v_\pi(F),nt)\) using the chain of ideals \(\pi^jR\), and set \(E=2^{\lceil a/n\rceil}\). Every feasible scalar trace is divisible by \(E\). If \(E=Q\), the lattice has no nonzero matrix below \(Q\). Otherwise \(q=Q/E\ge2\), and linear congruence solving gives \(u\in R\) with \(Fu=E\bmod QR\). For each actual matrix write \(S=Es\). Multiplying the two congruences for \(F\) by \(T,u\) gives
\[
         T\equiv us,\qquad W\equiv Hus,\qquad G\equiv (E-u)s
                    \pmod {qR}.
\]
The conjugate determines \(\bar W\bmod qR\) as well. Thus every projection of the written matrix lattice onto a coordinate prefix has cyclic additive image modulo \(q\), independently of the size of its kernel. For \(H=1+2P\), \(F/2=1+P+\bar P+2P\bar P\equiv1\bmod\pi\), giving \(a=n,\ E=2\).

Choose the public integer \(C=\lfloor q^{(b-1)/b}\rfloor\) by integer powering and root extraction. For \(h\) independent points of norm at most \(C\) in one prefix, take a nonsingular \(h\)-row minor. Modulo \(q\) the columns are all multiples of the same vector. Their integral expansions into that vector plus \(q\)-multiples make the determinant divisible by \(q^{h-1}\). Hadamard gives
\[
                  q^{h-1}\le C^h,\qquad h\le b .
\]
The bound uses the homogeneous ball, which includes zero. Scalar trace signs and the physical factorization can be considered at the final prefix.

Compute the raw integral projection to the first \(j\) coordinates directly from (1). Intersect it with the previously computed real span of affordable prefixes times one free coordinate. Every truly affordable prefix survives, and the intersection has lattice rank at most \(b+1\). Starting with the zero span, find an affordable integer point outside the span accumulated at this step. In integral lattice coordinates, test the two signs of a nonzero violation for each cleared linear equation of that span, together with the same squared-norm inequality. Each success extends the span. When all tests fail, the span consists exactly of linear combinations of affordable points. Repeat over the \(4n\) prefixes. All lattice intersections use the original projected congruences, including their second power \(Q^2\).

There are \(O((b+1)^2)\) bounded integer feasibility tests per prefix, in at most \(b+1\) variables. Each new span is recorded from physical witnesses with entries of absolute value at most \(C\). Integer normal forms and pivot minors bound the bit lengths of the affine bases, span equations and integer parameters by polynomials in the written input and \(\log C\). Thus bounded convex quadratic integer optimization gives the time in the theorem, including empty searches. At the last step take any nonzero affordable witness and choose its positive trace sign. A true complementary word through \(C\) ensures that such a witness is found. [Prefix-span method](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md) · [Hildebrand and Köppe, bounded integer optimization](https://arxiv.org/abs/1006.4661)

## Certifying the original physical answer

Use a nonzero column of the recovered matrix to define \(U\subset K^2\). Under the stated promise this is the line of the complementary word. Price its saturated lattice \(L\cap U\) by the prescribed-generator procedure for purely dyadic common content. In a nonvertical chart \(U=K(1,v)\), the procedure computes \(I=\{z:(z,vz)\in L\}\). For a true pair on this line \(xR\subseteq I\subseteq x(x,y)^{-1}\). Hence \(I=x\pi^{-c}R\) for some \(c\ge0\); among \(I/\pi^eR\), \(0\le e<n\), there is an ideal generated by a scalar of constant physical squared scale for the line. The algorithm tests these charts by exact rational norm extraction and deterministic prescribed-generator recognition, verifying the ideal and its generator. Unary ramified SVP then supplies a flat shortest word on the line. A vertical line has the explicit period \(QR\). [Exact chart test and restoration](BLIND_COMPLEMENTARY_LINE_RECONSTRUCTION.md) · [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

Accept only an actual verified chart and a shortest line vector of constant squared Hermitian norm \(m<Q\). An independent graph word \(z\) has nonzero determinant with this vector in \(QR\), of coefficient squared norm at least \(Q^2\). Cauchy–Schwarz at the embeddings bounds this determinant's squared norm by \(m\,q(z)\). Therefore every independent word costs more than \(m\), and the returned word is globally shortest. Under the promise \(m\le S\le C<Q\). A failed matrix search, a failed chart check, or a returned line minimum above the certification threshold may be reported as inconclusive for general graph SVP.

There is also a deterministic fallback independent of \(E\). The matrix lattice has ordinary rank \(d\le3n/2+1\). Apply LLL to its integral Frobenius realization, and try the same verified chart whenever the first reduced vector has length below \(Q\). If a true complementary matrix of trace \(S\) exists with \(2^{(d-1)/2}S<Q\), the LLL approximation bound and the uniqueness proof force this recovery. For instance this includes \(S\le Q^{1-\delta}\) for all \(H\) when \(\delta\log_2 Q>(d-1)/2\). High valuation of \(F\) still reduces the effective modulus in the polynomial-rank prefix method. It can shrink that method’s public cutoff below \(S\).
