# Short words can avoid every small nonzero coefficient in the written basis

Fix a positive definite rational Gram matrix \(G\) in dimension \(d\), a nonnegative rational squared cap \(T\) and a nonnegative integer \(K\). In even dimension a determinant-one change on each adjacent pair gives a presentation in which every nonzero written coefficient of **every** word through \(T\) has magnitude \(>K\). In every dimension \(d\ge2\), a second construction makes **all** the written coefficients of each nonzero word through \(T\) have magnitude \(>K\). Both changes take polynomial bit time and need no lattice search.

These statements concern the basis used by a supplier. For \(K\ge1\) every column of an integral upper triangular matrix with diagonal \(\pm1\) has a nonzero coefficient of magnitude one. The same holds after any one-shot choice of ordering and sign changes, regardless of the sizes of the other coefficients. An arbitrary collection of such orderings therefore misses the entire nonzero ball in these presentations. A sequence of upper unitriangular updates preserving one ordering still has unit diagonal. This includes exact closest-vector minimization of a column modulo the integral span of earlier columns, keeping the column's own coefficient fixed at one. Isometric rotations of the resulting columns preserve their energies. A subsequent algorithm that combines columns with arbitrary integer coefficients has access to the whole lattice. A test that uses residues of long columns to select a useful sublattice is also outside this short-word statement.

## Adjacent pairs

In the original coordinates of any vector \(x\) through \(T\),
\[
 |x_i|\le \sqrt{(G^{-1})_{ii}T},\qquad
 H=\left\lfloor\sqrt{T\max_i(G^{-1})_{ii}}\right\rfloor .
\]
This is Cauchy–Schwarz against the written dual basis vector. An exact rational inverse and an integer square root compute \(H\). Pick \(M=H+K+1\) and change each pair of **coordinates** by
\[
 V=\begin{pmatrix}-M&-(M^2+1)\\ M+1&M(M+1)+1\end{pmatrix},
 \qquad \det V=1 .
\]
For an original pair \((x,y)\) with \(|x|,|y|\le H\), put \(z=x+My\). If \(z=0\), reduction modulo \(M>H\) gives \(x=0\) and then \(y=0\). Otherwise the new pair is \((-Mz-y,(M+1)z+y)\), whose absolute values are at least \(M-H\) and \(M+1-H\). A zero pair stays zero. This proves the claim, even when the metric couples different pairs.

Write \(V_{\rm all}\) for the block-diagonal change and \(B=V_{\rm all}^{-1}\) for its written basis in the original coordinates. The new Gram is \(B^TGB\); an old marking \(J\) is written \(V_{\rm all}JB\). Every metric and module isometry is preserved. For rational written data of bit length \(\beta\), cofactors in the inverse Gram have polynomial bit length by clearing denominators and the determinant bounds. The integers \(H,M\), their squares, and both transformed inputs consequently have polynomial bit length in \(\beta,d,\log(1+K)\) and the written size of \(T\). When \(H=K=0\) the original ball has no nonzero word and the assertion still holds.

## Removing zero components as well

For any \(d\ge2\), set \(m=H+2\) and first change coordinates to \((z,x_2,\ldots,x_d)\) with \(z=\sum_{i=1}^d m^{i-1}x_i\). Its determinant is one. If \(z=0\), successive reduction modulo \(m\) and division by \(m\) show \(x_1=\cdots=x_d=0\), since \(|x_i|<m\). Set \(P=H+K+1\) and add \(Pz\) to each of coordinates \(2,\ldots,d\). Then add the updated second coordinate to the first. For nonzero \(x\) in the ball the first coordinate is \((P+1)z+x_2\), and each later coordinate is \(Pz+x_i\). Their absolute values all exceed \(K\). The change is integral unimodular, with entries of bit length \(O(d\log m+\log(P+1))\). Its inverse and the conjugated data still have polynomial bit length. This construction also excludes any proper written coordinate subspace, across all coordinate permutations.

The complexity here is for a supplied numerical \(K\), against which the presentation can be chosen. A different rule may choose its own, potentially much larger, coefficient budget from the transformed input. Running LLL can exchange adjacent vectors between size reductions, thereby changing which old coordinates are pivots. The classical LLL guarantee uses these exchanges, and remains compatible with the obstruction. [Original LLL algorithm, §1, steps (1.15)–(1.31)](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=7)

## A fixed-order proof with smaller pair matrices

For the signed-unit-diagonal conclusion alone, start with adjacent old basis columns \(a,b\), and write \(A=(2m+1)a+2b,\ B=ma+b\), a determinant-one block. Project away the real span of the previous complete pairs, writing primes for images. Earlier full pairs span the same space after the change. An odd output column has projection \(\pm A'\). An even output column has, up to overall sign, projection \(B'+jA'\), \(j\in\mathbb Z\). Writing \(t=j+1/2\) gives
\[
 B'+jA'=2t\big((m+1/2)a'+b'\big)-a'/2 .
\]
Since \(|2t|\ge1\), the norm is at least \(m\|a'\|-\|b'\|\). The odd column satisfies the same bound when the latter is positive. All \(a'\) are nonzero by basis independence. Choose \(m\min\|a'\|-\max\|b'\|>\sqrt T\), using the squared rational lengths from the Schur complements of the leading Grams. Rational arithmetic and doubling \(m\) suffice with polynomially many bits. Every such fixed-order column exceeds the cap even when preceding coefficients are unbounded. Already for \(\mathbb Z^2,T=1,m=1\), \(A=(3,2)\) has energy 13, and the shortest \(B+jA\) is \(B=(1,1)\) with energy two, while \(A-2B=(1,0)\).

## Exact replay

The two-dimensional cube tests \(T=1,K=1\). The degree-four example uses the negacyclic shift \(J\), \(G=6I+J+J^T\), \(T=6\) and \(K=2\). Here \(G\succeq4I\) because \(J\) is orthogonal, so the signed coefficient axes are the complete first shell of energy six. The replay checks the full original coordinate box, both determinant-one changes, exact quadratic values and the conjugated marking, and prints the new coefficients for each unsigned shortest word. Computation of the changes uses only \(G,T,K\). The enumeration verifies the finite examples independently of their role in the theorem. [Executable replay](../../../code/research-audits/cm-packet-audit/fixed_prefix_supplier.py)
