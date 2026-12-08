# Unrestricted unary search with a prescribed folded slope

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), \(\pi=1-X\), and \(q_0\) the sum of squares of the ordinary power-basis coefficients. Choose \(b\ge1\) and any nonunit \(S_0\in R/2^bR\). From an arbitrary marked integral rank-one \(R\)-lattice with positive invariant Gram, there is a deterministic reduction to **one** shortest-vector query in
\[
  \Gamma_S(q)=\{(u,v)\in R^2:v\equiv Su\bmod qR\},\qquad
  S\equiv S_0\bmod 2^bR,
\]
with the ordinary coefficient norm, unchanged conductor, and a power of two \(q\) divisible by \(2^{b+1}\). Every minimizing pair decodes to a source minimizer, including for nonprincipal source modules. The preprocessing and decoding take polynomial time in the source bit length and the written precision and residue data. In particular the output explicitly writes the modulus in binary, charging \(b\) bits of precision even if the prescribed residue itself has a short description. Source vectors tied in energy may split under the initial metric rounding.

## Prescribing the residue before applying the fold

The deterministic coefficient reduction gives an integral ideal \(I\subset R\) with a decoder from its coefficient minimizers. The unary membership construction gives \(D=[R:I]\) and \(U\in\mathbb Q(\zeta_{2n})\) such that \(x\in I\) exactly when \(x\in R\) and \(Ux\in R\). Every nonzero element of \(R+UR\) has coefficient norm at least \(D^{-1/n}\). Take \(B\ge1\) to be the squared coefficient norm of any nonzero basis element of \(I\). [Coefficient reduction](../../COEFFICIENT_REDUCTION.md) · [Membership and separation](../../DYADIC_GRAPH_LIFT.md)

The ring \(R/2^bR\) is local with residue field \(\mathbb F_2\). Thus \(1-S_0\) is a unit. Form
\[
 K_0=S_0(1-S_0)^{-1}\pmod{2^bR},\qquad H_0=1+2K_0\pmod{2^{b+1}R}.
\]
The definition of \(H_0\) is independent of the lift of \(K_0\). Set \(C=n2^b\). Take a power of two \(a\), divisible by \(2^{b+1}\), with \(a\ge16C(B+2)\), and put \(L=1+a^2\), \(\Delta=2aC+C^2\), \(T=L(B+1/2)\). Then \(\Delta(B+2)<L/4\). Choose a power of two \(Q\ge2^{b+2}\) satisfying
\[
             Q>D^{1/n}(1+a+C)\sqrt T .
\]
For example, doubling until \(Q>D(1+a+C)(1+a)(B+1)\) and the divisibility bound hold suffices. The logarithms of \(a,Q\) are polynomial in the stated parameters when the least eligible powers are used.

Round each power-basis coefficient of \(QU\) to the nearest integer in the corresponding class of \(H_0\bmod 2^{b+1}\), breaking ties deterministically. Call the result \(A\), put \(E=A-QU\), and take \(H=A+a\). This gives \(H\equiv H_0\bmod 2^{b+1}R\). Each coefficient of \(E\) has absolute value at most \(2^b\). Multiplication by \(E\) is a sum of signed shift matrices, so its real operator norm is at most \(n2^b=C\).

For \(x\in I\), the lift \((x,y)=(x,(a+E)x)\) belongs to \(\Gamma_H(Q)\). Its squared energy differs from \(Lq_0(x)\) by at most \(\Delta q_0(x)\), by expansion of the square. It therefore lies below \(T\) when \(q_0(x)\le B\). Conversely, for any graph word below \(T\), write \(y=Hx-Qz\), with \(z\in R\). Then
\[
 \|Ux-z\|_0
    \le (1+a+C)\sqrt T/Q<D^{-1/n}.
\]
Membership separation forces \(Ux=z\), giving precisely the lift just described. Since \((L-\Delta)(B+1)>T\), its first coordinate has \(q_0(x)\le B\). For these \(x\), the lift lies within \(L/4\) of \(Lq_0(x)\) in squared energy. Consecutive integer source energies therefore stay in order and a nonzero feasible lift is available. Every graph minimizer projects to a nonzero minimizer of \(I\). These are the separation estimates of the earlier graph construction with the revised rounding constant. [Graph estimates](../../DYADIC_GRAPH_LIFT.md#an-unscaled-graph-with-a-unit-multiplier)

## Sign convention and decoding

Write \(q=Q/2\) and \(K=(H-1)/2\bmod qR\). Since \(H\equiv1\bmod2R\), the transformation \(u=(x+y)/2,\ v=(y-x)/2\) is integral. Its inverse is \(x=u-v,\ y=u+v\). Direct substitution gives
\[
             y-Hx=2\big((1+K)v-Ku\big).
\]
Since \(K\equiv K_0\bmod 2^bR\) and \(1+K_0=(1-S_0)^{-1}\bmod 2^bR\), the element \(1+K\) is a unit in \(R/qR\). The folded slope \(S=K(1+K)^{-1}\bmod qR\) consequently reduces to \(S_0\bmod 2^bR\). Unit inverses can be computed by linear algebra on multiplication matrices of odd determinant. The fold is a bijection of the complete graph lattices and \(q_0(x,y)=2q_0(u,v)\). A returned child minimum thus gives \(x=u-v\) and then a source minimum via the coefficient decoder. [Exact fold](HALVING_AND_BINARY_TRELLIS.md#the-fold)

Taking \(S_0=\pi\bmod 2^bR\) gives \(K_0=X^{-1}-1\bmod 2^bR\) since \(1-\pi=X\). In particular \(b=1\) already forces every compiled child to have \(v_\pi(S)=1\), because \(2R=\pi^nR\) as ideals. The binary layer now just checks that each output bit is the sum of two neighboring input bits modulo two, with cyclic boundary. This first layer is identical on every source. Finding the minimum still requires the constraints at the higher bits produced by the reduction. The result identifies a restricted input family sufficient for unrestricted unary search; it gives no lower bound on algorithms using the full slope. The earlier half-prefix solver has an additional quantitative relation between the known precision and the remaining modulus. [Half-prefix algorithm and its range](HALF_PREFIX_AND_RANK.md)
