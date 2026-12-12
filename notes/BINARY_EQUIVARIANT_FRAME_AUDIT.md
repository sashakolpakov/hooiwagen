# A binary Construction A frame compatible with a supplied 2-group

Let \(L\) have a positive rational Gram \(G\). A binary Construction A presentation means \(2A\subseteq L\subseteq A\), where \(A\) has orthogonal axes of squared scale \(s\). Write \(L^\#\) for the dual in the supplied metric. The intrinsic lattice
\[
      H_s=L\cap 2s L^\#,\qquad (x,y)_s=\langle x,y\rangle/(2s)
\]
is integral for every \(s>0\) since \(H_s\subseteq L,2sL^\#\). At the true scale it lifts the hull \(C\cap C^\perp\), and each doubled axis has squared norm two. Conversely any full orthogonal frame of norm-two root lines in \(H_s\) gives a chart. Choose representatives \(r_i\) and set \(f_i=r_i/2\). The \(f_i\) have squared norm \(s\), all coordinates \(\langle x,r_i\rangle/(2s)\) are integral for \(x\in L\), and \(2f_i\in L\). If \(g\) is the positive rational gcd of the Gram entries, the true scale lies in \(\{g,g/2,g/4\}\): \(g/s\) is integral and divides the native squared length four of a doubled axis. [Hull algorithm and root acquisition](BINARY_HULL_FRAME_RECOVERY.md) · [Ducas–Gibbons, Lemma 4 and §5.1](https://eprint.iacr.org/2023/194)

## Why the number of frames is odd

Let \(\Phi\) be the norm-two roots of an integral positive-definite lattice admitting a full orthogonal root frame. Count frames as unordered sets of **unoriented lines**. Fix a frame \(A_0\). Its coordinate reflections generate an elementary abelian 2-group \(S\) acting on the finite set of frames. The sole frame fixed by \(S\) is \(A_0\). A root \(u\) outside its lines pairs to \(1\) or \(-1\) with some \(r\in A_0\), by spanning, integrality and equal lengths. Reflection sends \(u\) to a different line with \((u,s_r u)=2-(u,r)^2=1\). A frame containing \(u\) cannot be invariant under \(s_r\). Every other \(S\)-orbit has even cardinality, proving the parity claim. Consequently any 2-group preserving \(\Phi\) fixes a frame.

Every mutually orthogonal set of root lines extends to a full frame. For a single root \(v\), its component of the nonorthogonality graph contains a root of any full frame, since components are perpendicular. All root lines in a component are conjugate under reflections. For adjacent lines choose signs with \((u,v)=1\); the reflection in the root \(u-v\) sends \(u\) to \(v\). Hence some full frame contains any specified root. Apply the argument in successive perpendicular subsystems to extend an entire orthogonal set. For \(\Phi(H_s)\) these reflections preserve \(L\): they subtract the integral multiple \(\langle x,r\rangle r/(2s)\) from \(x\in L\). The same induction shows that any two full frames at a given scale are conjugate under \(\operatorname{Aut}(L)\), so their binary codes differ by a permutation.

Given the full list and the generators of a 2-group, find an orbit of pairwise orthogonal root lines. One exists in an invariant frame by parity. Add the whole orbit and discard all roots outside its perpendicular. This invariant residual system still has a full frame by the extension result. Iterate. This takes polynomial work in the list and generators and never enumerates the group or the frames. The computation filters the original root list and makes no additional marked-root calls on unprotected perpendiculars.

Transitivity for Type A frames and the counts of complete orthogonal frames in simply laced root systems are classical. Those counts also imply parity component by component. The sign-reflection proof gives a classification-free derivation and an equivariant selection rule once roots are available. The repository's quasipolynomial root acquisition uses a supplied low-rank cyclotomic action. The combinatorial argument alone supplies no unmarked root finder. [Kitazume–Kondo–Miyamoto, Theorem 2 and Remark 1.2.2](https://www.jstage.jst.go.jp/article/jmath1948/43/1/43_1_67/_pdf#page=3) · [Green–Xu, §§1, 3](https://doi.org/10.1017/fms.2025.10065)

## The rank-one similarity classification

Suppose \(J^n=-I\) for an integral isometry, \(n\ge2\) dyadic, and \(\dim L=rn\). As a signed permutation of compatible axes, \(J\) has \(r\) cycles of length \(n\) and negative sign product. Indeed a cycle length \(\ell\) divides \(n\), and its sign raised to \(n/\ell\) is negative, forcing \(n/\ell=1\). This produces a binary quasi-cyclic code with those cycles. In these coordinates \(2R^r\subseteq L\subseteq R^r\) with \(R=\mathbb Z[X]/(X^n+1)\). Its determinant ideal is supported at the unique principal prime \(P=(1-X)\) above two, so its Steinitz class is trivial.

At \(r=1\), all ideals in \(R/2R=\mathbb F_2[X]/((X+1)^n)\) are \(C_a=((X+1)^a)\) for \(0\le a\le n\). Their lifts are \(P^a\): the ideals between \(P^n=2R\) and \(R\) form this chain, and \(C_a\) has codimension \(a\). This applies even when the supplied \(J\) does not preserve the planted axes.

Write \(i=X^{n/2}\). The absolute norm of \(1+i\) gives \((1+i)R=P^{n/2}\), and multiplication by \(1+i\) scales squared length by two. Thus \(a\) and \(a+n/2\) give similar lattices whenever both occur. Every similarity class has a representative \(P^{a_0}\), \(0\le a_0<n/2\). Its native Gram content is one: the reciprocal generator formula gives \(C_a^\perp=C_{n-a}\), so for \(a<n/2\) some two codewords pair oddly. Their lifts have odd dot product and the Gram content divides four. Since \([R:P^a]=2^a\) and \(R\) has identity Gram,
\[
 \frac{\det G}{g^n}=2^{2a_0},\qquad
 \lambda_1(L)^2=\begin{cases}g,&a_0=0,\\2g,&0<a_0<n/2.\end{cases}
\]
In the latter case the code has even weight and contains \(1+X^{n/2}=(1+X)^{n/2}\) modulo two, attaining squared length two. All successive minima equal the first because the \(n\) scalar translates of any nonzero vector span the rational lattice.

| Exponent \(a\) | Gram content at scale 1 | \(\det G/g^n\) |
|---|---:|---:|
| \(0\) | 1 | 1 |
| \(0<a<n/2\) | 1 | \(2^{2a}\) |
| \(n/2\) | 2 | 1 |
| \(n/2<a<n\) | 2 | \(2^{2a-n}\) |
| \(n\) | 4 | 1 |

The endpoints \(R,(1+i)R,2R\) are scaled cubes. Another positive rational squared scale multiplies \(g\) and squared lengths by that factor, preserving the determinant ratio. Hence the canonical exponents give exactly \(n/2\) ordinary similarity classes, all realized, including just one when \(n=2\).

For deterministic polynomial-time search with the rank-one mark, read \(a_0\) from the determinant ratio, express the lattice as \((I,\alpha)\) in a rational field chart for \(J\), and apply Lenstra–Silverberg to \(I/P^{a_0}\) with prescribed absolute square \(g/\alpha\). The generator transports the canonical model at squared scale \(g\) into the written basis. The numerical minimum on the promise needs only \(G\). [Prescribed-generator theorem](https://arxiv.org/html/1706.07373v3)

## A finite test where the mark moves the planted axes

Take the length-four binary code generated by \(1100,0011\). Use \(B=\operatorname{diag}(B_0,B_0)\), with \(B_0=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\), as its native lift basis. In this basis let \(T\) send \(e_1,e_2,e_3,e_4\) to \(e_2,e_3,e_4,-e_1\), respectively. Scramble by
\[
 U=\begin{pmatrix}1&1&-1&1\\0&1&1&-1\\0&0&1&1\\0&0&0&1\end{pmatrix},
 \qquad G=U^\mathsf{T}B^\mathsf{T}BU,\qquad J=U^{-1}TU .
\]
In native coordinates \(BTB^{-1}(2,0,0,0)=(1,-1,1,1)\), so the originally planted axes are not \(J\)-invariant. At \(s=1\), enumerate the written integer ball through \(G\)-energy four and filter by \(v^\mathsf{T}Gv=4,\ Gv/2\in\mathbb Z^4\). This gives 24 roots. One compatible four-line orbit starts at \(v=(3,-1,1,0)\), as can also be seen from \(Uv=e_1+e_3\). The halves of \(v,Jv,J^2v,J^3v\) have Gram \(I_4\), contain the input lattice at index four in their integer span, and put \(J\) in signed full-cycle form. In the finite check the root enumeration and orbit selection received only \(G,J,s\). I used the existing rational ellipsoid routine for this four-dimensional check; no new root-acquisition implementation or quantum run was used. [Exact finite-ball routine](../code/experiments/exact_gram_ball.gp)
