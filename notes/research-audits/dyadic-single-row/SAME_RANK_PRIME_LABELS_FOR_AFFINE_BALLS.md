# One split-prime label for every word in a bounded affine ball

Identify a marked module with \(\mathbf Z^D\) by its written ordinary basis. Here \(D=rn\), \(r\) is fixed and \(n\ge2\) is dyadic. The mark \(J\) is an integral isometry of a positive rational Gram and realizes multiplication by a primitive \(2n\)-th root. Clear the Gram denominator to obtain \(G_0\). Given a positive integer \(d\), put \(\Gamma=d^2G_0\). The grades \(q_t(x)=(x-t)^\top\Gamma(x-t)\) are integers for \(x\in\mathbf Z^D\) and \(t\in d^{-1}\mathbf Z^D\).

Given an integer cap \(B\ge1\), one expected classical polynomial-bit calculation at fixed \(r\) supplies a split prime \(p\), a primitive \(2n\)-th root \(a\bmod p\), and \(r\) nonzero track multipliers \(c_i\). Form the column \(u\) with entries \(u_{ij}=c_i a^j\bmod p\), \(0\le j<n\). The same data work for **every** target of the stated denominator. Compute an ordinary integer shift \(m=m(t)\) in deterministic polynomial bit time. For a common scale \(T^2\), the labels in
\[
 \left\{b\in\mathbf F_p:\quad T^2 F_m(b)\le B+\tfrac12\right\},\qquad
 F_m(b)=p^{-2}\sum_{i,j}[b u_{ij}-m_{ij}]_p^2
 \tag{1}
\]
are in bijection with the entire original affine ball \(q_t(x)\le B\). Brackets denote centered integer residues. Both maps have polynomial bit cost. Rounding \(T^2 F_m(b)\) to the nearest integer recovers the exact source grade on the ball, including all ties.

The homogeneous prime cyclic quotient previously used \(2r\) tracks. The earlier deterministic same-rank cyclic quotient used an odd order. The constructive ingredient here is the metric sandwich in the newer same-rank split-prime hyperplane theorem. Apply it to the dual and set its accuracy from the primal grade gap. [Prime cyclic quotient](PRIME_CANONICAL_FIRST_MINIMUM.md) · [Same-rank cyclic quotient](SAME_RANK_CYCLIC_CUBE.md) · [Same-rank Euclidean split-prime reduction, equation (4)](SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md)

## Transposing the metric approximation

Use the dual ordinary basis, Gram \(\Gamma^{-1}\), and contragredient mark \(J^{-\top}\). This is an integral isometry with the required cyclotomic minimal polynomial. The split-prime construction supplies an ordinary basis map \(A\) from \(\mathbf Z^D\) onto \(H=\{z\in\mathbf Z^D:u^\top z=0\bmod p\}\). Compose its maps back to the written dual basis. Thus \(|\det A|=p\), including for nonfree marked modules. Its Gram sandwich makes \(A^\top A\) relatively close to a scalar multiple of \(\Gamma^{-1}\). Clearing a denominator in its input only changes that scalar. The proof of the sandwich permits relative error as small as a specified inverse binary integer by increasing its precision and lower prime cutoff.

Put \(L=A^{-\top}\), \(T=(p^2\det\Gamma)^{1/(2D)}\), and \(\eta=1/[100(B+1)]\). Inverting the sandwich and normalizing by its determinant gives
\[
 (1-\eta)v^\top\Gamma v\le T^2\|Lv\|^2\le(1+\eta)v^\top\Gamma v
 \qquad(v\in\mathbf R^D). \tag{2}
\]
Indeed the geometric mean of the eigenvalues of \(\Gamma^{1/2}A^\top A\Gamma^{1/2}\) is \(T^2\). Asking for relative error \(\eta/8\) before determinant normalization suffices. Require also
\[
 T\ge8\sqrt{B+1},\qquad T\sqrt D/(2p)\le1/(100\sqrt{B+1}). \tag{3}
\]
These are lower bounds on \(p\), since \(T=p^{1/D}(\det\Gamma)^{1/(2D)}\) and \(D\ge2\). Their logarithms are polynomial in the original bit size, including \(\log d,\log(B+1)\). The same sampler accommodates them. Compare \(T^2\) times a rational score to rational thresholds by raising to the \(D\)-th power.

For the ordinary dot product, \(L\mathbf Z^D=H^\#=\mathbf Z^D+\mathbf Z u/p\). Pairing with \(H\) proves containment of the right side. Its index over the cube is \(p\), giving equality. This calculation takes place entirely in ordinary basis coordinates.

## Rounding the target and recovering all grades

Round \(pLt\) componentwise to \(m\) and set \(t'=m/p\). By (3), \(T\|Lt-t'\|\le1/(100\sqrt{B+1})\). For every \(x\in\mathbf Z^D\), (2) and the triangle inequality bound \(T\|Lx-t'\|\) between
\[
 \sqrt{(1-\eta)q_t(x)}-\frac{1}{100\sqrt{B+1}}
 \quad\hbox{and}\quad
 \sqrt{(1+\eta)q_t(x)}+\frac{1}{100\sqrt{B+1}}.
\]
For \(0\le q_t(x)\le B+1\) the square differs from \(q_t(x)\) by less than \(1/8\), using zero as the lower bound when necessary. For \(q_t(x)\ge B+1\), monotonicity of the positive lower bound gives squared cost greater than \(B+1/2\).

Within a given label the unique point closest to \(t'\) is \(y_b=(m+[bu-m]_p)/p\in H^\#\). The odd prime avoids half-integer ties. Any point satisfying the transformed cutoff has distance less than \(1/2\) from \(t'\) by (3), hence is this unique representative. Decode \(x=A^\top y_b\). In the other direction \(pLx\bmod p=bu\bmod p\), and any unit tap recovers \(b\). These maps prove (1). Retain the full shift \(m\) for decoding even though the score uses only its residues.

Taking \(B\ge\max(1,\lceil\sum_{i,j}|\Gamma_{ij}|/4\rceil)\) covers at least one closest word for **every** target by rounding the original basis coordinates to integers. Thus a single compiled lattice also serves arbitrarily many exact closest-vector queries of the given denominator. For homogeneous shortest-vector search take \(t=0\), use a nonzero source incumbent and delete label zero. The other representatives of its integral coset have squared scaled cost at least \(T^2>B+1/2\). Minimizing the score over the remaining labels returns a shortest word. The threshold preserves the full original shell even when the prime score orders source ties differently.

Evaluation at a named label costs polynomial time in the written height. The outstanding algorithmic step is to locate a minimizing label, or detect that a capped label set is empty, at binary prime height.

## A finite check of the transpose and grid rounding

Take \(n=2,r=1,d=6,B=80\), \(U=\left(\begin{smallmatrix}1&2\\0&1\end{smallmatrix}\right)\), \(G_0=U^\top U\), \(k=4006\), \(p=k^2+1=16048037\), and \(C=\left(\begin{smallmatrix}k&-1\\1&k\end{smallmatrix}\right)\). Here \(A=CU^{-\top}\), \(L=CU/p\), \(u=(1,-k)\) and \(T^2=36p\). Use targets \(t=(s,j)/6\) for \(s\in\{-5,-3,0,1,3,8,99\}\) and \(j\in\{-3,-1,0,3,29\}\). The shift is \(m=\lfloor CUt+\tfrac12\rfloor\) coordinatewise. Checking all integers \(e=b-m_1\bmod p\) with \(|e|\le\lfloor\sqrt{(B+1/2)p/36}\rfloor\) exhausts every possible label in (1). Compare with direct enumeration of integer \(Ux\) in the original disk \(36\|Ux-Ut\|^2\le80\). The two enumerations gave identical words and rounded grades on all 35 targets, with 228 word-target pairs and a largest closest-word tie of four.
