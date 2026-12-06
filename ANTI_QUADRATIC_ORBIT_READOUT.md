# Read a short word from two quadratic frequency bands

The preparation step can use an intersection of separately priced quadratic spans. A bound on their common dimension suffices to list the covered words, even when the first-shell count and the full joint histogram are unavailable. The spans must cover the same word or its signed rotations.

## The measured space

Let \(n=2m\ge4\) be dyadic, with the standard signed coefficient shift \(J\), so \(J^n=-I\). Write \(\mathcal T(M)=JMJ^{\mathsf T}\) for its action on rational symmetric matrices. For an integral word \(x\) define
\[
A(x)=(I-\mathcal T^m)(xx^{\mathsf T}).
\]

Suppose a written rational space \(W\subseteq\ker(\mathcal T^m+I)\) is invariant under \(\mathcal T\) and contains \(A(f)\) for a nonzero word \(f\) of energy at most \(B\). The polynomial \(Z^m+1\) is irreducible, so \(\dim_{\mathbb Q}W=\ell m\) for an integer \(\ell\). The readout below finds every covered integral word of energy at most \(B\) in \((n(1+\sqrt B))^{O(\ell)}\) arithmetic operations, with polynomial bit cost in the expanded computation and the written input. The native prime and the original energy can then be checked on the actual words. The bound is quasipolynomial for polynomial \(B\) and polylogarithmic \(\ell\).

Each relaxed window may give its own \(W_i\) by taking the span of the anti-squares of its words and their rotations. If each window meets one common orbit, \(W=\bigcap_i W_i\) retains it. A deterministic additive path graph prices the quadratic span by propagating bases of the augmented rows \((1,x,xx^{\mathsf T})\). Under a fixed next digit these rows transform linearly, so retaining an actual representative for each independent row preserves the final span. A priced positive semidefinite majorant on the rotated anti-square Gram also supplies exact equations. For an integral test row \(v\), a certified upper bound strictly below one for \(\sum_j(v\cdot A(J^j f))^2\) implies that all the integers in that sum vanish.

## Two bands recover the embeddings

Set \(K=\mathbb Q(\zeta_{2n})\) and choose \(\zeta=\zeta_{2n}\) with \(i=\zeta^m\). A matrix in the anti-space has the form
\[
\begin{pmatrix}M&N\\N&-M\end{pmatrix},\qquad M=M^{\mathsf T},\quad N=N^{\mathsf T}.
\]
Map it first to \(M+iN\) and then apply the congruence \(C\mapsto VCV^{\mathsf T}\), where \(V_{jk}=(\zeta^{1+4j})^k\) for \(0\le j,k<m\). On \(A(f)\) the image is \(uu^{\mathsf T}\), with \(u_j=f(\zeta^{1+4j})\). Indeed \(M+iN=zz^{\mathsf T}\), where \(z_k=f_k+i f_{k+m}\). Every \(u_j\) is nonzero by irreducibility of \(X^n+1\).

On these complex coefficient coordinates \(J\) is multiplication by \(X\) modulo \(X^m-i\). The transformed action multiplies entry \((j,k)\) by \(\zeta^{2+4(j+k)}\), with a distinct eigenvalue for each band \(j+k\bmod m\). This identity extends linearly from anti-squares since they span the anti-space. The \(m\) eigenspaces of \(\mathcal T\) on \(W\otimes K\) each have dimension \(\ell\). Thus the two arrays
\[
p_j=u_j u_{-j},\qquad q_j=u_j u_{1-j}
\]
each belong to a computable \(K\)-linear space of dimension at most \(\ell\). Index arithmetic in these arrays is modulo \(m\). Obtain bases by applying the two coordinate projections to a written basis of \(W\). For \(0\le k<m-1\),
\[
\frac{u_{k+1}}{u_k}=\frac{q_{-k}}{p_{-k}}.
\]

Give the two arrays at most \(2\ell\) linear parameters and include \(u_0\) as a scale parameter. The recurrence and the inverse of \(V\) express \(z\) as rational functions of these controls with a common denominator of degree \(O(m)\). Add a separate copy of the controls to express the same functions with conjugated coefficients. At the true controls take this second copy to be their complex conjugates. Then \((z+\bar z)/2\) and \((z-\bar z)/(2i)\) give the ordinary coefficient vectors, using at most \(4\ell+2\) controls altogether. A product of the two denominators gives one common denominator \(D\), nonzero at each true control tuple.

Write the physical coordinates as \(N_j/D\). For an integer digit \(a\) in the alphabet \(\mathcal A=[-\lfloor\sqrt B\rfloor,\lfloor\sqrt B\rfloor]\cap\mathbb Z\), use the polynomial \(\prod_{b\in\mathcal A\setminus\{a\}}(N_j-bD)\). Multiply these indicators along a digit prefix. At the controls of a covered word its own prefix polynomial is nonzero and every other prefix polynomial of that length vanishes. Keep a basis of these polynomials at every depth, with each basis vector represented by its original prefix. The correct prefix is never dependent on the other rows. The degree through all \(n\) positions is \(O(nm(1+\sqrt B))\). The monomial dimension in \(4\ell+2\) controls bounds the number of retained prefixes. This supplies the stated complexity with exact cyclotomic arithmetic. Check surplus outputs in the original coordinates.

## Exact two-dimensional readout at multiplicity one

If \(\ell=1\), the \(m\) matrices \(A(J^j f)\), \(0\le j<m\), are a basis already. For \(F=[f,Jf,\ldots,J^{n-1}f]\), which is invertible, every element of \(W\) is
\[
F\operatorname{diag}(a_0,\ldots,a_{m-1},-a_0,\ldots,-a_{m-1})F^{\mathsf T}.
\]

Choose an invertible member \(A\) on the moment curve of a rational basis of \(W\). Its determinant is a nonzero polynomial of degree at most \(n(m-1)\). Next choose \(C\) on the same curve so that \(CA^{-1}\) has \(m\) distinct eigenvalues of multiplicity two. The product of the pairwise differences of the \(m\) diagonal ratios is a nonzero polynomial of degree at most \(\binom m2(m-1)\). Hence polynomially many integer trials suffice for both steps. The rational eigenspaces are the planes \(\operatorname{span}(J^j f,J^{j+m}f)\). Saturate each plane in the original native lattice and solve exact two-dimensional SVP there. With a covered minimum, the smallest returned energy is the true minimum. This variant avoids the coefficient alphabet and is polynomial in the bit height of the written space.

Another sufficient condition uses a larger invariant quadratic span \(U\supseteq\operatorname{span}\{(J^j f)(J^j f)^{\mathsf T}\}\). If \(\dim U<n+m\), its quotient by that \(n\)-dimensional orbit span has dimension below \(m\) and cannot contain another copy of the irreducible anti-action. Applying \(I-\mathcal T^m\) therefore gives the multiplicity-one space even if the other frequency bands remain unresolved.

## Finite replay

Run the following with python-flint.

    python3 experiments/anti_quadratic_orbit_readout.py

At \(n=8,p=113,\omega=35\), the input LLL cap is five. The replay fixes the chart \(x_0=1\) and uses auxiliary moduli 131 and 193 selected in an exploratory search on this fixture. It builds the two degree-two transfers separately and compares all nonempty carry bins through the cap. At raw target \(-113\), each tape reports three records. Their rotated anti-spans each have dimension 12, and the intersection has dimension four. The reconstructed four planes give an original energy-five word. The transfers use 3,600 augmented-row updates and compare five nonempty bins. An independent half-ball join checks the original minimum.

The open step is an input-wide bound on the multiplicity of the measured intersection, or a different priced cut when it stays large. The replay tests the readout for a pair of auxiliary masks that succeeds on this fixture.
