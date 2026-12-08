# Polynomial-bit path Grams for canonical unitary ideals and cyclic coefficient lattices

Alexander Kolpakov

Every integral symmetric Gram admits an integral unimodular tridiagonalization by Jacobi's theorem. For unimodular Grams, Newman can prescribe all off-diagonal path entries except the last to be one. The two constructions below use a known cyclotomic presentation to control the binary size of both the path basis and the marked isometry. [Newman, *Tridiagonal matrices*](https://doi.org/10.1016/0024-3795(94)90103-1) · [Duggan and Gerstein, *Unimodular embeddings*, pp. 1–2](https://www.math.ucsb.edu/sites/default/files/sitefiles/preprint/2013/Duggan-Gerstein1.17.13.pdf)

## An exact isometry on every canonical unitary unary input

Let \(n\ge2\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), and use the coefficient inner product on \(K=\mathbb Q R\). For any written fractional ideal \(I\) with \(I\bar I=R\), the deterministic part of the cyclic pencil gives an isometric ideal
\[
 I'=B/\bar B,\qquad B=\ker(R\longrightarrow\mathbb Z/q,\ X\mapsto\rho),
\]
with \(q\) odd of polynomial bit length. Explicitly, for \(J_+=I\cap R\) the pencil supplies \(b\in J_+^{-1}\), \(B=bJ_+\), and multiplication by \(b/\bar b\) transports \(I\) to \(I'\). It suffices to choose the deterministic progression eliminating the pencil's exceptional primes, including 2. The optional roughness condition requires extra sampling and factoring and is unnecessary here. A written integral unimodular unary marked Gram can first be converted to this canonical ideal by deterministic prescribed-generator recovery. All steps in this exact isometry have classical polynomial bit cost. For \(q=1\) use the standard cube. [Cyclic ideal and transport](CANONICAL_UNITARY_LOW_RANK_GRAM.md#one-ordinary-cyclic-quotient) · [Pencil](ADDITIVELY_CYCLIC_ROUGH_PENCIL.md) · [Canonical conversion](DETERMINISTIC_HALF_FIELD_FACTORS.md#recovering-the-actual-transport)

Assume \(q>1\). Take \(a\in[1,q-1]\) representing \(\rho^{-1}\bmod q\). At every \(p\mid q\), the image of \(X\) has order \(2n\), so \(\rho^2-1\) and \(n\rho^{n-1}\) are units modulo \(q\). Lift \(\rho\) to \(\widehat\rho\bmod q^2\) with \(\widehat\rho^n=-1\) by one Newton step, using integer modular inversion. Define
\[
 S=\sum_{j=0}^{n-2}a^{n-2-j}\widehat\rho^{\,j},\qquad
 t\equiv-\widehat\rho^{\,n-1}/S\pmod {q^2},\quad 0\le t<q^2 .
\]
Indeed \(S\equiv\rho^{-(n-2)}\sum_{j=0}^{n-2}\rho^{2j}=-\rho^n=1\pmod q\), since the full sum through \(n-1\) vanishes. In particular \(t\equiv\rho^{-1}\pmod q\).

The columns of the rational matrix \(C\), indexed from zero, are
\[
 e_i-ae_{i+1}\ (0\le i<n-2),\qquad q e_{n-2},\qquad
 y=q^{-1}(t a^{n-2},t a^{n-3},\ldots,t,1)^{\mathsf T}.                 \tag{1}
\]
The integral columns lie in \(B\subset I'\). To verify the fractional column, fix \(p^e\Vert q\). The polynomial \(X^n+1\) splits into distinct linear factors modulo \(p\); lift them over \(\mathbb Z_p\). Among these factors \(B\) has valuation \(e\) at the \(\rho\)-site and zero elsewhere, while \(\bar B\) has valuation \(e\) at the different \(\rho^{-1}\)-site. Thus \(qI'\) asks for valuations \(2e\) at \(\rho\), zero at \(\rho^{-1}\), and \(e\) at all remaining sites. Modulo \(q\) the numerator of \(y\) has coefficients \(\rho^{j-(n-1)}\) for all \(j\). Its geometric sum vanishes modulo \(p^e\) at every lifted root except \(\rho^{-1}\), since the corresponding denominators are units. At the lifted \(\rho\)-site the numerator evaluates to \(tS+\widehat\rho^{n-1}=0\bmod q^2\). This proves membership at each prime over \(q\); outside \(q\) the column is integral. No factors of \(q\) are used in the algorithm. Finally \(\det C=q\cdot(1/q)=1=\operatorname{covol}(I')\), so the columns form a basis.

Only consecutive columns have nonzero inner product. The integral part is bidiagonal, and \(y_i=a y_{i+1}\) for \(0\le i<n-2\). Individual column sign changes make every path edge nonpositive. For \(n=2\) the integral prefix consists only of \(qe_0\), and the argument is unchanged. The exact marked chart is \(G'=C^{\mathsf T}C,\ J'=C^{-1}J_0C\), with \(J_0\) the coefficient shift. Both matrices are integral because \(I'\) is unitary and \(R\)-stable. The basis entries have \(O(n\log(2q))\) bits including denominators. Matrix multiplication and rational inversion thus give the chart, the original-coordinate transport and every tie in classical polynomial bit time. The last chart coordinate of any physical word \(x\) is exactly \(q x_{n-1}\).

## One cyclic overlattice in fixed ring rank

Consider the Euclidean coefficient lattice \(V=\mathbb Z^{rn}+\mathbb Z u/Q\), with additive order \(Q\), where \(u_{ji}\equiv c_j\xi^i\pmod Q\) for \(1\le j\le r,\ 0\le i<n\), and \(\xi\) is invertible modulo \(Q\). The coefficients \(c_j\) may individually be nonunits. Put \(a\equiv\xi^{-1}\bmod Q\), \(1\le a<Q\); the cube case \(Q=1\) uses its standard basis.

Project to the last site of each track. The image is \(V_0=\mathbb Z^r+\mathbb Z (u_{j,n-1})_j/Q\). The kernel is the full integral prefix \(\mathbb Z^{r(n-1)}\), because the last residue of a label determines all the earlier residues on that track. Compute a basis \(z_1,\ldots,z_r\) of \(V_0\) by integer HNF after clearing \(Q\). Lift each \(z\) by \(x_{ji}=a^{n-1-i}z_j\). The fractional coordinates give the same label as \(z\), hence this is a section on the image lattice.

On each integral prefix use \(e_{ji}-ae_{j,i+1}\) for \(0\le i<n-2\), followed by \(e_{j,n-2}\). This is an integral basis of the kernel. Together with the \(r\) lifted columns it generates all of \(V\) with unique coordinates. Each lift is orthogonal to all the prefix differences. Deleting the \(r\) lift vertices leaves \(r\) disjoint obtuse paths, and only the terminal site of each path meets a lift. The Gram graph has treewidth at most \(r+1\) by attaching the lift vertices to every path bag and joining the decompositions at a bag of lifts. For \(r=1\) the whole graph is a path and can be made obtuse by changing signs. Basis, Gram, conjugated mark and inverse coordinate transport are computable with polynomially many bits. In particular the scalar powers in the lifted columns have at most \(n\log_2(2Q)\) bits.

The same-rank cyclic-cube reduction produces exactly this input with a polynomial-bit modulus. Its near-isometry and rounding argument transports a shortest word back to the original input. The present basis change is an exact isometry of the compiled Euclidean lattice. For arbitrary positive rational marked Grams of fixed ring rank, the preceding deterministic same-rank coefficient reduction pays for reaching this model. [Cyclic-cube reduction](SAME_RANK_CYCLIC_CUBE.md) · [Coefficient reduction](../../COEFFICIENT_REDUCTION.md)

## A single path for the all-input reduction

The compiler can enforce \(\gcd(u_i,Q)=1\) separately at every ordinary coordinate, in deterministic polynomial bit time at fixed ring rank. Use its notation \(D=rn\), \(d=[R^r:L]\), \(E_0=d(2D)!\), and \(W_0\) for its matrix of local generators at the primes dividing \(E_0\). Write \(e=(1,\ldots,1)\in R^r\). Modify only the generic direction and the exceptional integer used in the arithmetic progression:
\[
 T=I_r+\mathbf1\mathbf1^{\mathsf T},\qquad
 S'=(r+1)T\operatorname{diag}(X+3j)_{j=0}^{r-1}T^{-1},\qquad
 W=W_0+a E_0 d S'.
\]
Here \(S'\) is integral over \(R\). Its \(D\) complex eigenvalues are distinct. In the track Fourier decomposition a right eigenvector is a column of \(T\) tensored with a Fourier vector of the signed shift. Every ordinary coordinate of this eigenvector is nonzero, since every entry of \(T\) and every entry of the Fourier vector is nonzero. The input vector \(e\) also has nonzero component on every eigenline: \(T^{-1}\mathbf1=\mathbf1/(r+1)\) and the constant polynomial on each track evaluates to one at every embedding.

Consequently the right Krylov determinant of \(e\) and the \(D\) left Krylov determinants of the ordinary coordinate rows are all nonzero for \(S'\), by the Vandermonde determinant. Each corresponding determinant for \(W\) is a polynomial in \(a\) of degree at most \(D(D-1)/2\), with the leading coefficient given by \(E_0d S'\). Test successive integers from zero to \((D+1)D(D-1)/2\) until the product is nonzero. Multiply \(E_0\) by its absolute value to form the exceptional integer \(C_*\). Hadamard's inequality and the polynomial search range give polynomial bit length. The existing gcd partition, using \(f(j)=\det(jdI+W)/d\) at \(j=0,\ldots,D\), removes *every* prime dividing \(C_*\) without factoring. At primes over \(E_0\) one has \(p\nmid f(0)\), and every remaining prime of \(C_*\) is larger than \(2D\) and does not divide the leading coefficient of \(f\). Choose the final scale on that progression as in the original grade-separation proof.

Put \(F=tdI+W\), \(Q=|\det F|/d\) and \(u=QF^{-1}de=\pm\operatorname{adj}(F)e\). For each \(p\mid Q\), all the designated Krylov matrices are invertible modulo \(p\). Since \(e\) is cyclic and \(F\) is singular, the cokernel of \(F\bmod p\) has dimension exactly one: in that quotient all \(W^j e=(-td)^j e\). The class of \(e\) is nonzero. Hence \(\operatorname{adj}(F)e\bmod p\) is a nonzero vector in the right kernel (the kernel of the adjugate is the image of \(F\) at corank one). It is a \(-td\) eigenvector for \(W\). A zero in its \(i\)-th coordinate would annihilate it by all rows \(e_i^{\mathsf T}W^j\), contradicting left cyclicity. This holds simultaneously for all \(i,p\), proving the coordinatewise unit condition.

Order the \(D\) ordinary sites arbitrarily. Let \(a_i\in[1,Q-1]\) represent \(u_i/u_{i+1}\bmod Q\) for \(0\le i<D-1\), and let
\[
 y_{D-1}=1/Q,\qquad y_i=a_i y_{i+1}\quad(i=D-2,\ldots,0).
\]
This \(y\in V\) represents the label \(u_{D-1}^{-1}\bmod Q\). Projection to the last coordinate maps \(V\) onto \(Q^{-1}\mathbb Z\) with kernel \(\mathbb Z^{D-1}\). Use the basis
\[
 e_i-a_i e_{i+1}\ (0\le i<D-2),\qquad e_{D-2},\qquad y .          \tag{2}
\]
It is a basis by projection and its Gram is tridiagonal. Reversing the sign on \(y\) makes the entire basis obtuse. The powers and products have \(O(D\log(2Q))\) bits. Scaling the rational Gram by \(Q^2\) gives an integral positive definite path Gram; divide the reported squared grade by \(Q^2\) before the previous source-grade rounding. For its signed basis matrix \(C\), the mark is \(C^{-1}J_0C\) and the coefficient-source word is \(FCz\) on a returned path-coordinate vector \(z\). This is a same-dimension, same-marked-rank search reduction. The near-isometric stages may separate tied source minima. Exact isometry for canonical unitary unary inputs is proved separately in (1).

**Ordinary exact SVP.** The corresponding unmarked reduction runs in polynomial time even for arbitrary dimension \(D\). For an ordinary coefficient lattice \(L\subset\mathbb Z^D\) take \(W_0\) to be any global integral basis matrix of \(L\). Use \(e=\mathbf1\), \(T=I_D+\mathbf1\mathbf1^{\mathsf T}\), and \(S'=(D+1)T\operatorname{diag}(1,\ldots,D)T^{-1}\). All right and left cyclicities follow directly from the distinct diagonal entries and the displayed \(T\). At primes dividing \(E_0\), \(f(0)=\det(W_0+aE_0d S')/d\equiv\pm1\bmod p\), since the perturbation has coordinates divisible by \(E_0\) in the basis of \(L\). The same progression and near-isometry argument produces (2), using a global basis in place of the fixed-rank local basis enumeration.

For an arbitrary ordinary positive rational Gram, first clear denominators to obtain the integral Gram \(G\), and let \(B\) be a written diagonal incumbent. Compute a rationally certified approximation to a Cholesky factor \(A\) with \(A^{\mathsf T}A=G\), and round \(sA\) to an integral matrix \(A'\) with entrywise error at most one. Rational \(LDL^{\mathsf T}\) and approximations to its positive scalar square roots suffice. Take \(s\) so that \(D/(s\sqrt{\lambda_{\min}(G)})\le1/[100(B+1)]\); use \(\lambda_{\min}(G)\ge\det(G)/(D\max|G_{ij}|)^{D-1}\) to choose such an integer with polynomially many bits. Then \(\|A'x\|/s\) lies within relative error \(1/[100(B+1)]\) of \(\|Ax\|\) on all real \(x\). Integer source grades separate \(\mu\) and \(\mu+1\), so any shortest vector of \(A'\mathbb Z^D\) pulls back by \((A')^{-1}\) to an original shortest vector. Use an actual column cost of \(A'\) as the new incumbent for the next stage. This proves a dimension-preserving deterministic polynomial-time reduction from ordinary exact SVP to ordinary exact SVP on binary-encoded integral obtuse path Grams. Dimension one is immediate. The reduction makes no complexity assumption or existence claim about small exact Jacobi isometries of arbitrary input Grams.

## Numerical ranges and the scalar search

For each fixed set of final physical coordinates in the cyclic overlattice, all other physical coordinates are independently determined modulo one. Coordinatewise nearest-integer rounding therefore completes that fiber exactly, including both choices at a tie. If the final coordinates are specified modulo \(\mathbb Z^r\), they determine the common label \(k\bmod Q\); minimizing within that label gives squared cost \(\sum_{ji}\operatorname{dist}(k c_j\xi^i/Q,\mathbb Z)^2\). For the zero label the shortest nonzero word has cost one. The exact global task is the selection of the label. For (1) the extra congruence defining \(B\) must still be enforced in an integer prefix; coordinatewise rounding on its own need not complete that coset.

The binary basis bounds above do not imply short explicit lists of coordinate values. On the integral unimodular examples with \(\mu\ge\alpha n\), every path chart has coordinate radius \(\exp(\Omega_\alpha(n))\) already at the true minimum, by the separator bound at treewidth one. This bound uses the maximum of the ellipsoid radii and does not prescribe the coordinates of every winning word. [Path-width lower bound, equation (5)](NEARBY_BLOCK_FLOORS_AND_CUT_SIGNALS.md#coordinate-widths-separators-and-obtuse-bases-with-pinned-coordinates)
