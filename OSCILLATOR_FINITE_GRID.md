# Constructive finite-grid closure for the bounded Babai symbol

This proves convergence of the explicit finite Fourier Hamiltonian to the
infinite-lattice Hamiltonian, including spectral projectors at a supplied
gap. It does not prove the [candidate's](CHARACTER_OSCILLATOR.md) intermediate
transport. No enumeration of a low-energy set or of Babai cells is used by
the algorithm. This is a mathematical proof, not a Lean formalization.

Work in coordinates of an actual integer basis of \(M\), with rational
positive Gram matrix \(G\), dimension \(D\), and an integral isometry
\(J\). All input bit lengths are bounded by \(S\). Let \(T\) be the
bounded real dual-torus symbol obtained from the two rational Babai
decoders, minimum of their squared residuals, and the finite scalar-orbit
minimum (or average). Include any supplied rational overall kinetic scaling in \(T\).
Suppose \(0\le T\le L\). Let \(K\) be its Fourier multiplier on
\(\ell^2(M)\), so \(0\le K\le L\).

For a power of two \(m\), let \(K_m\) be the Fourier multiplier obtained
by sampling \(T\) on the uniform \(m^D\) dual grid. It also satisfies
\(0\le K_m\le L\). Both operators commute exactly with \(J\).

## 1. A quantitative Fourier quadrature bound

There are bounds \(H,M_1\le2^{\operatorname{poly}(S)}\) such that the
unit dual-coordinate cube is cut by at most \(H\) hyperplanes into cells
on whose interiors \(T\) is quadratic and every first coordinate
derivative has magnitude at most \(M_1\). Rational Babai tie values can
be assigned arbitrarily as long as \(0\le T\le L\). Include the
\(2D\) cube-face hyperplanes in \(H\); discard any identically equal
pair of candidate residual polynomials rather than treating the whole
cube as a boundary.

Indeed a rational nearest-plane decoder on a bounded rational input cube
has outputs of coordinate size \(2^{\operatorname{poly}(S)}\). Each
possible complete output is specified by \(D\) affine rounding strips;
there are at most \(2^{\operatorname{poly}(S)}\) possible outputs and
boundary hyperplanes, all of polynomial coefficient bit length. Within
a common cell, two candidate squared residuals have the same quadratic
part, so their equality is affine. Refining for the two decoders and
the \(2n\) scalar rotations preserves an exponential-in-polynomial
bound. Rational Gram--Schmidt and the powers of \(J\) have polynomial
bit length. These observations give explicit coarse bounds by ordinary
rational arithmetic; finding the cells is unnecessary.

In particular the bounds need not be guessed from asymptotic notation.
For each decoder, bound its reverse-recursion output coefficients by
\(Z_i=1+U_i+\sum_{j>i}|\mu_{ji}|Z_j\), where \(U_i\) bounds its
unrounded linear target coefficient on the input box. The product of
\(2\lceil Z_i\rceil+3\) bounds the output count. Multiplying this count
by the number of rounding strips, and multiplying the two output counts
for a residual-minimum boundary, bounds the number of hyperplanes.
Apply these computations to every scalar-rotated input box. The same
coefficient bounds give the gradient bound by differentiating the
residual quadratic. This computes suitable integer upper bounds
\(H,M_1\) using only polynomial-bit rational arithmetic and integer
products, without listing outputs or cells.

For integer \(k\in\mathbb Z^D\), let
\[
 \widehat T(k)=\int_{[0,1]^D}T(\xi)e^{2\pi i k\cdot\xi}\,d\xi,
 \qquad
 \widehat T_m(k)=m^{-D}\sum_{u\in\{0,\ldots,m-1\}^D}
 T(u/m)e^{2\pi i k\cdot u/m}.
\]
Then
\[
 \boxed{
 |\widehat T_m(k)-\widehat T(k)|
 \le {D M_1+2\pi L\|k\|_1+2L(D+2)H\over m}.}                \tag{1}
\]
To prove this, mark every mesh box whose closure meets a boundary
hyperplane. For each hyperplane, select a coordinate of maximal normal
coefficient. In each column of the other \(D-1\) coordinates, its
intersection spans at most \(D+2\) mesh boxes in that coordinate.
Thus the total marked-box volume is at most \((D+2)H/m\). Their
quadrature error is at most twice this volume times \(L\). Within an
unmarked box, the variation of \(T\) is at most \(DM_1/m\), and the
variation of its character factor is at most
\(2\pi\|k\|_1/m\). Summing gives (1). The bound covers grid points
on discontinuity hyperplanes, including faces of the fundamental cube.

Clipping a residual against a constant introduces a continuous clipping
boundary rather than an affine boundary. The same bound can be applied
without marking such a boundary: a minimum with a constant preserves
the within-cell Lipschitz bound. The affine-cell assertion above is
for the stated nonflat two-residual construction.

## 2. Exact identification of low position states

Fix \(E_c>0\), and put
\[
 F=\{x\in\mathbb Z^D:x^TGx\le E_c\},\qquad N=|F|.
\]
Compute an integer \(X\) satisfying
\[
 X\ge\max_i\sqrt{(G^{-1})_{ii}E_c}.
\]
Then every coordinate of every vector in \(F\) has magnitude at most
\(X\), and \(N\le(2X+1)^D\). The same coordinate bound covers its
whole scalar orbit because \(J\) preserves \(q\). Choose \(m>2X\).
Reduction modulo \(mM\) is injective on \(F\), and respects its scalar
action.

Let \(\operatorname{rep}_m\) be centered integer representatives and
define the finite potential
\[
 V_m(z)=\min_{0\le j<2n}q(\operatorname{rep}_m(J^jz)).         \tag{2}
\]
It is nonnegative, rational-valued (integer-valued when \(q\) is
integral), exactly invariant, and computable with \(2n\) energy
evaluations. Its states of value at most \(E_c\)
are exactly the embedded set \(F\), with the original potential values.
For if one representative \(x\) has energy at most \(E_c\), all its
rotates lie in \(F\) and are unwrapped. Every representative appearing
in (2) is then that same true orbit, of common energy \(q(x)\).
Consequently there are no extra finite low-potential states.

For \(x,y\in F\), the corresponding kinetic matrix entries are the
Fourier coefficients in (1), with \(k=x-y\), hence
\(\|k\|_1\le2DX\). Therefore, if \(A,A_m\) denote the restrictions
to this common finite-dimensional position space of
\[
 H=K+\alpha q,\qquad H_m=K_m+\alpha V_m,
\]
then
\[
 \|A-A_m\|\le\eta,
 \quad
 \eta=N\,{DM_1+4\pi LDX+2L(D+2)H\over m}.                    \tag{3}
\]
The elementary bound is maximum matrix-entry error times \(N\), with
no square or further cardinality factor. All statements remain valid
after restriction to a chosen scalar-character sector.

## 3. Block Schur comparison excludes spurious low eigenvalues

Let \(P_F\) denote the position cutoff. In either ambient space write
\[
 H=\begin{pmatrix}A&C\\C^*&D_h\end{pmatrix}.
\]
Positivity and the exact low-potential window imply
\[
 D_h\ge\alpha E_c,\qquad \|C\|\le L.
\]
Fix an upper spectral region \(E_*\), with
\[
 d=\alpha E_c-E_*>0,\qquad \delta=L^2/d.
\]
For every \(\operatorname{Re}z\le E_*\), the Schur self-energy obeys
\[
 \|C(D_h-z)^{-1}C^*\|\le\delta.                              \tag{4}
\]
For real \(z<E_*\), block Gaussian congruence gives the inertia
identity
\[
 N_H(z)=N_{A-C(D_h-z)^{-1}C^*}(z).
\]
Here \(N_H(z)\) counts eigenvalues strictly below \(z\). Since the
self-energy is between zero and \(\delta I\),
\[
 N_A(z)\le N_H(z)\le N_A(z+\delta).                          \tag{5}
\]
This proves absence of additional low states and comparison of ordered
eigenvalues, with at most \(\delta\) displacement from the compressed
matrix. It applies to the infinite-lattice operator too: the growing
potential gives compact resolvent and the high block is bounded below.
Combining (3) and (5), the finite and infinite ordered eigenvalues in
the guarded spectral region differ by at most \(2\delta+\eta\).
This deliberately loose bound avoids endpoint bookkeeping.

## 4. Spectral projector comparison without a rank factor

Suppose the infinite operator has a nonnegative spectral cut \(c\), with
\(c+h\le E_*\), and
\(\operatorname{dist}(c,\operatorname{spec}H)\ge h>0\). Take
\(2\delta+\eta\le h/2\). Formula (5) first transfers this gap to
the compressed and finite operators, so no finite gap is assumed.
Set \(h_0=\min(1,h/2)\). A rectangular contour with left edge
\(-h_0\), right edge \(c\), and imaginary parts \(\pm h_0\) has
length at most \(2E_*+6\), and every required resolvent has norm at
most \(1/h_0\).

The block resolvent identity and (4) bound each compressed-resolvent
difference by \(\delta/h_0^2\); (3) bounds the difference of the two
compressed matrices' resolvents by \(\eta/h_0^2\). Contour integration
therefore bounds the combined compressed-projector difference by
\[
 {E_*+3\over\pi h_0^2}(2\delta+\eta).                        \tag{6}
\]
For the full low-band projector \(P\), its high-position component
satisfies the Sylvester equation with lower band edge gap at least
\(d\), giving \(\|(1-P_F)P\|\le L/d\). Thus replacing it by its
position compression costs at most \(2L/d\). Place the two high-position
spaces in an orthogonal direct sum while identifying their common
\(F\)-space. The finite and infinite spectral projectors then obey
\[
 \boxed{
 \|P_{\infty}-P_m\|
 \le {4L\over d}
 +{E_*+3\over\pi h_0^2}(2L^2/d+\eta).}                       \tag{7}
\]
No band-rank factor occurs. In particular a bound below one implies
the two spectral projectors have equal finite rank.

The cutoff needed for projector accuracy depends on \(E_*\) and the
gap \(h\), as well as \(L\) and the requested error. Eigenvalue
accuracy alone needs only (4). At a warm endpoint with polynomial
\(E_*,L,h^{-1}\), one may choose
\(E_c=\operatorname{poly}(D,\varepsilon^{-1})/\alpha\) and then
choose \(\eta\) polynomially small. Quasipolynomial accuracy budgets
give \(E_c=\operatorname{QP}(D)B\) when
\(\alpha^{-1}=\operatorname{poly}(D)B\).

## 5. One fixed grid for a whole assumed-gapped path

Suppose \(0<\varepsilon\le1\), \(\alpha\in[\alpha_0,\alpha_1]\), with \(\alpha_0>0\), and
the same bottom-\(k\) infinite band has gap at least \(0<g\le1\).
Suppose also its trial-state upper bound is
\(E_k(H_\alpha)\le\alpha B+L\). Set
\[
 E_*(\alpha)=\alpha B+L+1,\qquad
 h=g/2,\quad h_0=g/4,\qquad
 Z=B+(L+4)/\alpha_0.
\]
Take \(E_c=B+CZ\), where, for example,
\(C\ge128(1+L)^2/(\varepsilon h_0^2)\), and take the common
compression error to satisfy
\[
 \eta\le\min\left\{g/16,
 {\varepsilon\pi h_0^2\over4(\alpha_1B+L+4)}\right\}.
\]
Increasing these coarse guards if necessary ensures all hypotheses
of (7), uniformly in \(\alpha\). Indeed
\[
 d(\alpha)\ge\alpha CZ/2,\qquad
 {E_*(\alpha)+3\over d(\alpha)}\le2/C,
\]
so the Schur and high-position terms are uniformly small. The
\(\eta\) choice handles the remaining contour term. Thus a single
finite grid transfers the band rank, an external gap at least
\(g/2\), and projector accuracy \(\varepsilon\) throughout the
whole interval. The moving spectral cut can be chosen for analysis
inside the known gap; it is never computed by the simulation.
There is no union bound or enumeration over values of \(\alpha\).

If \(L,g^{-1},\varepsilon^{-1}\) are quasipolynomial in \(D\),
\(\alpha_0^{-1}=\operatorname{poly}(D)B\), and
\(\alpha_1\) has polynomial bit length, then
\(E_c=\operatorname{QP}(D)B\), while \(\log\eta^{-1}\) is still
polynomial in the full input length and the precision bits.

## 6. Register size, rather than enumeration cost

The bounds on \(X,N,H,M_1\) imply that a power of two \(m\) satisfying
the guard and (3), with any specified polynomial-bit target \(\eta\),
has
\[
 \log m=\operatorname{poly}(S,\log E_c,\log\eta^{-1}).
\]
Neither the \(m^D\) grid nor the \(N\) low position states is listed.
The register uses \(D\log m\) qubits; Fourier transforms, rational
Babai evaluation and the finite-orbit potential use polynomial-bit
arithmetic. Quantitative eigenvalue/projector convergence is therefore
compatible with polynomial register and circuit-description size.
The separate time-evolution and transport-gap bounds remain necessary.
