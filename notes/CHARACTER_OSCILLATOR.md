# A two-Babai character oscillator for the primitive problem

This is an explicit quantum candidate on the original lattice point labels.
Its warm band, finite encoding, simulation, and conditional transport
estimates have proofs. A uniform theorem transporting sufficient mass to
short points for this particular kinetic symbol remains open. These are
mathematical proofs; no Lean formalization of this candidate is claimed.

## 1. The actual module and finite character sector

Start from the promised primitive problem
\[
C=\delta+K_0,\qquad K_0=(1-J)L,\qquad
\lambda_1(K_0)^2>B,\qquad q(x)=x^TGx,
\]
with integral \(G\), integral isometry \(J\), \(J^n=-I\), and fixed ring
rank. Take \(B\) to be an integer, flooring the original threshold first.
Apply the exact cutoff and affine intersection in
[TOTAL_COOLING_BOUND.md](TOTAL_COOLING_BOUND.md). Replace \(K_0\) by its
intersection with the cutoff, and \(\delta\) by the computed representative;
then set
\[
M=K_0+\mathbb Z\delta.
\]
Here \(K_0\) denotes the restricted original kernel; it must not be
identified with \((1-J)M\). In a supplied integer basis, \(M\) remains an
integral module of ring degree \(n\), including nonfree modules. Write its
dimension as \(D=rn\). On YES instances,
\[
B/2<\mu:=\lambda_1(M)^2\le B,
\]
and every nonzero \(x\in M\) with \(q(x)\le B\) belongs to \(C\).
The proved preprocessing supplies bases satisfying
\[
\max_i\|b_i\|\le R:=32D^2\sqrt B,\qquad
\max_i\|c_i\|\le R_*:=32D^3/\sqrt B,
\tag{1}
\]
where \(b_i\) is a basis of \(M\) and \(c_i\) a separate basis of \(M^*\).

Encode \(X=M/mM\) with \(m=2^h\), using \(Dh\) qubits. The permutation
\(U_J|z\rangle=|Jz\bmod m\rangle\) is exact. Fix a primitive character
\(\chi(J)=e^{\pi i/n}\). Its sector excludes the zero label and every
orbit shorter than \(2n\). Short physical orbits are regular once the
guard below is imposed; regularity of every nonzero finite label is not
assumed for this power-of-two quotient.

For centered coordinate representatives \(r_m(z)\), define the INTEGER
potential
\[
V_m(z)=\min_{0\le a<2n}q(r_m(J^az)).
\tag{2}
\]
It is exactly invariant and costs \(2n\) energy evaluations. If \(V_m(z)\le B\),
the minimizing representative is an actual short lattice point.
Choose \(m\) so all points of energy at most a specified \(E_c\), together
with their rotations, are unwrapped. An explicit guard is
\[
m>2\max_i\sqrt{E_c(G^{-1})_{ii}}.
\tag{3}
\]
Then finite potential states below \(E_c\) are exactly the original points
below \(E_c\), with their original energies. Indeed one short
representative forces all its rotations to be unwrapped and consistent.
Consequently the minimum of \(V_m\) in the \(\chi\) sector equals \(\mu\)
whenever \(\mu\le B\le E_c\). No closest-vector oracle occurs in (2).

## 2. The actual two-Babai kinetic symbol

Work on the physical dual torus \(\mathbb T=M_{\mathbb R}^*/M^*\).
Use two bases of \(M^*\): the short basis \(c_i\) from (1), and the
reversed reciprocal basis of \(b_i\). The latter has every Gram--Schmidt
length at least \(1/R\). Include all \(2n\) scalar rotations of both
bases, at most \(N_c=4n\) charts. For a chart basis \(A_j\), let
\[
v_j(\xi)=\operatorname{Babai}_{A_j}(\xi),\qquad
T(\xi)=\min_j\|\xi-v_j(\xi)\|^2.
\tag{4}
\]
Use consistent half-open nearest-plane boxes, including at ties.
Rotating the complete chart collection permutes it, so (4) is exactly
\(J\)-invariant. It is periodic without any centered-frequency surrogate.

The short dual basis bounds its whole Babai box; the reciprocal primal
basis supplies a safe origin ball. Since
\(\lambda_1(M^*)\ge1/R\), one obtains
\[
T\ge\operatorname{dist}(\xi,M^*)^2,\qquad
T(\xi)=\|\xi\|^2\quad(\|\xi\|<a),\qquad
0\le BT\le L:=256D^7,
\quad a=\frac1{128D^2\sqrt B}.
\tag{5}
\]
The local equality holds because one decoder returns zero and no other
lattice point is closer there. No clipping is used.

There is additional cell geometry. A nearest-plane cell is
\[
v+P_j,\qquad P_j=\sum_i[-1/2,1/2)\,a_{j,i}^*,
\]
an orthogonal convex fundamental box. If \(j\) wins at \(\xi\), then
\[
T(v_j(\xi)+t(\xi-v_j(\xi)))\le t^2T(\xi)
\quad(0\le t\le1).
\tag{6}
\]
Therefore each sublevel on the torus is the union of at most \(4n\)
projections of convex sets \(P_j\cap\{\|\xi\|^2\le u\}\), all containing
zero. This is stronger than coercivity. It does not supply a volume-overlap
or spectral-gap estimate between charts.

There is, however, an overlap-free inequality for odd functions. Let
\(\Omega_u=\{T\le u\}\). Every lifted convex chart is centrally symmetric
up to null boundaries, so an odd periodic \(f\) has mean zero on each.
The convex-domain
[Payne--Weinberger inequality, Theorem 1.1 at \(p=2\)](https://arxiv.org/pdf/1110.2960)
and chart multiplicity at most \(N_c\) give
\[
\int_{\Omega_u}|f|^2\le
\frac{4N_cu}{\pi^2}\int_{\Omega_u}|\nabla f|^2.
\]
For normalized odd \(f\), put
\(A=\int|\nabla f|^2/(4\pi^2)\) and \(W=\int T|f|^2\).
The sublevel estimate says \(F(u):=\int_{\Omega_u}|f|^2\le16N_cAu\).
Layer cake, integrated up to \(1/(16N_cA)\), gives
\[
AW\ge\frac1{32N_c},\qquad
B W+\alpha A\ge\frac{\sqrt{B\alpha}}{2\sqrt{2N_c}}.
\tag{6a}
\]
This is an actual continuum spectral lower bound, not an external
character-band gap. See
[OSCILLATOR_CELL_COERCIVITY.md](OSCILLATOR_CELL_COERCIVITY.md);
finite transfer uses the separate grid theorem.

Sample (4) on the dual Fourier grid of \(X\), and let
\[
K_m=F_m^\dagger\operatorname{diag}(BT)F_m,\qquad
H_\alpha=K_m+\alpha V_m,\qquad0\le K_m\le L.
\tag{7}
\]
QFT, rational Babai evaluation, a controlled rotation, and uncomputation
give a block encoding normalized by \(L\). The construction mixes
exponentially many radial orbits and preserves the exact character sector.

## 3. The warm band and finite closure

On the continuous dual torus, the corresponding operator is
\[
H_\alpha^{\mathbb T}
=BT-\frac{\alpha}{4\pi^2}\Delta.
\tag{8}
\]
The local quadratic model has first primitive-character level of
multiplicity \(r\), energy
\((D+2)\sqrt{\alpha B}/(2\pi)\), and next such level at
\((D+6)\sqrt{\alpha B}/(2\pi)\).

[OSCILLATOR_WARM_BAND.md](OSCILLATOR_WARM_BAND.md) proves the actual torus
comparison by radial IMS localization and min--max. It applies whenever
\[
\sqrt{B/\alpha_0}\,a^2\ge(D+6)^2;
\]
one may choose \(\alpha_0^{-1}=B\,\operatorname{poly}(D)\).
It proves exactly \(r\) warm eigenvalues and an inverse-polynomial gap,
and quantitatively compares their projector with cutoff first-Hermite
states. It uses (5), not a globally quadratic or smooth symbol.

These states are constructible: prepare a broad coherent Gaussian on \(M\)
and multiply its amplitude by a chosen \(\chi\)-linear covector on an
invariant energy cap. The ideal primal profile is
\(\ell_\chi(x)\exp[-\pi\sqrt{\alpha_0/B}\,q(x)]\).
Poisson covariance and Gaussian tails give
inverse-polynomial acceptance. Choosing the \(r\) modes, or their uniform
mixture, requires no unknown theta normalization.

[OSCILLATOR_FINITE_GRID.md](OSCILLATOR_FINITE_GRID.md) supplies the separate
finite-grid proof. Babai boundaries and residual-minimum boundaries are
affine on common rounding cells. Computable coarse hyperplane and
derivative bounds control Fourier quadrature. A low-position cutoff,
Schur complements, and a high-position Sylvester estimate exclude
spurious low states and compare spectral projectors without a rank factor.
The grid has polynomial register size; neither grid points nor low-energy
points are enumerated. Warm-band closure is unconditional under (5);
transferring a proposed whole-path band estimate remains conditional on
that estimate.

## 4. Height-independent conditional adiabatic transport

Put \(s=\log\alpha\), so \(H(s)=K_m+e^sV_m\). For a lowest spectral
band projector \(P(s)\) separated externally by \(g>0\),
\[
H'=H-K_m,\qquad
[H,P']=[K_m,P],\qquad
[H,P'']=2[K_m,P']-[K_m,P].
\tag{9}
\]
Sylvester inversion gives
\[
\|P'\|\le L/g,\qquad \|P''\|\le L/g+6L^2/g^2.
\]
For \(U'=-i\tau HU\), the explicit Kato comparison over length
\(\ell\) has error at most
\[
\frac{2L/g^2+\ell(2L/g^2+9L^2/g^3)}{\tau}.
\tag{10}
\]
There is no dependence on band rank, band width, or \(\|V_m\|\).
[OSCILLATOR_TRANSPORT.md](OSCILLATOR_TRANSPORT.md) proves these identities
and the integration-by-parts estimate. Potential interaction-picture
simulation uses the primary
[Low--Wiebe truncated-Dyson construction](https://arxiv.org/abs/1805.00675);
large potential values enter time-register precision logarithmically.
Thus an appropriate quantitative transport theorem would have
quasipolynomial total cost without a postselection product.

## 5. Endpoint and the precise remaining theorem

In the character sector \(V_m\ge\mu\). A minimum-orbit character state
has energy at most \(\alpha\mu+L\); therefore a sector ground state obeys
\[
\Pr[V_m>B]\le \frac{L}{\alpha(B+1-\mu)}\le L/\alpha.
\tag{11}
\]
Thus \(\alpha_f\ge8L\) gives constant short-point mass. The logarithmic
span from \(\alpha_0\) depends on \(B\) through \(\log B\), so it is
polynomial in full input length. Measurement followed by (2) recovers a valid point of the
original primitive class.

Equation (11) is not a transport theorem. An arbitrary pure warm mode
need not become the ground state. Nor may one assume a uniform gap above
a fixed band rank: the endpoint minimum-orbit multiplicity can exceed
\(r\), while a fixed endpoint-rank cut can split a degenerate warm Hermite
level. Harmless gaps inside the final good region should not be charged
as decoding failures.

The open concrete target is to construct and analyze an explicit
quasipolynomial-time schedule for the actual Hamiltonian (7), starting
from its prepared warm character band, whose final measured short mass
is at least inverse quasipolynomial in the full input length. A
state-sensitive or controlled merging-band argument may suffice; no
ground-gap assertion is made. The particular chart geometry (6) is
available, but no exponentially small chart overlap is treated as cheap.
Countermodels with a clipped flat plateau do not satisfy this geometry
and do not settle this candidate. No general exact-SVP algorithm is yet
claimed.

Any completed solver must retain uniform call, register and evolution
budgets on NO and unpromised inputs. The displayed basis-length bounds
can be checked before constructing the path; failure may return an
algorithmic failure flag. Every measured answer is checked for original
coset membership and exact energy. Such checks ensure sound answers;
they do not replace the missing YES-instance transport bound.
