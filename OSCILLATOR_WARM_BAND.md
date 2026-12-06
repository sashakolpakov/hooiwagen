# A quantitative warm character band from a locally quadratic kinetic symbol

This proves an actual spectral comparison on the dual torus. It does not
prove the subsequent cooling/transport bound. The
[finite-grid comparison](OSCILLATOR_FINITE_GRID.md) transfers this isolated
initial band to the [explicit candidate](CHARACTER_OSCILLATOR.md).
A globally flat clipped symbol is unnecessary. This is a mathematical
proof, not a Lean formalization.

## The torus theorem

Let `M` be a lattice in a `D`-dimensional Euclidean space, with a cyclotomic
isometry `J`, `J^n=-I`, and ring rank `r=D/n`. Fix a primitive character
`chi` of `J`. Work on the dual torus `V*/M*`, and choose `a` strictly below
its injectivity radius. Assume the bounded measurable, `J`-invariant symbol
`T` satisfies

\[
T(\xi)=\|\xi\|^2\quad(\|\xi\|<a),\qquad
T(\xi)\ge a^2\quad(\operatorname{dist}(\xi,M^*)\ge a).
\tag{1}
\]

The first formula uses the embedded ball about zero; in particular `T>=0`
everywhere. Define the self-adjoint operator by its closed quadratic form

\[
H_\lambda=-\frac{\Delta}{4\pi^2}+\lambda T,
\qquad c=\sqrt\lambda\,a^2,
\qquad\omega=\frac{\sqrt\lambda}{2\pi}.
\]

If `D>=2` and `c >= (D+6)^2`, then in the `chi` sector:

* exactly `r` eigenvalues lie below `E_cut=(D+4)omega`;
* those eigenvalues are at most `E_1+3/a^2`, where `E_1=(D+2)omega`;
* the gap above this whole band exceeds
  `sqrt(lambda)/pi - 3/a^2 > 0`.

Here and below eigenvalues are counted with multiplicity. The comparison
uses only (1), not a bound on the global supremum of `T`.

The Euclidean comparison oscillator is

\[
H^{\mathbb R}_\lambda=-\frac{\Delta}{4\pi^2}+\lambda\|\xi\|^2.
\]

Its first primitive-character level has dimension `r` and energy
`E_1=(D+2)omega`. Its next such level has energy `E_3=(D+6)omega`:
Hermite degree one contains `r` copies of the character, degree two has
even antipodal parity, and degree three contains the character again.

## A radial IMS partition with explicit constants

Write `u=||xi||`. Set `theta=0` for `u<=a/2`, `theta=pi/2` for
`u>=3a/4`, and in between put

\[
s=4u/a-2,\qquad
\theta(u)=\frac\pi2(3s^2-2s^3),\qquad
\eta=\cos\theta,\quad\zeta=\sin\theta.
\]

Then `eta^2+zeta^2=1`, both multipliers preserve the character, and

\[
|\theta'|\le3\pi/a,\quad
|\nabla\eta|^2+|\nabla\zeta|^2\le9\pi^2/a^2.
\]

Thus the IMS error for the kinetic coefficient `1/(4pi^2)` is at most
`9/(4a^2)`. Also

\[
|\nabla\eta|\le3\pi/a,\qquad
|\Delta\eta|\le(240+19D)/a^2.
\tag{2}
\]

The radial cutoff is `C^1` and piecewise `C^2`, with bounded weak second
derivatives; this suffices both for the quadratic-form IMS identity and the
residual estimate below. The cutoffs are radial on the embedded ball, and
`eta` is extended by zero beyond it.

For a normalized vector of energy at most `E`, (1) gives

\[
\|\eta\psi\|^2\ge1-\frac{4E}{\lambda a^2}.
\tag{3}
\]

Indeed `T>=a^2/4` outside the ball `a/2`. Since `eta` is supported where
the potential is exactly quadratic, extend `eta psi` by zero to Euclidean
space. IMS and nonnegativity of the other localized energy imply

\[
\langle\eta\psi,H^{\mathbb R}_\lambda\eta\psi\rangle
\le E+\frac9{4a^2}.
\tag{4}
\]

## At most r low torus eigenvalues

Apply (3)--(4) to the entire torus spectral subspace of energies at most
`E_cut`. Multiplication by `eta` is injective on this subspace, and every
nonzero image vector has Rayleigh quotient at most

\[
\frac{E_{\rm cut}+9/(4a^2)}{1-4E_{\rm cut}/(\lambda a^2)}.
\tag{5}
\]

This is strictly below `E_3` whenever

\[
c>\frac{9\pi}4+\frac{(D+6)(D+4)}\pi.
\tag{6}
\]

Our condition `c >= (D+6)^2` implies (6), and also positivity of the
denominator in (5). Euclidean min-max in the character sector now bounds
the torus spectral-subspace dimension by `r`.

## At least r low torus eigenvalues

Let `phi` be any normalized vector in the Euclidean first character level.
The radial distribution under `|phi|^2` has

\[
\mathbb E_\phi\|\xi\|^2=\frac{D+2}{4\pi\sqrt\lambda}.
\]

Thus `sigma=||eta phi||^2` is at least `1-delta`, where

\[
\delta=\frac{D+2}{\pi c}<\frac14.
\tag{7}
\]

The eigenfunction multiplication identity gives

\[
\langle\eta\phi,H_\lambda\eta\phi\rangle
=E_1\|\eta\phi\|^2+
\frac1{4\pi^2}\int|\nabla\eta|^2|\phi|^2.
\]

Consequently every vector in the `r`-dimensional cutoff trial space has
Rayleigh quotient at most

\[
E_1+\frac9{4a^2(1-\delta)}\le E_1+3/a^2<E_{\rm cut}.
\tag{8}
\]

Min-max proves existence of `r` low eigenvalues. Combined with (5), this
also excludes an additional eigenvalue exactly at `E_cut`. Subtracting
(8) from `E_cut` proves the asserted gap.

## Exponentially accurate projector comparison

Let `P` be the true torus projector onto its first `r` character states and
`Q` the projector onto the cutoff first-Hermite trial space. Define

\[
A_c=2^{(D+2)/2}e^{-\pi c/4},\qquad
C_c=\frac3{\sqrt\pi}\sqrt{c(D+3)}+
\frac{240+19D}{4\pi^2}.
\]

For every normalized first Hermite `phi`, Gaussian radial tails give

\[
\|1_{u\ge a/2}\phi\|^2\le A_c,\qquad
\|1_{u\ge a/2}\nabla\phi\|^2
\le4\pi\sqrt\lambda(D+3)A_c.
\tag{9}
\]

For completeness, `U=2pi sqrt(lambda)||xi||^2` has a gamma distribution
of shape `(D+2)/2` under `|phi|^2`. Markov applied to `exp(U/2)` at
`U>=pi c/2` proves the first bound. Applying the same calculation to
`U exp(U/2)`, and differentiating the normalized linear Gaussian, gives
the second bound.

The commutator formula and (2), (9) yield

\[
\|(H_\lambda-E_1)\eta\phi\|\le a^{-2}C_c\sqrt{A_c}.
\tag{10}
\]

Every eigenvalue outside `P` is above `E_cut`, whose distance from `E_1`
is `sqrt(lambda)/pi=c/(pi a^2)`. Since the two spaces have equal finite
dimension, the residual estimate therefore gives

\[
\boxed{\|P-Q\|\le
\frac{\pi C_c}{c\sqrt{1-\delta}}
\,2^{(D+2)/4}e^{-\pi c/8}.}
\tag{11}
\]

All bounds are uniform over linear combinations within the first
character level. Thus no factor exponential in `r` or `D` is lost by
passing from individual trial states to their projector.

## A bounded nonflat symbol from two different bases

Suppose a primal basis of `M` has vector lengths at most `R`. The minimum
length in `M*` is at least `1/R`, so `a=1/(4R)` is at most half the dual
injectivity radius. The reversed dual basis of this primal basis has every
Gram--Schmidt length at least `1/R`; its Babai decoder is therefore exact
whenever the distance to `M*` is below `1/(2R)`.

Separately, suppose a short basis of `M*` has vector lengths at most `R_*`.
Its Babai residual always has squared norm at most `D R_*^2/4`.
Let `R_1(xi),R_2(xi)` be the squared residual norms from these two decoders,
and put

\[
T(\xi)=\frac1{2n}\sum_{j=0}^{2n-1}
\min\{R_1(J^j\xi),R_2(J^j\xi)\}.
\tag{12}
\]

The functions are periodic on the dual torus. Each residual is at least
the exact squared distance to `M*`; the first decoder is exact inside the
ball `a`, and the second gives the global bound. Root averaging preserves
these properties and gives

\[
T=d(\cdot,M^*)^2\text{ inside }a,\qquad
T\ge a^2\text{ outside }a,\qquad
0\le T\le D R_*^2/4.
\tag{13}
\]

For rational targets the residuals are computable by exact rational Babai
arithmetic, with a fixed tie rule. The bases serve different purposes;
there is no simultaneous short-primal/short-dual-basis assumption. If
`R_* <= poly(D)/sqrt(B)`, then `||B T|| <= poly(D)`.

The same result holds with the orbit-MIN of these residuals, which is the
candidate used in [CHARACTER_OSCILLATOR.md](CHARACTER_OSCILLATOR.md).
Equation (12) need not be smooth globally, which is harmless: the proof
only needs a bounded measurable symbol, its lower barrier, and its exactly
quadratic interior. Quantitative [finite-FFT convergence](OSCILLATOR_FINITE_GRID.md)
is proved separately; subsequent low-band cooling cost remains unproved.
