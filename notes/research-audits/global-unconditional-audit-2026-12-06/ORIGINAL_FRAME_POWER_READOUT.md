# Reading polynomial powers through the original short orbit frame

A short integral dual orbit frame on the original input supplies a bounded
integer alphabet for polynomial powers of every original capped word.
The same frame works for every chosen power. No approximate-minima call
on a powered ideal or a large symmetric-power module is needed.

For a supplied algebraic chart of a degree-\(e\) pure symmetric power,
the deterministic adapter below produces original lattice words and
covers every represented word through the original cap. Trying a nonzero
pivot requires only \(nr\) integer endpoint labels, even though the full
symmetric power has \(\binom{r+e-1}{e}\) field coordinates. The cost still
charges the supplied chart and its transformation. This is a readout
composition; acquiring a sufficiently small chart family containing a
minimum on every input remains a separate obligation.

## Antecedents and what is being composed

The following operations are already present in the repository.

* [Dense projective pricing](../../DENSE_PROJECTIVE_PRICING.md#short-integral-coordinates-in-the-supplied-metric)
  already constructs the integral field-linear coordinate maps in arbitrary
  invariant metrics and nonfree modules. The final arbitrary-metric
  extension of [projective residue descent](../../PROJECTIVE_RESIDUE_DESCENT.md)
  uses the published short dual source for a height-independent bound.
  Formula (3) below uses the same map, with negative shifts on the word
  instead of negative powers of the root.
* [Tight orbit readings](../../TIGHT_ORBIT_READINGS.md) construct a square
  integral dual orbit frame with an exact rational inverse. The more
  direct [short orbit-frame construction](SHORT_MODULE_GENERATOR_ACQUISITION.md#a-free-orbit-frame-with-a-height-independent-index-bound)
  gives \(r\) seeds with cap width at most \(121D^3\) from the published
  primal and dual approximate-minima outputs. Full integral generation
  by a second seed family is unnecessary here.
* [Marked sparse quotients](../dyadic-single-row/MARKED_SPARSE_QUOTIENTS.md)
  use the resulting bounded integral physical readings as endpoints of
  rational charts, including nonprincipal unary ideals and arbitrary
  invariant metrics.
* [Algebraic chart search](../../ALGEBRAIC_CHART_SEARCH.md#keeping-all-represented-words-in-a-polynomial-basis)
  supplies the prefix-indicator basis lemma, its coefficient-bit
  accounting, and the allowance for additional physically verified
  outputs.
* [Polarization decoding](../../POLARIZATION_DECODING.md) and
  [cross-pair recovery](../../CROSS_PAIR_RECOVERY.md) already identify
  integral Hermitian coefficients and primal-dual field products.
  [Frobenius binary frames](../../FROBENIUS_BINARY_FRAME.md),
  [root-orbit readout](../../ROOT_ORBIT_MOMENT_READOUT.md), and
  [ternary orbit powers](../../TERNARY_ORBIT_POWER_PREPARATION.md)
  already use pure-power extraction and a common pivot to recover
  matching coordinates in other acquisition settings.
* [Combining Galois windows](../../COMBINING_GALOIS_WINDOWS.md#two-independently-varying-guides-in-native-coordinates)
  has the two-pencil square chart used in the application below.

The additional composition is to apply the original short field-valued
readings to a supplied power chart before using the existing prefix
lemma. It removes a native-coordinate endpoint requirement without
requiring a new tensor metric, a unitary ideal phase, or a source call at
the lifted rank. No novelty is claimed for short frames, polynomial
prefix bases, symmetric-power identities, or univariate field factoring.

## Input and the original frame

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), and
\(R=\mathbb Z[\zeta_{2n}]\). The original lattice is
\(L=\mathbb Z^D\), where \(D=rn\), with positive rational Gram \(G\)
and integral isometry \(J\) satisfying \(J^n=-I\). Write
\(V=L\otimes_{\mathbb Z}\mathbb Q\), viewed as a \(K\)-space through \(J\),
and \(q(x)=x^{\mathsf T}Gx\).

Supply a positive rational cap \(B\) and integer covectors
\(v_1,\ldots,v_r\) such that their \(n\) signed orbits form a rational
dual basis. Both this condition and all row norms are exactly testable.
For example, take the original approximate-minima incumbent and the
first short orbit frame in the cited construction. With
\(\mu=\lambda_1(L)^2\) and \(a=11D\), that preparation gives
\[
 \mu\le B\le a^2\mu,\qquad
 \|v_i\|_{G^{-1}}\le \frac{aD}{\sqrt\mu},\qquad
 \sqrt B\,\|v_i\|_{G^{-1}}\le121D^3.                 \tag{1}
\]
The proof uses the published independent-vector approximation on \(L\)
and \(L^*\), Euclidean transference, and greedy field-linear independence.
It does not require \(L\) to be free over \(R\).

Alternatively, retain the measured integer width
\[
 U=\max\!\left(1,\max_i
       \left\lceil\sqrt{B\,v_i^{\mathsf T}G^{-1}v_i}\right\rceil\right).
                                                               \tag{2}
\]
This is computed using rational comparisons and integer square roots.
The prepared frame satisfies \(U\le121D^3\). A supplied different cap or
frame is also allowed, with its actual numerical \(U\) charged below.

Define the field-valued readings
\[
 \ell_i(x)=\sum_{k=0}^{n-1}
                 v_i^{\mathsf T}J^{-k}x\,\zeta_{2n}^{\,k},
 \qquad A(x)=(\ell_1(x),\ldots,\ell_r(x)).             \tag{3}
\]
Here \(J^{-1}=-J^{n-1}\), so every coefficient in (3) is an integer on
\(L\). The negative shifts give \(\ell_i(Jx)=\zeta_{2n}\ell_i(x)\):
the constant coefficient after multiplication by \(\zeta_{2n}\) is
\(-v_i^{\mathsf T}J^{-(n-1)}x=v_i^{\mathsf T}Jx\).
Thus \(A:V\longrightarrow K^r\) is \(K\)-linear. Its ordinary rational
matrix is precisely the square orbit reading matrix, so \(A\) is
invertible.

In the repository's linear-first Hermitian convention, (3) corresponds
to putting the original word first and the physical dual vector second.
Using positive shifts with that same order convention would conjugate
the field-linear map. Formula (3) fixes the convention explicitly.

For every \(x\in L\) with \(q(x)\le B\), Cauchy--Schwarz and isometry give
\[
 y=A(x)\in R^r,\qquad
 \left|[\zeta^k]y_i\right|\le U.                     \tag{4}
\]
The image \(A(L)\) may have nontrivial index in \(R^r\).
We always invert \(A\) and test original lattice membership; no primitive
image or integral inverse is assumed.

Acquiring this frame has the already stated quantum source cost and
correct-output-or-explicit-failure convention. For fixed or
polylogarithmic \(r\), it has quasipolynomial dimension dependence and a
fixed polynomial exponent on original written bits. See the
[source-scope audit](PAPER_BB_DUAL_PREPROCESSING_SCOPE_AUDIT.md).
After a successful frame acquisition, everything below is deterministic
classical postprocessing. It makes no further quantum source call.

## Integral alphabets for powers and mixed products

Fix a numerical integer \(e\ge1\), and set
\[
 M=\binom{r+e-1}{e},\qquad U_e=n^{e-1}U^e.            \tag{5}
\]
Use the unnormalized monomial convention
\(\nu_e(y)=(y^\alpha)_{|\alpha|=e}\).
Each coordinate is in \(R\). A coefficient of a product of \(e\)
degree-less-than-\(n\) power-basis polynomials is a signed sum of at most
\(n^{e-1}\) products of coefficients. Reduction by \(\zeta^n=-1\)
changes only signs. Hence (4) implies
\[
           |[\zeta^k]y^\alpha|\le U_e
           \quad (|\alpha|=e,\ q(x)\le B).           \tag{6}
\]
This is a coefficient bound on the original cap. It makes no assertion
that a minimum stays shortest under a tensor or ideal-power metric.

In a written rational \(K\)-basis of \(V\), the transformation
\(\nu_e(x)\mapsto\nu_e(Ax)\) is the ordinary induced linear map on
degree-\(e\) monomials. Binomial coefficients are included in that map.
The map and any selected rows can be computed by exact polynomial
arithmetic. Their coefficient bit lengths are polynomial in numerical
\(e\), the original frame/chart heights, and the charged expansion size.
No lattice of symmetric tensors is sent to an approximate-minima oracle.

## A pivot uses only \(r\) field endpoints

For each \(j\in\{1,\ldots,r\}\), retain the contractions
\[
                 Z_i=y_j^{e-1}y_i,\qquad 1\le i\le r. \tag{7}
\]
In particular \(Z_j=y_j^e\). Each \(Z_i\) is a linear function of
\(\nu_e(x)\) after the change of frame, and (6) bounds all its coefficients.
Only \(nr=D\) integer labels are needed for this pivot.
One need not form the other transformed symmetric-power coordinates.

Given an integer endpoint tuple \(Z\), reject it if \(Z_j=0\).
Factor
\[
                              T^e-Z_j
                                                               \tag{8}
\]
over \(K\), taking every field root \(t\). There are at most \(e\),
all nonzero. Set
\[
                 y_i=\frac{Z_i}{t^{e-1}},\qquad
                 x=A^{-1}y.                         \tag{9}
\]
Then \(y_j=t\). Express \(x\) in the original written coordinates and
check \(x\in\mathbb Z^D\), \(x\ne0\), and \(q(x)\le B\).
Optional supplied original constraints can be checked as well.
Field factoring and the rational inverse have polynomial bit cost in
their actual degree and coefficient lengths, as in the cited root
readouts.

For every nonzero original word at least one \(y_j\) is nonzero.
On that pivot, the true tuple (7) yields \(t=y_j\) among the roots in
(8), and (9) returns the original word. Spurious tuples may also yield
valid original words. Such outputs are permitted: the adapter returns
a physically verified covering list, not an exact chart-membership
decision.

For a genuine pure-power tuple, the possible roots preserve the
common scalar phase across all coordinates. Independent roots of
individual coordinate powers are never combined.

## Supplied charts and exact prefix cost

Let a chart for \(\nu_e(x)\) use \(k\) shared scalar parameters.
To avoid hiding a factor of \(n\) in the parameter count, these are
ordinary rational/characteristic-zero scalar parameters. A parameter
that is allowed to range independently over \(K\) contributes \(n\)
rational coordinates unless a separate smaller parametrization is
supplied. The prefix lemma may use specializations over the algebraic
closure; only its decoded original words are accepted.

Suppose first that all \(nM\) scalar coordinate functions of the chart
have one common nonzero denominator, and numerator and denominator
degrees at most \(\Delta\). Applying the selected linear contractions
in (7), including field coefficient expansion, preserves this degree
bound. Write \(\Delta'=\Delta\).

If the supplied scalar functions have separate denominators, their
product has degree at most \(nM\Delta\). Clearing them gives the safe
bound
\[
                            \Delta'\le nM\Delta.      \tag{10}
\]
Use the actual smaller common-denominator degree when available.
Identically zero denominators are discarded; true chart specializations
must avoid every required denominator. The formation and expansion of
these expressions are part of the cost. Alternatively, a chart may
supply the contractions (7) directly; then charge their actual
construction, parameter count and degrees without materializing all
\(M\) original coordinates.

For each of the \(nr\) scalar coefficients of \(Z\), write its rational
function as \(P_a/Q_a\), and use the integer alphabet
\([-U_e,U_e]\). For label \(b\) use the indicator polynomial
\[
              \prod_{\substack{c=-U_e\\c\ne b}}^{U_e}
                              (P_a-cQ_a).            \tag{11}
\]
Apply the existing prefix-basis algorithm: extend each retained prefix
by each next label and retain a rational linear basis consisting of
actual prefix products. At any specialization producing a bounded
integral tuple, only its own prefix evaluates nonzero. Therefore every
represented tuple survives.

The prefix degree and basis size are bounded by
\[
 T_0=2nr\,U_e\Delta',\qquad
 L_0=\binom{k+T_0}{k}.                                \tag{12}
\]
For expanded rational chart coefficients, the cost per pivot is
polynomial in the written chart size, \(nr(2U_e+1)\), and \(L_0\),
including rational coefficient bit lengths. There are \(r\) pivots.
Decode every final tuple by (8)--(9). This adds polynomial work in
numerical \(e,n,D\) and the actual output heights per tuple.

For the expanded implementation on circuit input, charge expansion to
the needed degree, including intermediate degrees, as required by the
original chart lemma. The later
[circuit prefix-rank implementation](CIRCUIT_PREFIX_RANK_READOUT.md)
instead uses modular identity tests without monomial expansion. Its price
is polynomial in the written circuits, numerical alphabets, and an actual
formal prefix-rank cap; coverage then has a stated Monte Carlo error.
It does not infer a small rank merely from a small circuit.
The input size of an explicitly supplied \(M\)-coordinate chart and
the cost of its transformation are never replaced by the smaller
endpoint count \(nr\).

With \(U\le121D^3\), one has
\(\log(1+U_e)=O(e\log(2D))\). Thus polylogarithmic \(r,e,k\), a
dimension-quasipolynomial chart menu and degree bound, and chart
coefficient heights of the form
\(\operatorname{QP}(D)\beta^{O(1)}\), give
\(\operatorname{QP}(D)\beta^C\) total bit cost for an absolute constant
\(C\), in addition to the charged source acquisition.
The parameter-dependent exponential is in dimension, degree and
alphabet size, not in original coefficient height. If a proposed degree
or alphabet instead grows numerically with the input height, retain
that dependence in (12).

The numerical \(e\) is charged. Merely giving a huge exponent in binary
does not make the alphabet \(n^{e-1}U^e\), the prefix search, or degree-\(e\)
field factoring quasipolynomial.

For dyadic powers there is a different, later
[modular readout](ORIGINAL_FRAME_MODULAR_POWER_READOUT.md). It acquires
a polynomial-size prime at which every nonzero bounded original reading
is a unit in two residue fields. A supplied modular pivot tuple for
\(e=2^h\) has at most \(4n^2\) preimages and polynomial decoding cost
in the binary length of \(h\). It avoids the numerical-power price of
this archimedean alphabet. Its modular-image coverage must be justified;
an arbitrary characteristic-zero chart cannot simply be reduced at that
prime without checking its parameter and denominator behavior.

Every represented original cap word is recovered on a nonzero pivot.
If the chart menu contains a global minimum, taking the least checked
energy returns the global minimum. Without that coverage, it gives
verified upper bounds and excludes only the represented capped family
when its output is empty.

## Unary form and the two-pencil application

In ring rank one, identify \(V\) with \(K\) and the original lattice with
a fractional ideal \(I\). The nonzero map (3) is multiplication by an
explicit \(\kappa\in K^\times\). Thus
\[
                    \kappa I\subseteq R,\qquad
                    y=\kappa f,\qquad
                    y^e=\kappa^e f^e.                \tag{13}
\]
A chart for \(Y=f^e\) is transformed linearly to a chart for
\(\kappa^eY\). Use its bounded integer coefficients, take the field
roots, divide by \(\kappa\), and check the original word.
Neither \(I\) nor \(I^e\) needs to be principal. No unitary phase for
\(I/\bar I\) is requested.

This extends the endpoint of
[the two independently varying pencil theorem](../../COMBINING_GALOIS_WINDOWS.md#two-independently-varying-guides-in-native-coordinates)
to arbitrary positive rational invariant metrics and arbitrary unary
fractional ideals. Its other hypotheses and costs are retained.
More explicitly, for \(n\ge4\), put
\(\sigma(\zeta)=\zeta^5\), \(d=n/2\),
\(\theta=\sigma^{d/2}\), and
\[
                  Q_1=1-\theta,\qquad
                  Q_2=(1-\sigma)(1+\theta).
\]
Supply the two nonreal rational pencils and the unit-image operations
priced in that theorem. Coverage still requires guides \(g_i\) in those
pencils with \(Q_i(f/g_i)\) units for an original minimum \(f\).
The theorem does not supply those guides on every input.

The physical log argument remains valid outside the native metric.
Write \(q(f)=\operatorname{av}(\alpha f\bar f)\), with \(\alpha\) totally
positive. If \(g\) is the squared determinant root of \(I\), the orbit
lattice \(Rf\) has squared determinant root
\[
        g_f=g[I:Rf]^{2/n}\ge g,\qquad q(f)/g_f\le n.
                                                               \tag{14}
\]
Consequently its centered physical log profile has the same
\((n/2)\log(n+1)\) absolute-sum bound used in the cited rounding proof.
For a written nonreal pencil, each embedding's squared guide magnitude
is a positive definite quadratic form in its two real coefficients.
Multiplication by the fixed positive embedding weight of \(\alpha\)
preserves that property and its polynomial-bit logarithmic range.
The old normalized projective charts and their physical log tables
therefore retain the same fixed-polynomial original-bit cost. The
unit-image enumeration or exponent costs remain explicit.

After the unit values are acquired, the old group-ring identity
\[
                  (1-\sigma)Q_1+Q_2=2(1-\sigma)
\]
gives the same equation \(Y=W\sigma(Y)\) for \(Y=f^2\).
Its adjugate charts have four rational scalar parameters and degree
\(O(n)\): the two independent pencil parameters and the two rational
coordinates of a Gaussian scalar. The true kernel has dimension one
over \(\mathbb Q(i)\), so some tested adjugate column covers the true
square, exactly as in the prior proof.

Replace the prior native coefficient alphabet for \(f^2\) by the
coefficients of \(\kappa^2f^2\). Equations (5) and (13) give the
polynomial alphabet \(U_2=nU^2\), even when the original metric or ideal
chart has large height. The four-parameter prefix search remains
polynomial in dimension after the existing source and unit stages.
Original square-root, membership and energy checks finish the same
readout. This removes the native-metric endpoint restriction; it does
not remove the minimum-bearing pencil or affordable unit-image
requirements.

## Comparison with a separately prepared powered ideal

The relative ideal power is an alternative endpoint construction.
For \(I_e=I^e\) and \(q_e(Y)=\operatorname{av}(\alpha^eY\bar Y)\),
normalized-trace orthonormality gives
\[
             g_e=g^e,\qquad
             q_e(f^e)\le n^{e-1}q(f)^e.
\]
The tensor metric and the warning that it changes candidate ordering
are already in
[the one-witness power audit](ONE_WITNESS_AUGMENTATION_AND_POWERS.md#ring-tensor-powers-change-the-objective);
the moment inequality and field-root readout also appear in
[Fourier square recovery](../../FOURIER_SQUARE_RECOVERY.md#higher-powers-and-an-explicit-ideal-class-obstruction).

A new unary dual preparation on \((I_e,q_e)\), with the published
\(\Phi_n=(\sqrt n+7)^2/(2\pi)\), would give endpoint
width \(\Phi_n n^{e-1/2}\) for original minima; on a cap
\(B\le2ng\), the bound is
\(2^{e/2}\Phi_n n^{e-1/2}\).
That can be smaller than (5), but it charges a separate source call
and the written powered metric. It is unnecessary for the adapter
proved here. Neither version optimizes the powered lattice and assumes
its output has an original root. The old order-17 example explicitly
shows why such an assumption would be false.

## Review and execution status

The root and as-of auditor derived the original-frame adapter and the
proof auditor independently approved it before writing. The proof review
included the field-linear sign convention, integral product alphabet,
nonzero pivot and common-phase decoder, chart-degree accounting, and
fixed original-bit exponent. Full saved-text reviews by the root, proof
auditor, and Socratic peer passed without mathematical corrections.

This is an analytic composition of saved proofs. No mathematical
executable, import, solver call, numerical probe, historical replay,
new experiment, or frozen-file change accompanied it.
