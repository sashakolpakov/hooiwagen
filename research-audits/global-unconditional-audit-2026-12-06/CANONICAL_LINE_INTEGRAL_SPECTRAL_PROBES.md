# Canonical-line acquisition and integral cubic spectral probes

The intrinsic canonical line is completely listable through a prescribed
polylogarithmic energy cap by the existing Fourier-square theorem. Each
nonzero output supplies an integral order element generating the cubic algebra with
exactly 36 times its energy. On a FREE oriented source, that generator
gives complete original ordinary-six readout without taking high moments
of the growing-profile probe. The unproved uniform implication is that
a positive original query forces this canonical-line cap to be nonempty.

**Review status:** author, root, proof auditor and results auditor completed
full saved final-copy reviews through (5): all PASS. The mathematical body
is frozen; only this factual review record followed the final-copy reviews.
No mathematical program, experiment, verifier, build or import was run.

## 1. Intrinsic line, including projective sources

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K. Retain the acquired canonical
rank-four branch of an ORIGINAL integral selfdual projective Hermitian
R-module L of rank two. Let C be its dual quartic line, Dline=det_R L,
and

    B=C tensor_R Dline^2.

Use the ACTUAL inherited metric on B, with q_B=av_K ||.||^2. Its
squared normalized determinant equals that of C. The published cubic-
order construction supplies an integral antiunitary involution tau_B
with tau_B^2=1, and the intrinsic contraction

    b |-> A_b in End_K(Gamma_K^2 L).

Its image generates the acquired etale cubic E3. The acquired resolvent
order O3 is contained in the actual multiplier order O of the normalized
selfdual cubic lattice. Both orders and the original module are retained.

Choose a nonzero rational tau_B-fixed vector b0. From any nonzero rational
b use b+tau_B(b) if it is nonzero, and otherwise use i b, where
i=zeta^(n/2). This is polynomial written linear algebra. Write

    B=A b0,     A=bar(A),     alpha_B=||b0||^2>0.

The integral invariant law I_cl:B^2->R and its actual-metric identity give

    I_cl(b0)=6alpha_B,       6alpha_B A^2 subset R.        (1)

Neither A nor the determinant line is assumed principal. These facts
are the existing [cubic-order construction](CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md), Sections
1--4, especially its antiunitary structure and invariant formula (12).

## 2. Complete acquisition at a prescribed canonical-line cap

Let Q>=1 be a written cap. Every b=a b0 in B with q_B(b)<=Q gives

    u=6alpha_B a^2 in R,       A_K(u)=6q_B(b)<=6Q,        (2)

where A_K is mean embedding absolute value. This equality does not
require u to be real or positive.

Apply the existing [Fourier-square recovery](../../FOURIER_SQUARE_RECOVERY.md)
section "Keeping the field square": list integral u at budget 6Q, take the at most two roots in K
of X^2-u/(6alpha_B), and test membership a in the ACTUAL A and the
original line energy. Remove duplicates and omit zero. Every nonzero
canonical-line word through Q occurs; every output passes the exact tests.
All failed list prefixes, roots and membership tests are charged. Its cost is

    2^O((1+Q^2)log^2(2n)) poly(written source and cap bits). (3)

The input-bit polynomial exponent is fixed. Fractional-ideal coordinates,
field square roots, inverse charts and accepted output heights have
polynomial written size. Thus the full list is QP for Q bounded by a
fixed power of log n. This is an application of the prior square-preserving
unary list, not a new general weighted-ideal optimizer or class-allocation
algorithm.

## 3. An actual order generator with an exact energy identity

For every nonzero b in B put

    phi_b=-6A_b in E3.

Locally write b as an integral quartic f tensor omega^2, with ordinary
coefficient z2 at X^2Y^2. The cubic-order construction has
t_b=(z2/3)Id-2A_b in O3. Consequently

    phi_b=3t_b-z2 Id in O3 subset O,
    q_O(phi_b)=36q_B(b),                                 (4)

where q_O(a)=av_K Tr_(E3/K)(a bar(a)). The first equality proves global
integrality under the projective determinant twists; it does not require
a global monogenic presentation of O3.

For the energy identity write b=a b0. The operator A_b0 is selfadjoint;
its three real eigenvalues lambda_i have sum zero and
sum lambda_i^2=||b0||^2. Scaling by a and averaging proves (4).
The canonical quartic discriminant is nonzero, so these eigenvalues
are distinct. Thus phi_b has a degree-three minimal polynomial in EVERY
etale cubic type, and 1,phi_b,phi_b^2 form a K-basis of E3.

The acquisition and order-generator statements (1)--(4) apply to projective
original sources. They supply an integral element generating E3, rather than
only a rational frame over a splitting field.

## 4. Free-source original ordinary-six readout

For this section assume the original source is FREE and its unitary
determinant orientation is acquired. The actual original-word reading
theta=theta(x^2), for x in L, satisfies

    theta in O^vee,    Tr(theta)=0,
    |theta_i|=gamma_i>=0,    sum_i gamma_i=2h^2,
    h=H_L(x,x).

These are the published calibrated cubic and selfdual-normalization
identities. With phi=phi_b, define r1=Tr(phi theta) and r2=Tr(phi^2 theta).
Both are integral in R. The nondegenerate trace pairing and the basis
1,phi,phi^2 recover theta from 0,r1,r2.

Acquire the complete bank of totally positive integral profiles of mean
at most six. Let H6 be the largest coefficient l1 norm in that bank,
and T6 four times its largest fourth moment. H6 bounds every embedding
of a true h, and T6 bounds 4av(h^4). These computed numbers may depend
on n, but Cohen's theorem bounds them uniformly independently of n.

For q_B(b)<=Q and q_L(x)<=6, the reading budgets are

    A_K(r1)<=sqrt(36Q T6),
    A_K(r2)<=72 H6^2 Q.                                 (5)

For r1 use Cauchy on the three components and then on embeddings,
together with sum gamma_i^2<=(2h^2)^2. For r2 use instead

    |Tr(phi^2 theta)|<=sum_i |phi_i|^2 gamma_i
                      <=2h^2 sum_i |phi_i|^2,

and average. This avoids a bound on q_O(phi^2) or any higher moment of
the growing-profile probe. The fixed ORIGINAL cap is what supplies H6.

Run complete scalar Fourier lists at the two budgets in (5), recover
theta by exact trace inversion, and use the existing calibrated decoder
with at most 16 original-word proposals per theta. Test ORIGINAL L
membership and energy at most six, and remove duplicates. Zero can be
appended separately. Every original word appears with its own reading
pair. All false pairs, failed roots, inverse matrices and original checks
are charged. With Q polylogarithmic, the entire procedure is QP with a
fixed polynomial exponent on the original written bits, after the already
charged canonical-source acquisition.

One nonzero b from (3) is sufficient. Its explicit phi avoids calling a
growing-cap version of the general CM-order trace-ball algorithm. The
Fourier reading method and finite cubic readout are prior mechanisms;
the present composition uses (4) and the second estimate in (5).

## 5. Exact remaining hypotheses and prior credit

If (3) is empty, it certifies only that the chosen B-cap is empty. It is
not an original ordinary-six exclusion. The missing uniform statement
is that every positive original ordinary-six instance forces
mu(B)<=polylog(n), with a fixed exponent and all parameters charged.
The small normalized determinant of B has not been turned into that
short-word existence theorem. Capped acquisition is already priced.

For a projective original L with det_R L=D omega, the original theta
belongs to D^2 O^vee. Equations (1)--(4) remain valid, but its readings
are not automatically integral in R. The FREE readout in Section 4 is
therefore not silently extended to that case. A determinant-line
correction or separately priced original-word recovery is still needed.

The cubic-order arithmetic and actual-metric identities are in
[CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md](CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md).
The actual order and projective reading twist are in
[CUBIC_SELFDUAL_INVERTIBLE_NORMALIZATION.md](CUBIC_SELFDUAL_INVERTIBLE_NORMALIZATION.md).
The capped unary list is [FOURIER_SQUARE_RECOVERY.md](../../FOURIER_SQUARE_RECOVERY.md),
explicitly its field-square section. The scalar reading and computed-moment
conventions are in [CM_ORDER_TRACE_BALL_ACQUISITION.md](CM_ORDER_TRACE_BALL_ACQUISITION.md),
and the original finite readout is
[SEXTIC_FIXED_RESOLVENT_AND_PROFILE_READOUT.md](SEXTIC_FIXED_RESOLVENT_AND_PROFILE_READOUT.md).
The existence of finite homogeneous-measurement fibres is also prior
[SYMMETRY_SHELL_MEASUREMENTS.md](../../SYMMETRY_SHELL_MEASUREMENTS.md).
No novelty is claimed for those listing or finite-fibre principles.

Final saved-copy reviews through (5): author PASS; root PASS;
proof auditor PASS; results auditor PASS. Mathematical body frozen.
