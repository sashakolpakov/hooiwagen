# Local E-coefficient acquisition before the norm

Pre-execution protocol. No constructor, producer, or checker arithmetic
has run. Review all sources, seal once, then execute once only after
root and independent-auditor approval. Preserve all failures and old
frozen records. No historical solver, checker, or runner is imported.

## Operation and antecedents

Acquire coefficients of an E-valued polynomial BEFORE its relative
norm. Use the [joint E-value-module theorem](../Q_ORDERING_JOINT_E_VALUE_MODULES.md)
and [binary-polynomial divisor theorem](../BINARY_HOMOGENEOUS_POLYNOMIAL_VALUE_DIVISORS.md).
P-ordering/Newton interpolation, full value lattices, exact Gram-LLL and
strict integrality tests are credited existing operations. The new
control combines them on local E-coefficients, whereas the old
[powered mixture](../powered-mixture-acquisition/PROTOCOL.md) and
[relative-norm acquisition](../normalized-norm-relation-acquisition/PROTOCOL.md)
operate on already-written norm polynomials or their Gaussian coefficients.

## Fixed two-case panel

E=Q(zeta_8), O=Z[zeta_8], pi=1-zeta_8, r=zeta_8-zeta_8^3. The source is
O^2 in its ordinary coefficient basis, marked by two degree-four
negacyclic blocks. The universal bank is F=(x^2*y,x*y^2), whose only
supplied linear factors are x,y.

The producer receives ONLY original G,J,cap and identifier. No slope,
relation, metric factorization, family recognizer, expected minimum or
short word is supplied. It validates the marking and recovers the
E-Hermitian metric from all original Gram entries.

1. Non-Gaussian fixture: Q=2^60, alpha=1+r, g=3+r, cap B=2^22;
   q=av(g*(Q*|x-alpha*y|^2+|y|^2)). These construction parameters appear
   only in fixture provenance, not the solver input.
2. Isotropic decline: G=I_8, same J, cap2. Values at (1,1),(zeta_8,1),
   both energy2, already span the full value module. Therefore no
   nonzero polynomial in this bank can vanish on the entire cap.

## Complete fixed pipeline

Evaluate F at (0,1),(1,1),(1,0),(pi,1). Acquire their O-span by integer
HNF. It is exactly V={(u,v):u-v in pi*O}: universal containment follows
from F2, and (1,1),(pi^2,pi) generate (1,1),(pi,0), since
pi^2-pi=-pi*zeta_8. This is a global equality, not an unchecked
local-only enlargement. The checker also uses the ten lower-simplex
digit evaluations of total index at most3.

Derive the O-BILINEAR dual Lambda={c:c·V subset O}. Enforce all four
coefficient coordinates of every product; do not substitute an
ordinary Z-dual without its codifferent. Lambda has real rank8; an
equivalent O-basis is (1/pi,-1/pi),(0,1), but this basis is not supplied
to the acquisition routine.

Recover H with q=av(z^T H conjugate(z)). Construct the two-by-two
local cubic Fock Gram Gamma using H^(-T) and three-factor permanent
contraction divided by3!. For c in Lambda put

    kappa(c)=c^T Gamma conjugate(c),  tau(c)=av(kappa(c)).

Trace transport gives a positive rational rank8 Gram. Run exact
delta3/4 LLL, ties upward, descending size reductions, at most20,000
processed iterations. Verify its unimodular transform. A partial
basis remains usable but is never called reduced. Test ALL eight
resulting rows; no stopping after the first success.

For each row acquire coefficient ideal C=(c1,c2) and full value ideal
J=c.V, by ordinary rational ideal bases, denominator clearing and
integer HNF. Record exact absolute ideal norms. Test

    score_coeff=Norm_F(kappa)*B^6/Norm_E(C),
    score_value=Norm_F(kappa)*B^6/Norm_E(J).

The absolute ideal norm is already the squared modulus of a relative
Gaussian ideal generator; do not square it again. The norm-value ideal
is Norm_(E/Q(i))(J), by the simultaneous-local-minimum theorem. Local
Fock plus AM-GM gives |Norm_(E/Q(i))(c.F)|^2<=Norm_F(kappa)*q^6.
Thus score_value<1 proves c.F=0 on every through-cap word.

Choose the first passing row for readout. Factor xy*(c1*x+c2*y),
handling repeated axes and zero coefficients. Acquire each distinct
line's saturated intersection with the ORIGINAL module. For x=beta*y
compute {y in O:beta*y in O}; for integral beta this parameter lattice
is O. Transport all child Grams/actions, acquire their energy grids
and unary determinant lower bounds, and inspect their acquired basis
columns for witnesses. Return EXACT only when every child lower bound
reaches the least original-coordinate witnessed energy. Otherwise
retain UNKNOWN and all valid bounds/words.

## Static prediction, excluded from solver inputs

For f0=xy(x-alpha*y), coefficient ideal O and value ideal (pi),

    Norm_F(kappa(f0))=(Q^2+6Q+1)/(9*7^3*Q^4).

At the prescribed cap the coefficient-only score is
(4096/3087)*(1+6/Q+1/Q^2)>1; full value correction gives
(2048/3087)*(1+6/Q+1/Q^2)<1. It repairs THIS Fock bound, not every
possible geometric test.

Exact field algebra gives tau(f0/pi)=(22Q+16)/(1029Q^2)<1/(27Q).
Completed rank8 LLL returns a first row with tau<128/(27Q). At the
proof-only word(alpha,1), energy3, its integral norm evaluation has
squared modulus<16384/Q^2<1. Hence this acquired cubic must be an
E-multiple of f0. Full ray normalization removes that scalar. This is
a prediction for the fixed fixture, not uniform capture.

The new line x=alpha*y is non-Gaussian and absent from the dictionary.
Its child has scalar metric g, determinant49, integral energy and
basis energy3; 2^4<49 proves minimum3. The axis-child determinant
bounds exceed B. No child enumeration or archived witness is needed.

On Gaussian source scalars Norm(f0)=x^2*y^2*(x^2-2xy-y^2), including
an x^3*y^3 term absent from the span of the original norm columns
x^4*y^2,x^2*y^4. This verifies the before-norm distinction.

## Budgets, records and independent verification

Producer15s, checker20s, aggregate40s, all including process startup.
Constructor/seal time is separately recorded. Use one common process
group and atomic exclusive records, preserve partial/orphan outputs,
and never retry or retune. No energy-cap loop is performed.

The initial inventory excludes the mutable active-process handle and
the still-open outer logs. The final inventory includes the now-stable
active handle and all stage records, but excludes itself, future outer
process/completion records, and outer logs. The outer process record
hashes those logs after the panel has terminated.

Charge four projective evaluations per case, HNF/dual work, four local
kernel entries, all LLL work, sixteen candidate rows, every ideal norm
and failed strict test, child intersections and word checks. Native
library operation counts are not invented. Recorded output bit lengths
are distinguished from peak intermediate heights or memory.

The independent checker imports no producer/historical code. It
reconstructs G/J, proves full value/dual equality, compares the
ten-point simplex module, derives the cubic kernel by diagonal-coordinate
monomial substitution, verifies every LLL condition and ideal index,
and checks all original child bases, saturation, actions, bounds and
words. The isotropic complete through-two ball has129 words. Corrupt
value content, kernel normalization and line readout must be rejected.

This is a fixed-degree free-module compiler with a non-Gaussian metric
and a proved decline. It does not implement arbitrary pseudo-HNF,
uniform bank selection, general polynomial-locus solving, quantum
subroutines or the unrestricted QP SVP target.
