# A four-block tensor escapes the homogeneous E-ray limitation

The [homogeneous-ray audit](Q_ORDERING_GEOMETRIC_SELECTION_AUDIT.md) gives
an isolated-minimum family on which every quasipolynomial-degree
homogeneous E-polynomial norm fails the strict whole-real-ball test.
The [small Galois block operation](SMALL_GALOIS_BLOCK_VALUE_MODULES.md)
does produce a strict certificate on that SAME family. This explicitly
demonstrates the scope of the limitation. It is a symbolic construction,
not a new numerical benchmark or uniform coverage theorem.

## The same original family, four smaller field blocks

Let E=Q(zeta_(4e)), with dyadic e>=64, and let I be the extension of the
certified unitary ideal U193 in Q(zeta_64). Use L=I direct_sum I and

    H=[[4,1],[1,5]],   q=av_E h,   cap B=12.

The original minimum is 12 and its minima lie on y=0, as proved in the
audit. Put F=Q(zeta^4), so [E:F]=4 and F contains Q(zeta_64). Write
I_F=U193 O_F. Then

    I=direct_sum_(j=0)^3 zeta^j I_F,
    x=sum_j zeta^j X_j, y=sum_j zeta^j Y_j,
    q=av_F sum_(j=0)^3 h(X_j,Y_j).

The last equality is exact relative-trace orthogonality. The acquired
F-chart has rank eight. I_F is unitary and has absolute ideal norm one.
The coordinate maps X_j=(1/4)Tr_(E/F)(zeta^(-j)x) are F-linear combinations
of four Galois-conjugate source coordinates; they are not E-linear forms.

## A strict certificate at local degree twenty

Let f=product_(j=0)^3 X_j. Independence of the four source coordinates
gives the full EVALUATION ideal over F

    <f(L)>_(O_F)=I_F^4.

If gamma generates its relative Gaussian ideal norm, then |gamma|^2=1
and P=Norm_(F/Q(i))(f)/gamma is Gaussian-integer-valued on the ORIGINAL
source. A fractional Gaussian generator of absolute value one is allowed;
one must not silently replace it by a Gaussian unit. Its acquisition is
the already-priced ideal-norm operation.

The Schur complement of the Y-coordinate in each H block is 19/5, so
the sharp local squared capacity of f on sum_j h<=12 is

    (12/(4*(19/5)))^4=(15/19)^4<1.

The ordinary unpowered Fock upper bound need not pass. Contract the
same-variable fifth power instead. The four X variables have independent
covariances 5/19 in the inverse local metric. The exact squared Fock norm
of f^5, of total degree twenty, is

    (5!)^4/(20)! * (5/19)^20.

Multiplying by B^20 gives

    chi=(60/19)^20 / 11732745024 < 1.

This inequality has a small exact integer check:

    20!/(5!)^4=11732745024,
    60^5=777600000 < 315*19^5=779971185,
    315^4=9845600625 < 11732745024.

For the full field product, local Fock evaluation and AM-GM across the
relative complex embeddings give

    |P(z)^5|^2 <= chi^([F:Q(i)]) < 1

on the entire original real ball q<=12. Integrality therefore proves
P=0 on every original lattice word through the cap, hence f=0.
The equation is f=0; the fifth power improves its bound without increasing
the readout degree.

Equivalently, normalize the four individual coordinate norms over F and
take their product before the fifth same-variable power. The following
partial-norm polarization is a second representation of the same
certificate; it is not claimed to be the only way to acquire it.

## Small-subset representation and exact children

This polynomial is already available from a constant-size partial-norm
bank. For each nonempty S subset {0,1,2,3}, put ell_S=sum_(j in S) X_j.
Because ell_S lies in F,

    g_S=Norm_(E/F)(ell_S)=ell_S^4,
    f=(1/24) sum_(S subset {0,1,2,3}) (-1)^(4-|S|) g_S,

where g_empty=0. The polarization identity follows by expanding: every
monomial missing a variable cancels, and the only surviving degree-four
monomial has all four variables and coefficient 4!=24. There are fifteen
nonzero columns. Full block value acquisition justifies the image ideal
of this combination; a coefficientwise division by 24 is not asserted
integer-valued without that arithmetic step.

The resulting zero set is the union of four explicit F-hyperplanes X_j=0.
Their intersections with the original source are acquired saturated
O_F-modules of rank seven. They cover every through-cap word, so this
is a valid proper-rank cut with constant many children. It does not
preserve the original E-module rank or make arbitrary child SVP automatic.
Here the ideal-extension chart and the positive decomposition already
make the family easy; no newly hard family has been solved.

All local degrees, support sizes and block ranks are constant. The
remaining field norm is contracted, not expanded as an ambient tensor.
The ideal arithmetic, original-coordinate chart and four intersections
have polynomial written-bit cost. The construction's use of a known
extension family is explicit; no claim is made that every input admits
this chart or this capacity margin.

The peer and proof auditor independently full-read and approved the
construction. The [combined audit](NONHOLOMORPHIC_AND_GALOIS_BLOCK_VALUE_AUDIT.md)
records the metric scaling, ideal phase, Fock constants and proper-child
checks. No previous executable was run.
