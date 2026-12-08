# The exact quartic covariant plane and its saturation

**Review status:** author, root, proof auditor and results auditor completed
full saved reviews of this repository copy through (8), including (6a)
and the exact evaluation interface, all PASS. The mathematical text is
frozen; no review corrections remain. No mathematical program, experiment,
producer or build was run. Frozen companions are unchanged.

The canonical quartic and its Hessian span an acquired integral plane.
Its actual saturation has an explicit index ideal and normalized
determinant below one. This retains the inherited nonintegral metric:
no short-vector supplier or uniform passing scalar contraction follows.

## 1. The Gram identity and integral plane

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K, and let L be a FREE integral
selfdual Hermitian R-module of rank two, with Hermitian form H_L.
Assume the first canonical piece of Gamma_R^4 L has R-rank four.
Retain the unitary determinant orientation and actual saturated
dual line C=A F, with delta(C)=nd(C)^2<=96^(-1/5), of the
[quartic-Hessian readout](QUARTIC_HESSIAN_TAG_ORDINARY_BALL.md). Write
I=I_cl(F), J=J_cl(F), Delta=disc(F), d=(Delta)A^6. The U-real
squarefree quartic satisfies I=6||F||^2, J^2+27Delta=4I^3 and
Delta>0 embeddingwise. Put H=F_XX F_YY-F_XY^2 and G=H/3.
For F=aX^4+bX^3Y+cX^2Y^2+d0XY^3+eY^4, differentiation gives

    G=(8ac-3b^2,24ad0-4bc,48ae+6bd0-4c^2,
       24be-4cd0,8ce-3d0^2).                         (1)

Thus G is universally coefficient-integral. In these conventions,

    I_cl(H)=144I^2, J_cl(H)=1728(J^2-2I^3),
    disc(H)=1728^2 J^2 Delta,
    <F,H>=J, ||H||^2=24I^2.                         (2)

The first two polynomial identities can be proved by the known
degree-four and degree-six invariant spaces and calibration on
X^4+Y^4 and X^2Y^2; their invariant-coordinate pairs are independent.
The discriminant identity then follows from J^2+27Delta=4I^3.
For the inner product, e=bar(a), d0=-bar(b), c real gives directly

    <F,H>=72|a|^2c-9|b|^2c
          -27(a bar(b)^2+bar(a)b^2)-2c^3=J.

H is U-real, so I_cl(H)=6||H||^2 proves the norm identity. Hence

    det Gram(F,G)=(I/6)(8I^2/3)-(J/3)^2=3Delta.      (3)

The plane P0=A F+A^2 G is integral in Sym^4(L^vee); the summands
are independent since (3) is nonzero. Its determinant twists are
trivialized by the retained integral unitary orientation, not by an
unpriced principalization of A.

## 2. Exact Pluecker content and the mandatory factor three

Let P=(K F+K G) intersect Sym^4(L^vee) be the actual saturation.
Define the integral ideal

    w=A^3 coeff(F wedge G),
    wedge^2 P0=w wedge^2 P,
    [P:P0]=Norm(w).                                (4)

Coefficient content here is in the exterior square of the actual
integral ambient module. Locally, a saturated plane is a direct
summand, so its exterior line is primitive; the two-by-two minors
give exactly the local index. This proves (4) and retains nonprincipal
A. For delta(M)=nd(M)^2, the ordinary determinant calculation is

    delta(P0)^2=3Norm(d)^(1/n),
    delta(P)^2=3Norm(d)^(1/n)/Norm(w)^(2/n).          (5)

There is a universal saturation gain. Formula (1) gives G=-cF mod3
in every local integral chart. Thus w subset (3). Combining (5)
with the prior [discriminant bound](QUARTIC_RANK_FOUR_DUAL_ANNIHILATOR.md)
Norm(d)^(1/n)<=32delta(C)^3 gives

    delta(P)^2<=Norm(d)^(1/n)/3,
    delta(P)<=96^(1/5)/3<1.                         (6)

The inherited dual symmetric-tensor metric is generally NONINTEGRAL.
Consequently (6) alone supplies neither an integral unit-vector
problem, short generators nor original-word readout. Exact plane
saturation, its metric and its written heights are nevertheless
polynomially acquired by the existing coefficient/HNF operations.

### The exact quotient slope

Let S be the first canonical rank-four piece of Gamma_R^4 L and put
delta_S=nd(S)^2. The prior dual-annihilator formula is
delta(C)=delta_S^4/96. The line C is the first dual canonical block,
and P/C is a submodule of the semistable S^vee with its induced
quotient metric. Projecting G=H/3 orthogonally off F gives

    ||[G]||^2=(8/3)I^2-(J^2/9)/(I/6)=18Delta/I.

Because C is saturated, its intersection with P0 is exactly C.
Thus the coefficient ideal of P/C in the generator [G] is A^2w^-1.
Its exact normalized determinant is

    delta(P/C)=3Norm(d)^(1/n)
                 /(delta(C)Norm(w)^(2/n)) >=1/delta_S. (6a)

The inequality is precisely semistability of S^vee. It gives a lower
bound for the quotient slope, or an upper bound for the index Norm(w),
but provides no upper bound for a small-degree scalar contraction.

## 3. The common invariant ideal does not determine this index

Put g=(J^2,Delta)A^6. At a DVR of residue characteristic at least five,
take A=R locally. The prior
[primitive squarefree control](QUARTIC_INVARIANT_NORMALIZATION_AND_LIFT.md)

    F=X^3Y+pi XY^3+pi^2Y^4

has v(g)=3, while its (0,1) Pluecker coefficient is3, a unit;
therefore v(w)=0. Conversely, take

    F=X^2Y^2+pi(X^4+Y^4),
    I=1+12pi^2, J=-2+72pi^2,
    Delta=16pi^2(1-4pi^2)^2.

Here g is a unit ideal and w has valuation one: the only nonzero
Pluecker coefficients are12pi(4pi^2-1) and its negative. These are
local primitive controls, not asserted global canonical sources.
They preclude replacing the exact index (4) by the common invariant
ideal, or inferring one local valuation from the other alone.

## 4. Exact relation to the integral sextic content

Set T=(F_X H_Y-F_Y H_X)/36, and in a coefficient chart put

    m_ij=(f_i G_j-f_j G_i)/3.

The m_ij are integral polynomials by (1). They satisfy

    m12=2m03, m23=2m14, m13=8m04,
    coeff(T)=(m01,2m02,5m03,20m04,5m14,2m24,m34).    (7)

For example, a Jacobian of two quartics has coefficient
4 sum_(i<j,i+j-1=k)(j-i)(f_iG_j-f_jG_i). Since H=3G,
(7) follows, proving T is universally integral. Let
c_T=A^3 coeff(T), the actual sextic coefficient-content ideal. Then

    (20)(w/3) subset c_T subset w/3.                 (8)

Equality holds at every prime away from two and five. Both ideals
are acquired explicitly; no equality at the exceptional primes is
assumed. The [sextic discriminant-tag readout](QUARTIC_SEXTIC_DISCRIMINANT_TAGS.md)
retains this content when normalizing its scalar tag denominator.

## 5. Priors and precise remaining step

The primary paper [Cremona--Fisher, On the equivalence of binary quartics,
Section 1](https://johncremona.github.io/papers/quartequiv.pdf) prints
exactly T as its classical sextic g6 and -H/3 as its quartic g4.
Its discriminant convention is27 times our ordinary Delta. It also
describes the quartic covariant pencil and its three quadratic-square
members. The sextic and pencil themselves are classical, not new.

The [spectral-pair note](QUARTIC_SPECTRAL_PAIR_BANK.md) already gives the
real selfadjoint quartic geometry and three geometric orthogonal pairs.
The [intrinsic quartic pencil](INTRINSIC_QUARTIC_PENCIL_VALUE_MODULES.md)
and [q-ordering supplier](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md)
already acquire fixed-degree coefficient/value modules and their exact
metrics. The [symmetry-shell](../../SYMMETRY_SHELL_MEASUREMENTS.md) and
[quartic-Hessian](QUARTIC_HESSIAN_TAG_ORDINARY_BALL.md) readouts already
use coprime homogeneous banks for finite fibres. No novelty for those
general principles is claimed.
Static searches found no saved exact plane-index calculation (4)-(8);
this is not a novelty claim about classical invariant theory.

The acquired plane and its small determinant give a joint
covariant correction, distinct from the scalar union S=b^-1.
More precisely, dualizing its saturated inclusion gives an acquired
surjective map Gamma_R^4 L -> P^vee. The reading ev_P(z^4) of an
original word is integral in P^vee, and its squared dual norm is at
most H_L(z,z)^4 at every embedding. A supplied reading determines
F(z) and G(z); their coprime quartic pair gives at most four directions
and four scales, hence sixteen original-space proposals, with the
zero reading corresponding only to z=0.

Complete bounded-ball listing in P^vee would therefore be sufficient,
with the ordinary-six moment bound retained. But P^vee has the SAME
R-rank two as the original source and a generally nonintegral metric.
Its acquisition and the determinant bound do not price that listing.
No theorem here turns its canonical filtration or a short plane vector
into a complete original ordinary-six supplier. The
[sextic tag route](QUARTIC_SEXTIC_DISCRIMINANT_TAGS.md) retains its
explicit measured contraction gate.

Final full saved repository-copy reviews: author PASS, root PASS,
proof auditor PASS, results auditor PASS. No frozen companion was changed.
