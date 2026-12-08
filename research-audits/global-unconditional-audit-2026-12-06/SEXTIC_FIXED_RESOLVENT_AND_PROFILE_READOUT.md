# Exact cubic profile readout and the fixed source resolvent

**Review status:** author, root, proof auditor and Socratic peer completed
full saved reviews of this final repository copy through (12), all PASS.
The source is frozen; only this factual review record followed those reviews.
No mathematical program, experiment, verifier, build or replay was run.

This gives exact profile constraints and fixed-resolvent decoding for a
supplied sextic tag pair. The calibrated decoder has at most 4, 12, 16 or 96
original-word proposals according to the cubic algebra type. The actual
reading-span index is at most 64, and the canonical discriminant excludes
nonzero words on the sextic-Hessian divisor W=0, including projective sources.
These results do not acquire a valid bounded reading or solve the global
minimum problem.

## 1. Source and normalization

Use the free integral selfdual Hermitian binary source and canonical rank-four
quartic branch of [the sextic note](QUARTIC_SEXTIC_DISCRIMINANT_TAGS.md).
Write K=Q(zeta_(2n)), n>=4 dyadic, R=O_K, C=A F, I=I_cl(F), J=J_cl(F),
Delta=disc(F), H=Hess(F), T=Jac(F,H)/36, and W=Hess(T)/5.
The determinant orientation is unitary, F is U-real and squarefree, and J is
nonzero. For an original word z put

    s=T(z)^2/Delta,   t=W(z)/Delta,   h=H_L(z,z).

Here av is normalized absolute trace on the real coefficient field and
q0(x)=av(x bar(x)). The symbol pi denotes 1-zeta_(2n).

The published SU(2) normal form gives, at every complex embedding,

    f=XY(X^4-Y^4),  b8=X^8+14X^4Y^4+Y^8,
    s=4f^2,  t=-20b8,  h=|X|^2+|Y|^2.                 (1)

The chart is an archimedean unitary chart, not an asserted integral K-basis.

## 2. A cubic determines the full Hermitian profile

Set q1=2XY, q2=X^2-Y^2, q3=i(X^2+Y^2), and Qi=qi^2. Direct expansion gives

    sum Qi=0,  sum_(i<j) QiQj=t/20,  product Qi=-s.

Consequently the Qi, with multiplicity, are the roots of

    C_(s,t)(Z)=Z^3+(t/20)Z+s.                         (2)

The Bloch vector u=(2Re(X barY),2Im(X barY),|X|^2-|Y|^2) has squared length
h^2. Up to permutation, |qi|^2=h^2-ui^2. Therefore

    h^2=(|Q1|+|Q2|+|Q3|)/2.                          (3)

Every geometric fibre has the same Hermitian profile. There is no distinct-root
assumption. Indeed every complex pair (s,t) has a preimage: choose roots Qi of
(2), choose square roots qi, and use sum qi^2=0. Set
X^2=(q2-iq3)/2, Y^2=(-q2-iq3)/2. If X is nonzero choose Y=q1/(2X);
otherwise q1=0 and a square root for Y suffices. Both tags in (1) result.
Thus no nonzero polynomial in the two holomorphic tags alone vanishes on all
geometric readings.

All exceptional cases are retained:

* s=t=0 gives only the zero word.
* s=0, t nonzero gives roots 0 and +/-sqrt(-t/20), so h^4=|t|/20.
* t=0, s nonzero gives h^2=(3/2)|s|^(1/3).
* A repeated nonzero root gives (Z-a)^2(Z+2a), t=-60a^2, s=2a^3 and h^2=2|a|.

For a supplied pair, fixed-degree algebraic root isolation and positive real
square roots at each embedding evaluate (3) exactly. Equality or inequalities
against a supplied algebraic profile use exact embeddingwise comparisons,
including boundary cases. The cost is polynomial with a fixed exponent in the
source, pair and profile written bits and n. This does not assert an algorithm
for comparing a sum of n unrelated radicals before decoding. Final original-word
energies are computed in the original field. This prices a filter, not acquisition.

## 3. Mixed Bloch equations and a joint coercive inequality

Put S=h^2, Ui=ui^2, p=sum_(i<j)UiUj, r=product Ui, and

    a=T(z)bar(T(z))/Delta=|s|,   B=t bar(t)/400.

Then direct expansion of (1) gives

    a=Sp-r,   B=(S^2-p)^2-12Sr,
    p^2-14S^2p+S^4+12Sa-B=0.                         (4)

For example, set M=U1+U2, V=U3 and b=U1U2. Expansion of |b8|^2 is
(S^2-MV)^2-(14SV+2M^2)b+b^2; substitute p=b+MV and r=bV.
The physical interval is 0<=p<=S^2/3, 0<=r<=S^3/27. For h>0 the
quadratic in (4) has derivative 2p-14S^2<0 on that interval, so its physical
root is unique. Equivalently (7S^2-p)^2=48S^4-12Sa+B.

There is also the joint bound

    h^8 <= |t|^2/400+(27/8)h^2|s|.                  (5)

Indeed eight times the difference of the right side and S^4 equals
41(p^2-3Sr)+11p(S^2-3p), nonnegative for Ui>=0. Equality occurs at an axis
and at U1=U2=U3. With M8=av(h^8), averaging and Cauchy/Jensen give
M8<=q0(t)/400+(27/8)sqrt(q0(s)) M8^(1/4).

These mixed quantities are defined over the real coefficient field. Intrinsically
take b(z)=2zz^*-h Id in the real trace-zero selfadjoint endomorphism space,
with half-Hilbert--Schmidt metric. Its squared norm is h^2. Transport this
space to the real spin-one space by the determinant orientation; this requires
no K-orthonormal frame. The real spectral operator A0 has simple spectrum. Then
the element <b,adj(lambda-A0)b>/chi'(lambda) in the real cubic algebra has
components Ui; its symmetric traces give p and r. This also displays the
projector denominators: positivity does not make p or r integral. If a_tag is
the exact common denominator from the sextic note, integral real structure
preserves the T-value ideal, hence a lies in a_tag^-1; one only has the automatic
B in (400)^-1 a_tag^-2. These are necessary mixed constraints, not image
surjectivity or an integral reading supplier.

## 4. The fixed source cubic, with exact inverse and coefficient module

Let E=K[phi]/(phi^3-3I phi+J) and kappa=phi^2-I. Since Delta is nonzero,
kappa is a unit of this etale K-algebra. Define

    theta_z=(4phi F(z)-H(z)/3)/kappa in E.            (6)

Its three geometric components are exactly the Qi in (2). Here is a direct
normalization check using [the published spectral operator](QUARTIC_SPECTRAL_PAIR_BANK.md).
On binary squares,
the determinant pairing B has orbit-basis matrix [[0,0,1],[0,-2,0],[1,0,0]].
For the selfadjoint source operator A0 its characteristic polynomial is
chi(lambda)=lambda^3-(I/12)lambda-J/216. For v=z^2, direct coefficient
identities are B(v,v)=0, B(v,A0v)=F(z), B(v,A0^2v)=H(z)/72.
The adjugate is A0^2+lambda A0+(lambda^2-I/12)Id. Thus

    -2 B(v, adj(lambda-A0)v)/chi'(lambda)
       =-[2lambda F(z)+H(z)/36]/chi'(lambda),

which is (6) under phi=-6lambda. In a standard U-real quadratic orthonormal
frame the covectors are i qi/sqrt(2), explaining the minus-two sign.
Consequently Tr(theta_z)=0 and its multiplication characteristic polynomial is
exactly (2).

Lagrange sums for phi^3-3I phi+J give
sum 1/kappa=sum phi/kappa=0, sum phi^2/kappa=3 and sum phi^3/kappa=0.
They supply the inverse

    F(z)=Tr(phi theta_z)/12,
    H(z)=-Tr(phi^2 theta_z).                         (7)

Thus Theta:(u,v) -> (4phi u-v/3)/kappa identifies the F,H reading plane with
the trace-zero plane E0. This is a rank-two K-space, not an enlarged cubic
ideal. One explicit containing module is
kappa^-1(4phi A^-1+A^-2), since H/3 has integral quartic coefficients in
the indicated twist.

Let P be the actual [saturated quartic covariant plane](QUARTIC_COVARIANT_PLANE_SATURATION.md),
let M=Theta(P^vee), and let V be the R-span of all theta_z for z in L.
Saturation makes restriction from the projective divided-power module onto
P^vee surjective. The degree-four q-ordering factorial bound then gives

    pi^3 M subset V subset M,   [M:V]<=2^6=64.       (8)

Indeed the largest binary total-degree-four factorial valuation at the unique
dyadic prime is w_2(4)=3; odd residue fields have more than four elements.
The [existing q-ordering supplier](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md)
acquires this exact simultaneous value module
using the 15 total-degree-at-most-four binary features and polynomial-bit HNF.
Equation (8) concerns the module span of evaluations, not the nonlinear set
of evaluations or a short representative of any prescribed reading.

The covector Gram of the Qi has diagonal 8/3 and off-diagonal -4/3, namely
four times orthogonal projection onto the trace-zero coordinate plane. Hence
the inherited dual metric has the exact formula

    ||ev_P(z^4)||^2=(1/4)sum |Qi|^2=(h^4-p)/2,
    h^4/3 <= ||ev_P(z^4)||^2 <= h^4/2.               (9)

This gives a normalized reading metric on the same rank-two module. It is
generally nonintegral; (8) and (9) do not supply its bounded ball.

## 5. Exact filters, finite decoding, and the W-zero exclusion

For a supplied (s,t), factor (2) in each field component of the fixed algebra
E. There are at most 27 raw component tuples of roots. Retain only elements
theta whose multiplication characteristic polynomial is (2). At most six
remain: their geometric coordinates are permutations of the root multiset.
This handles repeated roots and reducible E without exceptions. Recover the
two quartic readings by (7), then use the coprime F,H fibre: at most four
directions and four scales, hence at most 16 vectors per theta and at most
96 overall. The zero theta gives only z=0. Test exact original K-rationality,
membership in L, both tags, and the desired energy/profile. Fixed-degree field
factoring, all rejected tuples and every original-membership test have a fixed
polynomial written-bit cost per supplied pair.

If E is a cubic field, a nonzero theta of trace zero is not in K, so it
generates E. Thus a nonzero actual reading requires (2) to be irreducible and
K-isomorphic to E. Roots inside E test this without a general isomorphism
oracle. There are one or three such roots according as E is non-Galois or
cyclic. The proposal counts improve to 16 or 48, respectively. These tests
reject repeated cubics and s=0 in the field case.

For any E, a necessary discriminant condition is

    [-4(t/20)^3-27s^2]/Delta in K^2 union {0}.        (10)

This follows by comparing the trace discriminants of 1,theta,theta^2 and a
fixed basis of E; disc(chi)=Delta/64. Zero covers a nongenerating theta.

For the actual canonical source there is a further exclusion: t=0 is
impossible for a nonzero K-word. Then s is nonzero, so Z^3+s is separable
and theta generates the whole etale E, even if E is reducible. Its discriminant
squareclass is -3, whereas disc(phi^3-3I phi+J)=729Delta. Since -1 is a
square in K, Delta/3 is a K-square. At every prime above 3 the integral
discriminant image ideal d=(Delta)A^6 therefore has an odd nonnegative
valuation, hence at least one. Thus d subset (3) and N(d)^(1/n)>=3.
The [canonical discriminant inequality](CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md)
N(d)^(1/n)<=32/96^(3/5)<3 contradicts this.
This last argument uses the actual canonical discriminant bound; it is not a
statement about arbitrary squarefree binary quartics.

The W-zero exclusion alone also holds for a projective integral selfdual
binary source without an integral unitary determinant generator. In a rational
chart write det(L)=D omega and C=A F. A local chart with determinant u omega
and local line generator aF has discriminant a^6 u^12 Delta, so the actual
integral discriminant image is d=(Delta)A^6D^12. Its root norm has the same
canonical upper bound. The divisor W=0 is chart invariant; the resulting
value cubic Z^3+s has distinct roots, identifies the source three-axis Galois
action as above, and forces
the same discriminant squareclass. The additional ideal valuations are even,
so the contradiction at every prime above 3 is unchanged. This extends only
the zero exclusion: the profile formulas, acquired modules and decoding costs
elsewhere in this memo retain the free unitary-oriented source hypothesis.

## 5a. A calibrated quadratic-root decoder

The preceding quartic-fibre decoder has a sharper alternative. Choose two
K-independent original words y1,y2. The nonzero degree-six polynomial
T(y1+j y2) cannot vanish at all seven integers j=0,...,6. Select such a y
with T(y) nonzero; this uses original words of polynomial written height and
does not require y to be short. Then c=theta_y is a regular element of E,
because its geometric components are qi(y)^2, all nonzero.

Over the splitting field, theta_z/c is the square of the quadratic polynomial
with components qi(z)/qi(y). This square root is uniquely normalized by
R_y(y)=1 in every component, and therefore descends to E. Thus

    theta_z/c=R_y(z)^2,
    B_y:Gamma_K^2(KL) -> E,  B_y(z^2)=R_y(z),       (11)

is an acquired K-linear isomorphism. Indeed the three qi are a basis of
binary quadratics, and dividing each by the nonzero qi(y) preserves that
fact. More explicitly, put G=(4phi F-H/3)/3 and use the fixed biquadratic
F_CF(z,y) of Cremona--Fisher Lemma 1, which satisfies
F_CF(z,y)^2=G(z)G(y) and F_CF(y,y)=G(y). Then
R_y(z)=F_CF(z,y)/G(y), acquired by the displayed constant-size coefficient
formula in that lemma. Existence and descent here are exact; no variable-degree
polynomial square-root oracle is used. This normalized-square property is
classical prior content.

For each retained theta in Section 5, enumerate all w in E satisfying
w^2=theta/c, invert B_y, and test whether the resulting symmetric tensor
is z^2 for a K-vector z. A nonzero tensor requires rank one and a K-square
diagonal scalar; it yields at most two vectors. The zero tensor yields only
zero. All original lattice, tag, and energy/profile checks remain mandatory.

For a nonzero supplied pair the resulting complete upper bounds are

    E non-Galois cubic field:  at most 4 words;
    E cyclic cubic field:     at most 12 words;
    E=K x quadratic field:    at most 16 words;
    E=K^3:                    at most 96 words.     (12)

For the mixed case a separable candidate cubic has at most two retained theta;
a repeated candidate has at most one. There are at most four componentwise
square roots. The split case has at most six theta and eight square roots;
the field cases have one or three theta and at most two square roots. Zero
components reduce these counts, and the all-zero pair is treated separately.
Every calibration, failed root, inverse-map test and original check has fixed
polynomial bit cost. Formula (12) sharpens supplied-reading decoding only.

## 6. Prior content, costs, and the remaining acquisition task

[Cremona--Fisher, *On equivalence of binary quartics*, Sections 1--2](https://johncremona.github.io/papers/quartequiv.pdf)
already supplies the
classical irrational quartic G=(4phi F-H/3)/3 and Norm(G)=T^2.
Our theta is its derivative normalization 3G/(phi^2-I), with the profile,
fixed-source module and original-word filters made explicit.
[Shephard--Todd, *Finite unitary reflection groups*, Section 6 Table V and
Section 7](https://mathweb.ucsd.edu/~nwallach/shephard-todd.pdf) identifies
the pair f^2,b8 as fundamental invariants of G13, order 96, of degrees 12
and 8. This is G13, not G8. The elementary null-cone calculation above already
proves the needed geometric surjectivity without importing a quotient oracle.

The [q-ordering](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md) and
[finite-fibre algorithms](../../SYMMETRY_SHELL_MEASUREMENTS.md) used here are
existing suppliers. A [bounded-average integral positive-profile bank](COHEN_SPARSE_POSITIVE_PROFILES.md)
can supply h, and (2)--(12) then give exact additional tests. They do not acquire
s,t or theta. Sparse tensor/RANSAC priors price finite tests of a supplied
dictionary or written equation system; no uniform probability of a genuine
canonical reading or successful sparse support has been proved here.

All per-pair operations above have fixed polynomial original/pair-bit exponent.
Any external bank must also charge its size, every rejected reading and all
failure amplification. No uniform passing contraction, surjectivity onto actual
integral readings, global optimizer or impossibility theorem is claimed.
Previously frozen repository documents are unchanged.

All four full saved final repository-copy reviews through (12) are PASS.
The source is frozen and released for the authorized publication batch.
