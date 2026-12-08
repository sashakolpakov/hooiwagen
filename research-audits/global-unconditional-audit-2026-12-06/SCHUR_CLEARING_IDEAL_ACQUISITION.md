# Actual Schur clearing ideals and complete bounded-house acquisition

Analytical audit, 2026-12-08. Author, parent, Socratic peer and results-audit
full repository-copy reviews through (12), Sections 1–6: PASS, no corrections.
Mathematical body frozen after all four final-copy reviews. No mathematical
program, experiment, verifier, build, import or replay was used.

The actual orthogonal image has an exactly acquired fractional scalar
clearing ideal. On a selfdual original lattice this ideal is integral and
equals the annihilator of the saturated frame's discriminant module.
Consequently the existing Fourier bank already lists every positive
clearing scalar of a specified house. Doubling gives an unconditional
algorithm measured by the smallest such house, without a uniform bound on
that parameter. A separate contraction argument prices a fractional bank
for general integral inputs.

## 1. The actual image and its exact scalar ideal

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=Z[zeta_(2n)], and let (L,H) be a
positive integral projective R-lattice of rank r. H is linear in its first
variable, and q(x)=av_K H(x,x). Supply a proper nonzero K-subspace W of
K L, and let P be the H-orthogonal projector onto W^perp. Set

    M=L intersection W,  N=L intersection W^perp,  Y=P L.

These are the original saturated intersections and the ACTUAL projected
module. No overideal is substituted for Y. Define the fractional R-ideals

    V(Y)=sum_(y,z in Y) R H(y,z),
    C(Y)=(R:V(Y))=V(Y)^(-1).                         (1)

The value ideal is nonzero and fixed by conjugation. Therefore C(Y) is
also fixed by conjugation. For every scalar c in K,

    c in C(Y)  iff  c H(Y,Y) subset R.

In particular, the valid positive metric corrections are precisely the
totally positive real elements of C(Y). Here positivity is an additional
cone condition, not part of the definition of the fractional ideal.

All of (1) is acquired in polynomial bit time from the written input and
W. Compute P by exact field linear algebra; compute the image of the
original ordinary basis by integer normal forms; generate V(Y) from its
finitely many pairings and their scalar translates. Ideal inversion, or
equivalently the simultaneous coefficient-integrality conditions cV(Y)
subset R, acquires C(Y) without factoring ideals or finding generators.
The ranks and intermediate heights are polynomial in the written input.

For a totally positive c with house(c)<=T, every original word satisfies

    av_K(c H(Px,Px)) <= T q(x).                       (2)

Thus the complete original cap-B ball projects into the corrected cap-TB
ball. This uses the actual original metric and pointwise contraction by
P. It makes no claim that a corrected projected minimum is the projection
of an original minimum.

The determinant of any integral frame spanning W is a positive element
of C(Y), by the already proved Schur identity. Hence C(Y) contains
positive integral elements even without selfduality. Alternatively every
nonzero fractional ideal contains a positive rational integer.

Prior: [actual Schur image and determinant correction](HS_FRAME_SCHUR_RECURSION.md).

## 2. Complete integral correction banks and measured doubling

Fix a written rational T>=1. Apply the existing complete Fourier-prefix
bank at integer budget ceil(T), and retain exactly the candidates c with

    c in C(Y) intersection R,  c=bar(c),
    every real conjugate of c strictly positive and at most T.     (3)

Every desired c has A_K(c)=av_K(c)<=house(c)<=T, so it occurs in this
bank. Ideal membership, reality and the embedding inequalities are exact
polynomial-bit tests. Real-root isolation handles equality at T without
a numerical tolerance assumption. All surplus prefixes and failed
candidate tests are charged by the prior bank bound. The result is the
ENTIRE integral positive clearing bank of house at most T, at cost

    2^{O((1+T^2) log^2(2n))} poly(written input + bits(T)).          (4)

Define the intrinsic measured parameter

    A_int(C)=min{house(c): c in C intersection R,
                         c totally positive}.                    (5)

The minimum exists: a positive integer belongs to C, bounded-house
integral sets are finite, and every nonzero algebraic integer has house
at least one. Run (3) at T=1,2,4,... and stop at the first nonempty bank.
The last T is at most 2 A_int(C), with equality unnecessary; all preceding
costs are absorbed into (4) at this scale. This is an unconditional
acquisition algorithm of cost

    2^{O((1+A_int(C)^2) log^2(2n))} poly(original written bits).

It returns a scalar with house at most 2 A_int(C). Its accepted
power-basis coefficients have magnitude at most T, so their bit lengths
are polynomial in n and log(2+T). A positive integer in the acquired
ideal gives a polynomial-bit upper witness for log A_int(C). The fixed
polynomial exponent on the original written input does not depend on
the numerical house. No uniform polylogarithmic bound on A_int(C) is
asserted. In particular this is not a uniform QP correction theorem.

Prior: [complete Fourier-prefix scalar list](../../FOURIER_SQUARE_RECOVERY.md#listing-algebraic-integers-with-bounded-mean-absolute-value).

## 3. Selfdual inputs: dual projection and the gluing annihilator

Now assume L=L^#, where X^#={z:H(z,X) subset R} in its ambient Hermitian
space. Orthogonality gives the exact identity

    Y^#=L^# intersection W^perp=N,  hence Y=N^#.        (6)

For example, H(z,Px)=H(z,x) for z in W^perp proves the first equality;
double duality of projective lattices proves the second. Likewise the
projection of L onto W is M^#. Since M,N subset L and L is integral,
both M subset M^# and N subset N^#.

The two projection maps induce R-module isomorphisms

    L/(M direct_sum N) ~= M^#/M ~= N^#/N.              (7)

Surjectivity is the preceding actual-image identity. For the first
projection, a class has image in M precisely when subtracting that
element of M leaves an original element of W^perp, hence of N. This
proves the kernel assertion; the other projection is identical.

Using (6), the full fractional clearing ideal satisfies

    C(Y)={c in K: cY subset N}
        =Ann_R(Y/N)=Ann_R(M^#/M) subset R.             (8)

To justify the apparently stronger restriction c in R, cY subset N
subset Y implies that c is a scalar endomorphism of the nonzero full
R-lattice Y. The determinant trick makes c integral over R; R is
integrally closed, so c belongs to R. For c in R, the annihilator
description is immediate. Thus (8) accounts for ALL rational scalar
corrections, not just the integral ones searched in Section 2.

This proof works in every rank, with nonfree M and N. It avoids choosing
a local chart at only one prime of a conjugate pair. One may acquire the
finite quotient in (8) and its annihilator by integer normal forms and
scalar-multiplication conditions, again without ideal factorization.

## 4. Binary value ideals and cancellation beyond the determinant

For an integral Hermitian line U=(J,alpha), let a=alpha J bar(J) subset
R. Directly,

    U^#=a^(-1) U,  Ann_R(U^#/U)=a,
    V(U^#)=a^(-1).

The annihilator equality follows locally because U is locally free of
rank one. Consequently for a selfdual binary original L and a saturated
line M,

    V(M)=V(N)=a,  V(Y)=a^(-1),  C(Y)=a.               (9)

In particular a is the common line-value ideal, not merely a determinant
upper bound. If x in M is nonzero, write M=J in a rational line chart
and B_x=(x)J^(-1), an integral ideal. With h=H(x,x),

    (h)=a B_x bar(B_x).

Hence h belongs to a and Norm(a)^(1/n)<=av_K(h)=q(x). A small mean or
ideal norm by itself does not give a polynomial bound on the house of a
positive element of a; no such implication is used here.

More generally, if the saturated M is free with Hermitian Gram Q, put
d=det Q and let j be the R-ideal generated by all entries of adj(Q).
The scalar annihilator in (8) is

    C(Y)=(d) j^(-1),                                 (10)

because cM^# subset M is equivalent to every entry of cQ^(-1) being
integral. This is an integral ideal. It is generally the annihilator,
not the zeroth Fitting ideal or the full determinant ideal. For example
Q=h I_t gives j=(h^(t-1)) and C(Y)=(h), cancelling t-1 powers of h.
The determinant of a supplied nonsaturated frame still lies in C(Y),
but need not generate it.

## 5. General fractional corrections: an explicit contraction bank

This optional branch applies to (1) without selfduality. Put

    f=(R+C(Y))^(-1)=R intersection V(Y),

an integral ideal, so C(Y) subset f^(-1). For a dyadic m between 2 and
n, set R_m=Z[zeta_(2m)], a=f intersection R_m and N=Norm_(R_m)(a).
Fix a written rational A>=1 and test N^2<=A^m exactly. Then

    C(Y) subset f^(-1) subset a^(-1)R
         =direct_sum_(j=0)^(n/m-1) zeta^j a^(-1).     (11)

The standard power-basis blocks are orthogonal for q_0=av_K|.|^2.
Every nonzero block has q_(0,m)>=N^(-2/m)>=1/A, by the norm of the
integral ideal (z)a and AM--GM. Thus every c of house at most T occupies
at most floor(A T^2) blocks.

Here is a complete, explicitly charged base list. Enumerate the N
cosets of a^(-1)/R_m and center each representative coefficient in
[-1/2,1/2). A point of q_(0,m)<=T^2 has each coefficient of absolute
value at most T. Its integer correction therefore lies in
[-ceil(T+1/2),ceil(T+1/2)] in every coordinate. There are at most

    N (2ceil(T+1/2)+1)^m <= (7T sqrt(A))^m

trials for T>=1. Exact radius checks remove surplus points. Place
nonzero base points in at most min(floor(A T^2),n/m) distinct blocks,
then apply the ORIGINAL C(Y)-membership, reality, total positivity and
house tests. This lists every fractional positive clearing scalar of
house at most T at cost

    exp(O(A T^2 [log(2n)+m log(2AT)]))
             poly(original written bits + bits(A,T)).              (12)

All cosets, coordinate trials, placements, duplicates and rejected
original-membership branches are included. The quotient has exponent
dividing N, so centered representatives have denominator dividing N;
bounded corrections and assembly keep polynomial written height. The
original-bit exponent is absolute. This is QP when A,T,m are polylog(n),
but none of those numerical gates is automatically small. At m=n a
sufficient A always exists, giving only an explicitly priced fallback.

This is the radius-T generalization of the already published
[contraction and centered-coset construction, Section 7](FRACTIONAL_SPLIT_PRODUCT_TAG_REDUCTION.md#7-a-measured-contraction-supplies-the-complete-tag-ball).
No CVP, class oracle, principal generator or ideal factorization is
hidden in (12).

## 6. Scope, prior shortcuts and the remaining arithmetic

The value ideal is unchanged by an isometric scalar chart change. In a
rank-one projected chart (J,beta), it is beta J bar(J), and an integral
scalar correction only requires c beta J bar(J) subset R. Scalar
selfdualization is the stricter equality c beta J bar(J)=R. Isometric
unitary normalization therefore does not itself manufacture a small
positive clearing scalar. See the prior
[metric/value-ideal distinction](ALL_METRIC_NORMALIZATION_SCOPE.md).

For free selfdual binary inputs, an acquired integral unitary
determinant orientation already pairs any original anchor with an
equal-energy orthogonal original mate. The existing
[known-anchor two-reading theorem](../../SYMMETRY_SHELL_MEASUREMENTS.md#one-known-vector-in-ring-rank-two)
then completes the ball without a Schur correction. The present ideal
identity is not a new acquisition theorem for that special case.

The contribution here is the application of standard duality and
discriminant-module gluing to the exact actual-image annihilator,
together with an already priced complete scalar bank. There
is no claim that arbitrary original minimum profiles have sparse
coefficients, that A_int(C) is polylogarithmic, or that the fractional
contraction gate must pass at small parameters. A useful small scalar
gives the rigorous cap (2); finding such scalars is completely priced
by (4) or (12) at their displayed parameters. A uniform bound making
these costs affordable on every relevant input remains unproved.

Review record: author, parent, Socratic peer and results-audit full
repository-copy reviews through (12), Sections 1–6: PASS, no corrections.
The mathematical body is frozen. Only this factual header/footer changed
after the final independent reviews.
