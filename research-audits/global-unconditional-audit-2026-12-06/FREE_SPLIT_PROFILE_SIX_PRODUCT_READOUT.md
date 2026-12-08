# Complete free split profile-six readout from a scalar product tag

**Status:** proved analytic construction; author, root, proof auditor
and Socratic peer completed full final saved-copy reviews: PASS,
including complete endpoint output and the final scope comparison.
No mathematical
program, experiment, import, build, producer or replay was executed.

For an acquired compatible SPLIT quadratic order, an original FREE
integral selfdual binary module has complete constant-profile-six
readout in bounded-error quantum polynomial time whenever

    D^18<2^n.                                        (1)

Here K=Q(zeta_(2n)), R=O_K, n>=4 is dyadic, and D is the absolute
norm of the RELATIVE discriminant of the actual order. The polynomial
exponent in the original written input size is fixed. The result
includes component values that were not assumed integral and retains
every original conductor condition. It is not an exact minimum theorem
or a construction of a split pair on an arbitrary input.

The product of the two coordinates, normalized by a unitary generator
of the original determinant line, becomes an integral coefficient word
of energy at most nine. Keeping this tag, rather than only its norm,
fixes the product of the two cofactor ideals. The local original-module
congruences then leave at most TWO joint allocations. One prescribed
generator and all root-of-unity phases complete each retained case.

## 1. Actual split data and determinant normalization

Supply the exact split presentation E=K x K with componentwise
conjugation dagger, an acquired order O of conductor f, its original
invertible O-ideal I, and beta=(beta_1,beta_2)>0 satisfying

    beta I I^dagger=Different(O/R)^(-1).              (2)

The actual map to the original lattice is retained. Its Hermitian
value is H(z,z)=beta_1 z_1 bar(z_1)+beta_2 z_2 bar(z_2).
Assume the original R-module I is FREE of rank two. No free basis
or principal projection ideal is supplied or required.

Let S=R x R and let J_i be the component ideals of I S. The actual
split-order identities are

    beta_i J_i bar(J_i)=f^(-1),
    det_R(I)=f J_1 J_2=:F,
    D=Norm_R(f)^2.                                   (3)

The determinant identity is in the chosen split coordinates. Locally
an invertible I is (a_1,a_2)O, whose determinant is p^c a_1a_2
when v_p(f)=c. These local identities give (3), including a
nonprincipal conductor. Dagger stability makes bar(f)=f. Thus

    beta_1 beta_2 F bar(F)=R.                         (4)

Freeness makes F principal. The dyadic positive-unit-square theorem
upgrades any generator to the prescribed norm, so the existing
deterministic Lenstra--Silverberg test acquires g with

    (g)=F,       beta_1 beta_2 g bar(g)=1.             (5)

Compatibility is exactly (4). Equivalently, the same test recognizes
this free-source gate on the original unitary determinant line;
failure declines the present theorem on a nonfree input. Over the
Dedekind ring R, a projective rank-two module with principal determinant
is free. No class-number-one assumption or free-basis search is used.
The determinant-line acquisition and unit normalization are the prior
operations in [quadratic minimum transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md)
and [mixed determinant profile exclusion](MIXED_DETERMINANT_PROFILE_EXCLUSION.md).

## 2. Every original word supplies an integral product tag

Let z=(z_1,z_2) be an ORIGINAL word with H(z,z)=6 and both coordinates
nonzero. Put

    gamma_i=beta_i z_i bar(z_i),
    y=z_1 z_2/g,       u=y bar(y)=gamma_1 gamma_2.     (6)

The gamma_i are totally positive and sum to the CONSTANT value six.
They have not been assumed integral. By (3)--(5),

    y in f^(-1),
    0<u<=9 at every embedding,
    q_0(y)=av_K(y bar(y))<=9.                        (7)

Let D(y)={r in R:r y in R} and H(y)=Norm_R(D(y)). Membership in
f^(-1) gives H(y)<=Norm_R(f)=D^(1/2). If y were nonintegral,
the [sharp denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md)
would give

    q_0(y) log_2 H(y)>=n/4.

Its range 1<H(y)<=2^n is valid here: (1) gives
H(y)<=D^(1/2)<2^(n/36)<2^n. But (7) would then require
H(y)>=2^(n/36), a contradiction. Therefore

    y in R,          q_0(y)<=9.                      (8)

This is the general scalar coefficient-energy theorem, not a
norm-one Frobenius bound. The strict inequality in (1) is retained;
no assertion at its equality boundary is needed.

Acquire every integer power-basis vector y of coefficient energy
at most nine. There are O(n^9) distinct candidates; enumeration by
at most nine signed coordinate atoms, including duplicates and
prefixes, is polynomial as well. For each nonzero y compute u=y bar(y)
and solve over K

    X^2-6X+u=0.                                      (9)

Retain both ordered roots gamma_1,gamma_2 when they lie in the real
subfield and are totally positive. All tests are exact. There are
at most two ordered pairs for a given y. Since u and the trace are
integral, every retained root in K belongs to the integrally closed
ring R. Thus (8)--(9) acquire the component values even when the
original codifferent presentation allowed nonintegral values.

## 3. The product tag leaves at most two joint cofactor allocations

For a genuine word define the integral maximal cofactors
B_i=(z_i)J_i^(-1). The candidate data fix

    T=(y)f,        D_i=(gamma_i)f,
    B_1 B_2=T,     B_i bar(B_i)=D_i.                 (10)

All these target ideals are integral, and T bar(T)=D_1 D_2.
Their support is acquired by the existing charged quantum integer
factorization and prime-ideal routines. We now impose necessary
valuation conditions from the ORIGINAL I, not only from I S.

At a base prime p let c=v_p(f). A local generator of I identifies
the membership condition with b_1=b_2 modulo p^c. If j_i=v_p(B_i),
this implies

    j_1=j_2 when min(j_1,j_2)<c;
    otherwise j_1,j_2>=c.                            (11)

Fix a conjugate pair p,bar(p), put s=v_p(T), s'=v_bar(p)(T), and
g_i=v_p(gamma_i)=v_bar(p)(gamma_i). The last equality uses reality
of the gamma_i. Write x=v_p(B_1). Then

    v_p(B_2)=s-x,
    x'=v_bar(p)(B_1)=c+g_1-x,
    v_bar(p)(B_2)=s'-x',
    s+s'=2c+g_1+g_2.                                (12)

Define the integer interval or singleton

    R_c(s)={s/2}, if s<2c and s is even;
    R_c(s)=empty, if s<2c and s is odd;
    R_c(s)=[c,s-c] intersect Z, if s>=2c.

The full local candidate set is

    x in R_c(s) intersection (c+g_1-R_c(s')).         (13)

It enforces nonnegativity at both primes and both necessary gluing
conditions. If either side is a singleton, there is at most one
choice. If both s,s'>=2c, write s=2c+r, s'=2c+r' and x=c+t.
Then t belongs to

    [0,r] intersection [g_1-c-r',g_1-c].

When nonempty its number of integers is
min(r,r',g_1-c,g_2-c)+1, and in particular at most

    min(g_1,g_2)+1 <= v_p(6)+1.                       (14)

The inequality follows from gamma_1+gamma_2=6 in R. At a prime
fixed by conjugation, the cofactor norms instead force
2j_i=c+g_i; reject odd parity or a product/gluing failure.

Thus every odd conjugate pair away from three has at most one
choice. The unique dyadic prime is fixed and also forced. For
dyadic n>=4 there are exactly TWO conjugate R-primes above three,
one pair, with v_p(6)=1. This is the explicit residue-degree
calculation in [split endpoint recognition](SPLIT_ENDPOINT_PROFILE_SIX_TEST.md).
Consequently (13)--(14) leave at most TWO global B_1 ideals, with
B_2=T B_1^(-1). Recheck integrality and both norm identities in(10).
These valuation conditions need not suffice for original membership;
that final check is retained below.

## 4. Exact phase and original-module recovery

For each retained B_1, the ideal J_1 B_1 satisfies

    (J_1 B_1)overline(J_1 B_1)=(gamma_1/beta_1)R.

One prescribed-generator test with target gamma_1/beta_1 therefore
either rejects this candidate or supplies z_1^0 with that exact
norm and principal ideal J_1 B_1. Every other such generator is
epsilon z_1^0 for a root of unity epsilon in K: their quotient
is an integral unit of absolute square one, hence a root of unity.
Enumerate all 2n roots epsilon and form

    z_1=epsilon z_1^0,
    z_2=g y/z_1.                                     (15)

Equation(10) gives (z_2)=J_2 B_2. Its Hermitian value is gamma_2
by(5)--(6). Nonetheless test both the exact value and membership
(z_1,z_2) in the ORIGINAL I, then apply the original coordinate
inverse and deduplicate. This retains every conductor residue
condition, not just the necessary valuations in(13).

For completeness, any original word contributes its y in(8), its
ordered roots in(9), and its B_1 in(13). The first generator test
then recovers z_1 up to one of the enumerated 2n phases, and (15)
recovers its EXACT z_2. Every accepted output is independently
checked. Failure of all candidates therefore certifies absence of
a mixed profile-six word on the successful arithmetic-acquisition
event. No unpriced phase, class or residue selector remains.

The omitted candidate y=0 is exactly the endpoint case z_1=0 or
z_2=0. Acquire the actual axis intersections I intersection(K x 0)
and I intersection(0 x K), and use the complete constant-profile-six
unary routine from [split endpoint recognition](SPLIT_ENDPOINT_PROFILE_SIX_TEST.md).
Its cofactor/parity tests and prescribed-generator calls are already
polynomial, including nonprincipal axis ideals. For COMPLETE output,
retain both possible cofactor ideals at three, instead of the one-call
decision/search shortcut. Alternatively transport a successful generator
to the other cofactor by the norm-one ratio
(1-sqrt(-2))/(1+sqrt(-2)), in the direction matching the two ideals.
Include all root phases for each ideal and original membership checks.
The extra constant number of endpoint calls changes no cost bound.
Combining the endpoints and
(15) lists the ENTIRE original constant-profile-six shell.

## 5. Acquisition, heights and all failed-branch costs

The input consists of the written actual split order, original
invertible ideal and metric, with their coordinate map. Their earlier
acquisition costs are those of
[whole-lattice quadratic transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md);
this theorem does not acquire such a split presentation on every
binary input. Given this presentation, conductor/ideal arithmetic,
the determinant-line test, exact field roots, positivity and original
membership have fixed polynomial written-bit costs.

The gate (1) is an exact integer-power comparison. The coefficient
bank in(8) has O(n^9) distinct entries and a polynomial number of
duplicate/prefix trials. Every coefficient has absolute value at
most three and support at most nine. Multiplication to u, quadratic
root extraction in K, and all retained value descriptions have
polynomial written height. The generator g and the later prescribed
generators have the existing algorithm's polynomial output-height
bound in the written original order, ideal and target.

For each retained y and ordered value pair, acquire the prime data
of (10) by quantum factoring and standard finite-field/ideal
arithmetic. The norms being factored have polynomial bit length;
no enumeration of a residue field or all prime orientations occurs.
Computing interval endpoints in(13) is polynomial even when a
conductor exponent is large. The proof bounds the number of
retained baselines by two, not merely their description length.
Each baseline uses one prescribed-generator call and at most 2n
phase/original-membership trials. Every rejection is included in
these bounds. Amplify the polynomial number of bounded-error
arithmetic calls to give the stated overall success probability.

Thus all decision, search and complete-output work has a fixed
polynomial exponent in n and beta_in, the ORIGINAL written bit
length. A norm value alone would lose T=(y)f and would not justify
the bound of two. It is the integral scalar PRODUCT tag that
simultaneously supplies the value and couples the allocations.

## 6. Prior credit and limits

The determinant normalization extends the positive mixed-product
measurement in [mixed determinant exclusion](MIXED_DETERMINANT_PROFILE_EXCLUSION.md).
The scalar integrality step uses the general
[sharp denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md).
The local gluing inequalities are the
[conductor-free allocation inequalities](CONDUCTOR_FREE_VALUE_ALLOCATION_READOUT.md),
now intersected with an acquired product ideal instead of enumerated
independently. The prescribed-generator and root-phase operations
are the existing unary interfaces. The new composition gives all
free split profile-six values under(1), without an integral-value
premise or a separate value-bank oracle.

This includes the D^324<2^n corollary of the earlier split pair-family processor in
[primitive unary readout](PRIMITIVE_SPLIT_UNARY_READOUT.md#10-complete-free-source-readout-for-the-split-pair-family)
under a weaker full-discriminant gate. That processor's separately
stated two-gate regime retains its own scope. Its primitive n>=16 exclusion
under D_odd^4<=2^n remains valid; it does not exclude other profile-six
values returned here. The present theorem covers neither nonfree
determinant classes, nonsplit quadratic orders, arbitrary discriminants
nor arbitrary numerical minima. A profile-six word need not be a
minimum. The unrestricted unconditional global QP theorem remains open.

## Review record

Author, root, proof auditor and Socratic peer: full final saved-copy
reviews PASS through(15), including both endpoint cofactor allocations,
all phases, original-module recovery and the final scope comparison.
