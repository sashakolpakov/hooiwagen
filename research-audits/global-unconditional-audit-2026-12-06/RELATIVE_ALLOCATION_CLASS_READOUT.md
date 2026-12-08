# Reading an entire scalar-ideal allocation class at once

For a fixed positive relative value of trace six, all maximal allocations
that differ by extension of a unitary ideal from the dyadic base field
can be processed together in polynomial time after the written arithmetic
input has been acquired. One deterministic class correction and one
prescribed-generator test over the quadratic algebra acquire a polynomial
bank of original K-lines. Existing unary profile-six readout lists their
complete shells. Exact valuation filters retain arbitrary outside pins.

In particular, the shared orientations at unramified, value-unit
conductor primes need not be enumerated. This is a priced completion
operation for those choices, including nonprincipal input ideals. It does
not bound all remaining relative allocation classes, acquire an arbitrary
positive value, or prove uniform quasipolynomial exact SVP.

The subsequent
[ramified squareclass companion](RAMIFIED_ALLOCATION_SQUARECLASS_READOUT.md)
also processes all exchanged ramified allocation ranges. Together the
two operations give polynomial readout for the central value gamma=3
on any acquired compatible quadratic CM order, with arbitrary conductor
and nonprincipal I. General unramified allocation classes of noncentral
values and unrestricted numerical minima remain outside that conclusion.

Author, root, proof auditor and as-of auditor completed full saved-text
reviews of sections1--7 with PASS. No mathematical program, experiment,
producer, verifier, import, build or replay was executed.

## 1. Exact input and the allocation equivalence

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, and E/K a quadratic etale CM
algebra with positive involution dagger extending conjugation on K.
Let S be its maximal order, componentwise when E=K x K. Retain the
actual order O, its invertible ideal I, positive beta and exact map to
the original integral Hermitian binary lattice:

    beta I I^dagger=Different(O/R)^(-1),
    H(z,z)=Tr_(E/K)(beta z z^dagger).                 (1)

The original ordinary energy is av_K H(z,z). Original I membership is
retained throughout; replacing it by IS is not an acceptance test.

Give a regular, positive, dagger-fixed value gamma with

    Tr_(E/K)(gamma)=6,
    A=(gamma)Different(O/R) integral and invertible,
    A_S=AS,  I_S=IS,  w=gamma/beta.                   (2)

An original word z with beta z z^dagger=gamma has maximal cofactor

    B_z=(z)I_S^(-1) subset S,
    B_z B_z^dagger=A_S.                              (3)

The maximal-order completion, roots-of-unity handling and original
membership are already established in
[MAXIMAL_ORDER_PROFILE_READOUT](MAXIMAL_ORDER_PROFILE_READOUT.md).
Here choose any written baseline maximal allocation B_0 satisfying (3).
For two allocations define

    B ~ B_0 iff B/B_0=C S for a fractional R-ideal C
                    with C bar(C)=R.                 (4)

This is equality up to an EXTENDED ideal, not just equality of ideal
classes in E. There is no support restriction on C in (4). Section4
retains additional pinned valuations after the complete readout.
If no baseline allocation exists, the fixed value is impossible by (3).

The processor lists every original word of value gamma whose maximal
allocation lies in (4). It has O(n^2) proposals before deduplication,
with every rejected proposal charged.

## 2. A deterministic unitary class correction in K

Set

    J_0=I_S B_0,  J_0 J_0^dagger=wS,
    N_0=Norm_(E/K)(J_0),  x=[N_0] in Cl(R).            (5)

Relative ideal norm is multiplicative, including in the split algebra.
Taking norms gives

    N_0 bar(N_0)=Norm_(E/K)(w) R,
    bar(x)=-x.

If an original word has B_z=B_0 C_*S as in (4), taking norms of
(z)=J_0 C_*S gives

    2[C_*]=-x.                                      (6)

The dyadic class group has odd order, so (6) has a unique solution.
Moreover x belongs to the image of 1-conjugation: its unique half y
in the odd group satisfies x=(1-conjugation)y. Thus the odd relative
class number h_minus annihilates x. This does not assume class number one.

The prior deterministic supplier
[DETERMINISTIC_HALF_FIELD_FACTORS](../dyadic-single-row/DETERMINISTIC_HALF_FIELD_FACTORS.md)
and its
[independent arithmetic/height audit](../dyadic-single-row/DETERMINISTIC_HALF_FIELD_FACTORS_AUDIT.md)
compute h_minus by a polynomial-size integer resultant and materialize
reduced ideal powers without expanding a huge principal multiplier.
Choose e and a reduced integral representative A_0 with

    4e=-1 mod h_minus,  [A_0]=e x,
    C_0=A_0/bar(A_0).                                (7)

For h_minus=1 take e=0. The n=4 case is fixed degree with h_minus=1;
the cited general displayed supplier applies for n>=8. Then

    C_0 bar(C_0)=R,
    [C_0]=2e x=-x/2=[C_*].                           (8)

No class group of E, class-discrete-log oracle or target allocation is
needed. These are prior class-arithmetic operations.

Binary powering reduces after EACH multiplication. For a current
fractional R-ideal J, a nonzero coefficient-LLL vector a in J^(-1)
gives an integral representative aJ of norm at most 2^{O(n^2)}.
Its HNF has polynomial bit length. The exponent e has polynomially
many bits, and the preceding scalar multipliers are discarded. Thus
A_0 and C_0 have polynomial written size independently of the numerical
exponent. The original ideal and metric have not been transported by
these discarded multipliers.

## 3. One prescribed-generator call acquires all scalar directions

Form the actual maximal-order ideal

    M=J_0 C_0 S,
    M M^dagger=wS.                                  (9)

Apply the deterministic prescribed-generator algorithm of
[Lenstra--Silverberg, Theorem1.3](https://arxiv.org/abs/1706.07373)
to M and w. It either rejects or returns

    M=z_0 S,  z_0 z_0^dagger=w.                      (10)

If a successful allocation in (4) exists, this call MUST succeed.
Indeed C_*/C_0 is a principal unitary R-ideal by (8). The dyadic
norm-one generator lemma in the cited half-field-factor supplier gives

    C_*/C_0=(a),  a bar(a)=1,  a in K.               (11)

This is the existing dyadic unit/signature argument; no positive-unit
square theorem in the potentially noncyclotomic E is being used.
Then z/a generates M with norm w. Any two prescribed generators of M
differ by an S-unit of absolute square one, hence by a root of unity
in each CM field component. EVERY original word in (4) therefore has

    z=epsilon z_0 a,
    epsilon in mu(S),  a in K,  a bar(a)=1.           (12)

Conversely an element (12) belonging to ORIGINAL I has value gamma and
cofactor B_z/B_0=C_0(a)S, so belongs to (4). This is exact equivalence,
not merely a sufficient proposal.

Take epsilon modulo diagonal mu(K), since a base phase changes neither
the K-line nor its R-lattice. The already priced phase classification in
[MAXIMAL_ORDER_PROFILE_READOUT](MAXIMAL_ORDER_PROFILE_READOUT.md)
gives at most three representatives in the field case and 2n in the
split case. Extra field phases occur only for K(zeta_(4n)) or K(zeta_3),
detected by two quadratic root tests; the strict tiny-discriminant gate
leaves one representative. Split representatives can be
(1,zeta_(2n)^j), 0<=j<2n. No tiny-discriminant hypothesis is needed here.

For each epsilon acquire the SATURATED ORIGINAL line

    J_epsilon={a in K:epsilon z_0 a belongs to I}.     (13)

Field linear algebra and integer normal forms compute this fractional
R-ideal and its exact map to original coordinates. Equation(10) gives

    H(epsilon z_0 a,epsilon z_0 a)=6 a bar(a).        (14)

This is a unary lattice over the original dyadic K, although its
displayed direction lies in E. It is not an S-line intersection or an
enlarged projected image.

## 4. Complete original-line shells and arbitrary outside pins

Use the existing
[unary profile-six allocation readout](BALANCED_TENSOR_WEAK_WORD_READOUT.md#a-supplied-binary-relation-has-a-polynomial-profile-six-readout)
on (J_epsilon,6). For clarity its small allocation count follows directly.
Integral H on the original line gives

    6 J_epsilon bar(J_epsilon) subset R.

A desired a in J_epsilon has a bar(a)=1. Its integral cofactor Q satisfies

    Q=(a)J_epsilon^(-1),
    Q bar(Q)=T_epsilon,
    T_epsilon=(J_epsilon bar(J_epsilon))^(-1).        (15)

If T_epsilon is not integral, there is no such a. Otherwise T_epsilon
divides 6R. The unique dyadic prime is fixed by conjugation, so its
allocation is forced or impossible by parity. There are precisely two
conjugate primes above three; their exponents in T_epsilon are at most
one. Thus at most TWO allocations Q exist. For each, the ideal
J_epsilon Q is unitary. A prescribed-generator test with requested norm
one supplies a_0 or rejects. All its norm-one generators are exactly
mu(K)a_0, a list of 2n elements.

This lists the ENTIRE original profile-six shell in the line, and each
word has the FIXED value gamma because a bar(a)=1. The two possible
three-prime allocations are explicitly isometric via
(1-sqrt(-2))/(1+sqrt(-2)); the
[endpoint profile-six note](SPLIT_ENDPOINT_PROFILE_SIX_TEST.md)
therefore reduces this to one call per line if desired. Keeping both
calls is already polynomial and makes complete listing transparent.

There are at most 2n phase-line representatives, at most two calls
per line and at most 2n roots per successful call. Hence at most 8n^2
original-word proposals suffice. Verify original membership, value,
coordinate inverse and maximal cofactor exactly, and deduplicate.

The quotient (4) allows scalar-ideal changes outside a proposed block
as well. To decide completion with specific outside allocations pinned,
filter this COMPLETE word list by those exact prime valuations. This
does not require an extension oracle for partial signs. Every valid
pinned word was already in the list, and every accepted proposal is an
actual pinned word. Even an arbitrary supplied polynomial-time predicate
on the complete word or its cofactor can be applied at this final step.

## 5. Removing all unramified value-unit conductor orientations

Assume gamma is integral in S. Let T consist of odd unordered base
pairs {p,bar(p)} satisfying:

* p divides the actual order discriminant and p does not divide6;
* E/K is unramified at p;
* gamma is a unit at every maximal S-prime above p and bar(p).

These are acquired ideal/factorization tests. If such a base prime is
conjugation-fixed, the already proved local NO filter applies instead.
For exchanged pairs the
[uniform actual-order rule](CONDUCTOR_ALLOCATION_AND_AXIS_READOUT.md#3-uniform-quadratic-etale-orientations-and-a-fixed-prime-no-filter)
forces every prime above p to receive its full target exponent together,
or all zero, with the mirrored choice above bar(p).

Locally a quadratic order has O_p=R_p+p^c S_p for an integer c>=1.
Its extended different is p^c Different(S_p/R_p). Unramifiedness makes
the latter maximal different the unit ideal, and gamma is a unit.
The target exponents are consequently all c. Reversing one shared
orientation changes the maximal cofactor by

    (p/bar(p))^c S or its inverse.                    (16)

This is extension of an EXACT unitary R-ideal. It holds whether the
unramified quadratic algebra at p is a field or split.

Fix any feasible allocation outside T and choose arbitrary orientations
inside T to make B_0. Every successful completion inside T lies in (4).
Sections2--4 acquire their complete original-word list in polynomial
time and then enforce the pinned outside valuations. Thus all 2^|T|
orientation choices are processed in one call to this quotient readout,
without a Galois-fiber promise, a coefficient-axis promise, or a
numerically small discriminant. The method handles failure as well as
success, with all rejected class/line tests charged.

This section alone does not process other relative patterns. The
[ramified companion](RAMIFIED_ALLOCATION_SQUARECLASS_READOUT.md#5a-parity-also-processes-the-entire-ramified-allocation-range)
subsequently handles all exchanged ramified allocations, including
value-dividing primes and even target exponents. General unramified
patterns at value-dividing primes still require another complete menu;
no uniform quasipolynomial bound for that menu is asserted.

## 6. A complete polynomial branch for integral rational split values

There is a uniform consequence without a small-discriminant gate.
Suppose E=K x K, dagger is componentwise conjugation, and

    gamma=(g_1,g_2),  g_i positive integers,
    g_1+g_2=6.                                      (17)

Write the actual split order as

    O={(a,b) in R^2:b-a in f},
    A_S=(g_1 f,g_2 f).                              (18)

Factor the actual conductor f, with the factorization cost charged.
Every odd conductor prime outside the rational primes2,3,5 has gamma
unit and does not divide6. If it is fixed by conjugation, the local
filter certifies NO. Otherwise all its orientations belong to the single
quotient class already handled in section5. No bound on their number
or their norms is needed.

At two there is one R-prime, fixed by conjugation. In EACH split lane
its allocation exponent is forced to half the target exponent; an odd
target exponent certifies NO. These are not free orientation variables.

For every dyadic n>=4, both3 and5 have order n/2 modulo2n, and -1
is outside either generated subgroup. Each therefore has exactly TWO
R-primes, exchanged by conjugation. Their field factorizations have
polynomial cost, with these fixed rational primes. Let a_(i,p) be the
target exponent at either prime above p in lane i, for p=3,5.
The target is conjugation-stable. Its allocations are

    (b_(i,p),a_(i,p)-b_(i,p)),
    0<=b_(i,p)<=a_(i,p).                             (19)

Consequently at most

    product_(i=1,2; p=3,5)(a_(i,p)+1)
        <=(1+log_2 N(A_S))^4                        (20)

baselines remain. The bound counts all failed choices and is polynomial
in the written input. Treat3,5 uniformly as exceptions even when a
particular value would allow additional orientation collapse. For each
baseline, choose arbitrary orientations at the other exchanged pairs,
apply sections2--4 and filter the complete output list by its pinned
3,5 allocations. This decides (17) and returns an original word exactly
when one exists.

All five positive integer pairs (g_1,g_2) of sum six can be tested.
The known endpoint tests cover (6,0) and (0,6) separately. This gives a
complete test for INTEGRAL RATIONAL component values of a profile-six word on
an acquired split algebra, including arbitrary nonprincipal projection
ideals and arbitrary actual conductor. It is not complete for algebraic
component values, even when their relative trace is six. A successful
profile-six word is not asserted to be a minimum without an independent
lower bound.

The overall cost is bounded-error quantum polynomial in the original
written input, owing to conductor factorization; after that verified
factorization, the remaining procedure is deterministic polynomial.
No tiny-D assumption, coefficient-axis recognition gate, or class-group
oracle is needed. This stronger branch follows from processing entire
scalar-ideal classes, not from uniformly sampling orientations.

## 7. Costs, prior credit and the remaining quotient search

All arithmetic uses actual written ideal bases. Maximal-order
acquisition, discriminant/conductor factorization and the baseline
allocation supply retain their charges from
[the maximal-order processor](MAXIMAL_ORDER_PROFILE_READOUT.md).
Given those data, the h_minus resultant, reduced ideal powering,
relative ideal norms, ideal products, line intersections, prescribed
generators, phase representatives and original-coordinate checks have
fixed polynomial written-bit cost. The number of line tests and word
proposals is polynomial in n. No original-height parameter is raised
to a variable exponent by the procedure.

Equation(4) is the equivalence relation actually processed. A complete
global fixed-value algorithm still needs a complete family of its
relative allocation classes. Section5 removes all stated conductor-only
choices from that family, and section6 makes the residual family
polynomial for integral rational split values. The ramified companion
removes the exchanged ramified patterns by an explicit squared-ideal
and base-field square test, and proves central-value gamma=3 readout
for both fields and split algebras. General unramified patterns of
noncentral algebraic values remain unbounded. Neither construction uses
an equality test on completed ideals as an unpriced hidden-subgroup
oracle for the remaining choices.

The class halving and representative-height mechanism is already in
the deterministic half-field-factor sources. The fact that odd class
groups make extension injective through a quadratic norm is also
explicit in
[ALL_CUTS_CLASS_IMAGE_PEER_AUDIT](ALL_CUTS_CLASS_IMAGE_PEER_AUDIT.md).
Prescribed-generator recognition and unary profile-six allocation are
existing algorithms. The additional composition here uses the norm of
the BASELINE ideal to acquire all possible scalar directions BEFORE
choosing a conductor orientation, then applies full original-line
readout and exact outside-pin filtering. It does not replace original
membership by maximal-order membership, require a site containing a
minimum, or claim to optimize every projected CM image.

Author, root, proof auditor and as-of auditor completed full saved-text
reviews with PASS, including the complete original-line shell, pinned
completion and integral-rational split-value corollary. No mathematical
execution was used.
