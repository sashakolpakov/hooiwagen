# Reading ramified allocation choices by square classes

For a supplied integral positive value of relative trace six, the shared
orientations at odd ramified base pairs outside six can be processed
without enumerating their bit strings. After deterministic class
corrections, each orientation has a principal square with a distinguished
base-prime parity. One prescribed-generator test on a squared ideal,
followed by at most two base-field square tests per phase, acquires all
possible original K-lines. Complete unary profile-six readout and exact
original-membership filters finish the query.

Together with the existing unramified conductor processor, this gives
a complete polynomial algorithm for the fixed CENTRAL value gamma=3
over any acquired compatible quadratic CM order. It does not cover
every algebraic value of trace six or supply a global exact optimizer.

The author/proof auditor, root, Socratic peer and as-of auditor completed
full saved-text reviews with PASS, including the arbitrary-exponent
ramified variant in section5a and the central-value corollary.
No mathematical program, experiment, producer, verifier, import, build
or replay was executed.

## 1. Exact input, original words and the local ramified choices

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K. First suppose E/K is a
quadratic CM FIELD with positive involution dagger extending conjugation
on K. Write sigma for its nontrivial K-automorphism and S for its maximal
order. Retain the acquired actual order O, its invertible ideal I,
positive beta and exact map back to the original integral Hermitian
binary lattice:

    beta I I^dagger=Different(O/R)^(-1),
    H(z,z)=Tr_(E/K)(beta z z^dagger).

The original ordinary energy is av_K H(z,z). Supply a positive
dagger-fixed element gamma INTEGRAL IN S with

    Tr_(E/K)(gamma)=6,
    A=(gamma)Different(O/R) integral and invertible,
    A_S=AS,  I_S=IS,  w=gamma/beta.                  (1)

Every original word z of this value has an integral maximal cofactor

    B_z=(z)I_S^(-1),  B_z B_z^dagger=A_S.            (2)

Maximal-order calculations are intermediate computations. Acceptance
always restores ORIGINAL I and its exact inverse. These conventions,
phase enumeration and maximal allocation arithmetic are in
[MAXIMAL_ORDER_PROFILE_READOUT](MAXIMAL_ORDER_PROFILE_READOUT.md).
The scalar-ideal quotient processor, deterministic class correction
and complete original-line shells are proved in
[RELATIVE_ALLOCATION_CLASS_READOUT](RELATIVE_ALLOCATION_CLASS_READOUT.md).

Consider an odd R-prime p at which E/K is ramified, with p not dividing
the integer six. There is one maximal S-prime P above p, with

    pS=P^2.

Since sigma is the identity on the residue field, integrality and
relative trace six give gamma=3 modulo P. Thus gamma is a unit at P,
and likewise at the dagger-conjugate prime. No extra value-unit promise
is needed at these ramified primes.

Locally write O_p=R_p+p^c S_p, c>=0. Odd quadratic ramification is tame,
so the maximal different is P. The actual extended different and target
therefore have exponent

    Different(O/R)S_p=P^(2c+1),
    v_P(A_S)=e=2c+1, which is ODD.                  (3)

The already proved
[actual-order local rule](CONDUCTOR_ALLOCATION_AND_AXIS_READOUT.md#3-uniform-quadratic-etale-orientations-and-a-fixed-prime-no-filter)
forces an original regular word to allocate all e to P or all e to
P^dagger. If p=bar(p), that rule instead certifies NO such word.
Consequently only exchanged, pairwise disjoint base pairs remain.

List these pairs as {p_i,bar(p_i)}, their primes as P_i,P_i^dagger,
and their odd exponents as e_i. Fix outside allocations, and choose a
baseline B_0 satisfying (2), with exponent zero at P_i and e_i at
P_i^dagger. Put

    R_i=(P_i/P_i^dagger)^(e_i),
    V_i=(p_i/bar(p_i))^(e_i),
    R_i^2=V_i S,  Norm_(E/K)(R_i)=V_i.              (4)

These are exact unitary fractional ideals. The family processed below
consists of all allocations of the form

    B/B_0=(product_i R_i^(b_i)) C S,
    b_i in {0,1},  C bar(C)=R.                     (5)

The extended scalar ideal C may change other valuations. Exact outside
pins are imposed AFTER the complete original-word readout. In particular,
the unramified value-unit conductor orientations already lie among these
scalar changes; they need not be enumerated separately.

## 2. Deterministic corrections with principal unitary squares

The prior
[deterministic half-field-factor supplier](../dyadic-single-row/DETERMINISTIC_HALF_FIELD_FACTORS.md)
and its
[height audit](../dyadic-single-row/DETERMINISTIC_HALF_FIELD_FACTORS_AUDIT.md)
compute the odd relative class number h_minus by a polynomial-size
resultant. It annihilates the image of 1-conjugation in Cl(R).
An anti-invariant class belongs to that image because Cl(R) has odd
order. Reduced binary ideal powering has polynomial written height;
accumulated principal multipliers are discarded. The fixed n=4 case
has h_minus=1.

As in the relative-allocation companion, for any anti-invariant class x
one can acquire an EXACT unitary R-ideal C with 2[C]=-x. Choose
4e=-1 modulo h_minus, reduce a representative of x^e, and divide it by
its conjugate. All reductions and the final fractional ideal are written
in polynomially many bits. This is existing arithmetic, not a new
class-group or principal-ideal oracle.

Apply it to x_i=[V_i] to obtain C_i with 2[C_i]=-[V_i]. Then

    W_i=V_i C_i^2 is principal and unitary,
    U_i=R_i C_i S,
    U_i^2=W_i S.                                   (6)

A principal unitary ideal of the dyadic K has a norm-one generator by
the same prior. The deterministic prescribed-generator test therefore
supplies and verifies

    W_i=(a_i),  a_i in K^*,  a_i bar(a_i)=1,
    U_i^2=(a_i)S.                                  (7)

The parity of the valuation of (a_i) is odd at p_i and bar(p_i), and
even at EVERY other R-prime. Indeed W_i=V_i C_i^2 and e_i is odd.
Thus these parity vectors have disjoint distinguished supports, even
though the correcting ideals C_i can have other prime factors.

Normalize the baseline separately. Put J_0=I_S B_0 and
N_0=Norm_(E/K)(J_0). Then

    J_0 J_0^dagger=wS,
    N_0 bar(N_0)=Norm_(E/K)(w)R.

The class x_0=[N_0] is anti-invariant. Acquire an exact unitary C_0 with
2[C_0]=-x_0 and set

    F_0=J_0 C_0 S,
    F_0 F_0^dagger=wS,
    [Norm_(E/K)(F_0)]=0.                            (8)

Also [Norm_(E/K)(U_i)]=[V_i C_i^2]=0. Suppose an actual word belongs
to (5). Replacing R_i by U_i rewrites its principal ideal as

    (z)=F_0 (product_i U_i^(b_i)) D S,
    D bar(D)=R.

Taking relative ideal norm gives 2[D]=0. Oddness of Cl(R) makes D
principal; its unitary generator can be chosen in K with absolute square
one. Dividing z by that generator proves:

    A word in (5) can exist only if some F_0 U_b has
    a generator of prescribed absolute square w,
    where U_b=product_i U_i^(b_i).                  (9)

Conversely every such generator supplies all possible original words
in its phase K-lines, subject to exact original membership and pins.
No positive-unit-square assertion in the noncyclotomic E is used.

## 3. One squared-ideal test and a quadratic square identity

Apply the deterministic
[Lenstra--Silverberg prescribed-generator algorithm, Theorem1.3](https://arxiv.org/abs/1706.07373)
to F_0^2 and requested absolute square w^2. Its input satisfies
F_0^2(F_0^2)^dagger=w^2 S. If it rejects, (9) is impossible for EVERY
mask: a prescribed generator z of F_0 U_b would make
z^2/(product_i a_i^(b_i)) a prescribed generator of F_0^2.

On success obtain

    F_0^2=g_0 S,  g_0 g_0^dagger=w^2.              (10)

Let a_b=product_i a_i^(b_i). Then F_0 U_b has a prescribed generator
if and only if, for some epsilon in mu(E),

    epsilon g_0 a_b is a square in E.               (11)

For necessity, compare the square of a prescribed generator with
g_0 a_b. Their quotient is an S-unit of absolute square one, hence a
root of unity. For sufficiency, let z^2=epsilon g_0 a_b. Squaring ideals
gives (z)^2=(F_0 U_b)^2, so (z)=F_0 U_b because the maximal fractional
ideal group is torsion-free. Furthermore (zz^dagger)^2=w^2; positivity
at every archimedean place gives zz^dagger=w.

The already acquired phase bank has O(n) elements. It is harmless to
loop over every epsilon. This is not a search over the orientation masks.

Choose a written d in K^* with E=K(sqrt(d)). For a phase set a=epsilon g_0.
If a a_b is a square in E, then its relative norm is a square in K;
because a_b is in K this requires Norm_(E/K)(a) to be a K-square.
Test that condition by exact degree-two factorization. If it fails,
discard this phase. Otherwise choose c in K with

    c^2=Norm_(E/K)(a).

At least one sign of c gives t=Tr_(E/K)(a)+2c nonzero. Use such a sign.
The quadratic characteristic equation gives the exact identity

    (a+c)^2=t a.                                   (12)

Here a+c is nonzero: its vanishing would force t=0. Hence (11) is
equivalent to a_b/t being a square in E. For a nonzero element of K,
being a square in E=K(sqrt(d)) is equivalent to being a K-square or
d times a K-square. Thus the complete test becomes

    a_b/(t d^h) is a square in K,  h=0 or1.          (13)

This uses the acquired quadratic extension and ordinary field-square
testing. It does not assume that a site minimum descends from an
incorrectly enlarged lattice.

## 4. Distinguished parities determine each mask

For each of the two h choices, read the valuation of the KNOWN principal
fractional ideal (t d^h) at one distinguished p_i from every supplied
base pair. Equation(7) forces the only possible mask to be

    b_i=v_(p_i)(t d^h) modulo2.                     (14)

The parity can be read at the already known prime ideal by exact ideal
arithmetic. No new global factorization of t or t d^h is needed.
Construct the resulting a_b and test (13) exactly in K. That test rejects
all remaining conjugate-prime parities, unlisted-prime parities and unit
square-class obstructions. It is not replaced by a parity-only test.

If r in K satisfies r^2=a_b/(t d^h), reconstruct

    z=(a+c) r (sqrt(d))^h,
    z^2=epsilon g_0 a_b.                            (15)

Verify the square, ideal and prescribed norm exactly. There is at most
ONE candidate mask for each h and phase, hence at most 2|mu(E)| tested
masks regardless of the number of ramified pairs. Choosing the other
sign of c is unnecessary, since the two alternatives in (13) already
test all K-elements that become squares in E.

For every successful mask, enumerate phase representatives eta in
mu(E)/mu(K), acquire the SATURATED ORIGINAL K-line

    J_(eta,z)={b in K:eta z b belongs to I},
    H(eta z b,eta z b)=6 b bar(b),                    (16)

and use the complete unary profile-six readout of the relative-allocation
companion. It lists every b in this ideal with b bar(b)=1, not just one
representative. There are at most two ideal allocations in that unary
test, and 2n base phases for each successful allocation.

Every original word in (5) occurs in this list. Filter by its exact
maximal cofactor and all supplied outside pins, and deduplicate.
Conversely every accepted proposal is an original word of the FIXED
value gamma. Scalar corrections may alter outside valuations, which
is why these filters are retained. There is no unpriced completion
oracle for partial signs and no substitution of IS for I.

In the field case mu(E)/mu(K) has at most three representatives. Thus
the O(n) phase loop, two masks per phase, and O(n) complete unary shells
give polynomially many proposals, O(n^2) with these bounds. All rejected
phase, square, unary and membership tests are charged.

## 5. Bit costs and what remains outside this processor

The reference allocation, factored ramified support, maximal order and
field presentation retain their acquisition costs. Given them, the
processor is deterministic polynomial in the original written input.
The h_minus computation and reduced powers have a fixed polynomial bit
exponent. The exponents e_i are bounded by written ideal-norm heights;
their ideal products and all correcting ideals have polynomial size.
Prescribed norm-one generators a_i have bounded denominators from their
ideals and absolute value one at every embedding. The output g_0 and
the subsequent traces, norms, products and square roots have polynomial
written height under the cited prescribed-generator and field-arithmetic
algorithms. Exact valuation tests use only supplied prime ideals.

In particular there is no enumeration of 2^(number of ramified pairs),
no class-group oracle in E, and no appeal to a new quantum class-state
construction. The square identity and distinguished parity calculation
replace that potential infrastructure here.

The preceding local description assumes gamma integral in S; section5a
relaxes that premise for the ramified choices themselves. Unramified
allocations of a general noncentral value and other choices outside the
processed family still require their own complete baseline menu. This
note does not bound all such menus. The fixed-value processor
retains arbitrary actual conductor and nonprincipal I; neither freeness
nor a small-discriminant assumption is used.

### 5a. Parity also processes the entire ramified allocation range

There is a stronger algebraic variant, independent of the full-or-zero
local rule. At ANY exchanged ramified base pair with target exponent
e_i>=1, use R_i=P_i/P_i^dagger and V_i=p_i/bar(p_i), rather than their
e_i-th powers. An arbitrary allocation exponent 0<=j_i<=e_i has

    j_i=b_i+2k_i,  b_i in {0,1},
    R_i^(j_i)=R_i^(b_i) V_i^(k_i) S.               (17a)

Its even part is therefore an exact extended unitary K-ideal. Apply the
same class correction, obtaining U_i^2=(a_i)S with the same distinguished
odd parity at p_i. Sections2--4 now enumerate every possible PARITY mask,
while the original-line readout covers all the even parts simultaneously.
Exact maximal cofactors enforce the target exponent ranges and outside
pins. Pairs with e_i=0 need no variable.

Thus all exchanged ramified allocations can be processed together even
when the value divides the prime, the target exponent is even, or gamma
is nonintegral in S. For this algebraic variant retain a regular positive
dagger-fixed gamma of trace six and the supplied integral target A_S;
the gamma-integrality premise was needed for the earlier local
full-or-zero description, not for the squareclass decoder. Fixed base
primes in a quadratic ramified field have a single maximal prime and
forced half exponents, or reject by parity. This variant does not remove
the remaining unramified allocation classes of a general value.

## 6. A uniform polynomial branch for the central value gamma=3

Suppose the acquired quadratic CM algebra is a field and gamma=3.
Then gamma is integral, positive and has relative trace six. At every
odd actual-discriminant base prime outside the rational prime three it
is a unit. Conjugation-fixed base primes reject by the local rule.
Exchanged unramified pairs are processed by the scalar-ideal companion;
exchanged ramified pairs are processed simultaneously by sections2--4.
There are no other odd allocation primes outside three, since

    A_S=3 Different(O/R) S.

Only maximal allocations over the rational primes two and three need
be kept as separate baseline choices. There is one dyadic R-prime and
at most two S-primes above it, hence at most ONE dagger-exchanged pair
there. At three the dyadic K has two conjugate R-primes, each of degree
n/2, and at most two S-primes above each. Thus there are at most TWO
dagger-exchanged maximal pairs over three. Fixed maximal primes have
forced half exponents, or reject by parity.

For a dagger-exchanged pair with target exponent a, its a+1 choices
are explicitly enumerated. Therefore at most

    (1+log_2 Norm(A_S))^3                            (17)

exceptional baselines suffice. This is polynomial in the written input,
including all failed choices. For each baseline choose arbitrary common
orientations at the other pairs and use the complete processor (5),
with the exceptional valuations pinned in the final filter.

If E=K x K, there are no ramified extension primes. The same conclusion
already follows from the
[integral-rational split-value branch](RELATIVE_ALLOCATION_CLASS_READOUT.md#6-a-complete-polynomial-branch-for-integral-rational-split-values)
at gamma=(3,3); the bound (17) is also a valid harmless upper bound.

Consequently, after the exact compatible quadratic-order presentation is
acquired, deciding and finding ORIGINAL words with

    beta z z^dagger=3                               (18)

has bounded-error quantum polynomial cost for the initial arithmetic
factorizations and deterministic polynomial cost thereafter. It applies
to arbitrary actual conductor and arbitrary invertible nonprincipal I.
There is no tiny-D, free-module or coefficient-axis premise. Exact
original-coordinate verification certifies every returned word.

This is a fixed CENTRAL-value theorem. Other positive elements gamma
of relative trace six need not be central; their remaining baseline
menus have not been bounded here. A returned word has profile six and
ordinary energy six, but need not be a minimum without a separate lower
bound. Neither all-value profile-six decision nor uniform quasipolynomial
exact SVP follows from (18).

Final saved-text review record: author/proof auditor, root, Socratic peer
and as-of auditor all returned PASS on the full note and section5a.
The source is frozen after those reviews. The preceding arguments were
recorded without mathematical execution.
