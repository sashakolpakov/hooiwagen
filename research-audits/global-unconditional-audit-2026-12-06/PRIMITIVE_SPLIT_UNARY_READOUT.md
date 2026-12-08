# Primitive split values reduce to a specified unary norm

**Status:** proved analytic reduction; author, root, proof auditor and
Socratic peer completed full repository-copy reviews: PASS. No mathematical
program, experiment, import, build, producer or replay was executed.

A single solution of the specified nonconstant unary norm supplies the
complete unary energy-four ball and all required original line tests in
polynomial work. The remaining supplier is stated as an exact Pell-type
allocation problem with the original cyclotomic ideal-class predicate.
The constant-profile-four algorithm does not supply that first solution.

Use an acquired actual split order O in E=K x K, K=Q(zeta_(2n)), R=O_K, n>=4
dyadic, with conductor f and positive componentwise conjugation dagger.
Retain the original invertible O-ideal I, beta=(beta_1,beta_2)>0, and
the exact map to the original integral Hermitian binary lattice. Assume

    beta I I^dagger=Different(O/R)^(-1).

Let J_1,J_2 be the component ideals of I S, where S=R x R. Projection
of selfduality gives

    beta_i J_i bar(J_i)=f^(-1), i=1,2.                 (1)

These are the actual projection ideals, possibly nonprincipal. Their
acquisition, conductor arithmetic and original membership tests retain
the charges of
[conductor free value allocation readout](CONDUCTOR_FREE_VALUE_ALLOCATION_READOUT.md).

Supply the primitive split trace-six value

    gamma_1=2+epsilon t_a, gamma_2=4-epsilon t_a,
    t_a=zeta^a+zeta^(-a), a odd, epsilon=+/-1.           (2)

Both components are positive. This is exactly the value pair associated
with the primitive mean-six norm in the dyadic rigidity theorem, with
the components ordered so that gamma_1 has dyadic-only norm support.
Put

    tau=1+epsilon zeta^a,
    tau bar(tau)=gamma_1, Norm_K(tau)=2.                (3)

## 1. Exact integrality of the coordinate ratio

Define the acquired unitary unary lattice

    J=J_2 J_1^(-1), alpha=beta_2/beta_1.

Its squared energy is q(x)=av_K(alpha x bar(x)), with normalized trace.

Equation(1) gives exactly

    alpha J bar(J)=R.                                  (4)

Hence the normalized trace metric on J is integral and self-dual;
no principalization or coefficient axis is assumed.

Let z=(z_1,z_2) be an ORIGINAL word of value(2). Both coordinates are
nonzero. Its maximal cofactors B_i=(z_i)J_i^(-1) are integral ideals.
At a base prime p, write their valuations as j_i and the conductor
valuation as c. In the completed split order, invertibility of I makes
the original membership relation a scalar multiple of

    u_1=u_2 modulo p^c.

Thus j_1=j_2 or min(j_1,j_2)>=c. Together with the cofactor target
exponents c+g_i, where g_i=v_p(gamma_i), the proved local difference
bound is

    -g_2<=j_1-j_2<=g_1.                               (5)

At every odd prime gamma_1 is a unit by(3). Thus j_2>=j_1 there,
including value primes of gamma_2 and arbitrary conductor primes.

At the unique dyadic prime pi, both g_1 and g_2 equal2. For gamma_1
this follows from(3). For gamma_2, t_a=zeta^(-a)(1+zeta^(2a)) has
valuation2, while4 has valuation2n>2. Dagger fixes this base prime
and each split component, so the cofactor norm identities force

    2j_1=c+2=2j_2.

Failure of parity rules the word out. For an actual word j_1=j_2.
Consequently B_2 B_1^(-1) is integral at every prime. Therefore

    r=z_2/z_1 belongs to J,
    w=tau r belongs to J,
    alpha w bar(w)=gamma_2=4-epsilon t_a.               (6)

The first membership follows from
(r)=J(B_2 B_1^(-1)) subset J; the last equality uses the known
component values. In particular w has normalized trace energy4.

## 2. One unary solution supplies the complete ball and original lines

One solution w of(6) is enough to acquire every solution, by the existing
supplied short-dual-frame enumeration. This does not acquire that initial w.
Let v_j=zeta^(a*j) w for 0<=j<n. Since a is odd, these are an ordinary
rational basis of J. They are integral dual vectors because J is integral
and self-dual. Their ordinary Gram is

    C=4 I-epsilon(S+S^T),

where S is the signed n-cycle, so every eigenvalue lies strictly between
2 and6. For any nonzero x in J with q(x)<=4, all readings

    y_j=<v_j,x>

are integers, and the analysis operator has the same nonzero eigenvalues
as C. Consequently

    sum_j y_j^2<6 q(x)<=24,
    sum_j y_j^2<=23.                                    (6a)

Enumerate all integer reading vectors of squared length at most23, for
example as sums of at most23 signed coordinate units, and deduplicate.
Invert the written pairing map, then check exact membership in J and
q(x)<=4. This lists the COMPLETE original unary ball, hence every solution
of(6) after checking its Hermitian profile. Its work is
n^{O(24)} times a fixed polynomial in the written input and supplied-w
bits; all rejected reading tuples are included. Rational inverse/Gram
arithmetic and original membership have polynomial bit lengths. The frame
index never enters the enumeration cost; include zero separately. This is
the standard supplied
short-dual-frame operation, with the sharper spectral reading bound for
this particular cyclic Gram; see
[reflection span prior art](../../REFLECTION_SPAN_PRIOR_ART.md) and
[centered dual shell recovery](../../CENTERED_DUAL_SHELL_RECOVERY.md).

The vectors v_j themselves are not reflecting roots in general: their
norm is4 and adjacent pairing is +/-1, so the reflection coefficient
2<v_j,v_(j+1)>/4 is not integral. Thus reflector acquisition is not a
supplier for the frame merely from these Gram identities.

After this complete unary readout, for each w satisfying(6) set r=w/tau and
acquire the saturated original line

    X_r={x in K:(x,r x) belongs to ORIGINAL I}.          (7)

This is an R-ideal computed by exact field linear algebra and integer
normal forms. Its Hermitian coefficient is

    beta_1+beta_2 r bar(r)=6 beta_1/gamma_1.             (8)

The line inherits integrality from the original lattice. Its complete
CONSTANT profile-six shell is already priced in polynomial time:
the cofactor target divides6R, the dyadic allocation is forced and
there are at most two three-prime allocations, followed by the exact
prescribed-generator algorithm and all base roots of unity. See the
constant-profile line routine in the cited conductor-free note.

For any word (x,r x) in that line shell, (8) forces
beta_1 x bar(x)=gamma_1, and the second component then has value gamma_2.
Thus line completion recovers exactly the required original values;
check the original coordinate inverse and membership and deduplicate.
Every original word produced its own w via(6), so a COMPLETE unary
supplier plus these line tests gives complete original-word readout.
The original line of the initially supplied unary solution may fail,
while another ratio succeeds. Equation(6a) repairs this by acquiring all
unary solutions before testing the original lines; testing only the first
line would not be complete.

All additional work is polynomial per written unary solution, including
all failed original-line tests. Original ideal gluing is never replaced
by membership in J_1 x J_2 or in a maximal-order enlargement.

## 3. The precise remaining algorithmic obligation

The equality in(6) is NOT alpha w bar(w)=4. Only its normalized trace
is4. Consequently the existing constant-profile-four allocation count
does not apply. The input J is an acquired unitary unary lattice, but
the specified target gamma_2 has potentially many odd value primes.
The general bounded-energy unary allocation algorithm in
[unary profile allocation bound](UNARY_PROFILE_ALLOCATION_BOUND.md)
still charges those allocations and supplies only a subexponential
general bound here. The deterministic complete small-energy theorem in
[small energy](../../SMALL_ENERGY.md) stops at energy at most two.

Thus (4)--(8) are a constructive reduction from this split profile-six
value to decision/search for ONE solution of a specific rank-one,
nonconstant norm target. A supplied solution gives complete original-line
readout by(6a). They do not establish a polynomial or QP supplier for(6),
a general minimum algorithm, or a constant-profile-four shortcut. The
valid ratio integrality and the unresolved acquisition step are kept
separate.

## 4. The exact fixed-quadratic discriminant quotient

Relabel the primitive root as xi=epsilon*zeta^a. It is again primitive of
order2n, and the target is h=4-xi-xi^(-1). Put

    D0=Z[sqrt(3)], rho=2+sqrt(3),
    A=rho^(n/2)+rho^(-n/2).                              (9)

The positive integer A has O(n) bits. The recurrence A_(2m)=A_m^2-2,
A_1=4, computes it in polynomial written-bit work; no such computation
was executed here. For n>=4, v_2(A)=1 and A=2 mod3, by A_2=14 and
the doubling recurrence.

Since xi h=-(xi^2-4xi+1), the integral presentations give

    R/(h)=Z[X]/(X^n+1,X^2-4X+1)
         =D0/(rho^n+1)=D0/(A).                          (10)

The last equality uses rho^n+1=rho^(n/2)A and rho being a unit. This
takes xi to rho and respects conjugation, since rho^(-1)=2-sqrt(3).
Consequently Norm_K(h)=A^2 and, for every solution w,

    [J:Rw]=A.                                           (11)

This quotient has two additive generators but cardinality A^2,
exponential in n. A small presentation is not a small list of submodules
or a supplied embedding of the cyclic orbit in the original lattice.

There is an exact bijection of integral ideals

    {B subset R: B bar(B)=(h)}
       <--> {b subset D0: b bar(b)=(A)}.                 (12)

Every ideal on either side has absolute norm A. Given B, (h) subset B
and(10) transfer the quotient ideal to b containing(A), with the same
index A. Its product with its conjugate is contained in(A); equal norms
A^2 make this equality. The converse is identical. This includes the
ramified dyadic component, not just residue-field orientations.

D0 is norm-Euclidean: rounding both coefficients in Q(sqrt(3)) leaves
r+s sqrt(3) with |r|,|s|<=1/2, hence |r^2-3s^2|<=3/4<1. Every b in(12)
therefore has a generator, giving

    b=(r+s sqrt(3)), r^2-3s^2=-A,
    B=(h,r+s(xi-2))R.                                   (13)

The norm sign is negative because A=2 mod3, whereas an integer norm
r^2-3s^2 cannot be2 mod3. Conversely any integer solution in(13) gives
an allocation through(12). Multiplication by a power of rho balances
the two real absolute values within the fixed ratio rho^2, so a generator
with |r|,|s|=O(sqrt(A)) exists. This is O(n) written height; enumerating
that numerical rectangle remains exponential.

## 5. The original ideal-class predicate remains

The original unary data satisfy alpha J bar(J)=R. The exact target is

    B bar(B)=(h), B integral,
    J B has a generator w with w bar(w)=h/alpha.          (14)

For every candidate B, the norm compatibility (J B)overline(J B)=(h/alpha)R
holds. One deterministic Lenstra--Silverberg prescribed-generator test
therefore decides(14). Equivalently the original class must satisfy
[J B]=0, with the positive norm normalization supplied by that algorithm
and the dyadic unit theorem. This is the existing interface in
[unary profile allocation bound](UNARY_PROFILE_ALLOCATION_BOUND.md).

Principality of b in D0 does NOT principalize J B in R. Equation(10)
identifies finite quotient rings, not a field embedding Q(sqrt(3)) into K.
Formula(13) gives a two-generator R-ideal, not its principal generator.
The exact reduction is thus a two-integer Pell-type equation WITH the
original growing-degree ideal-class predicate(14), not an ideal-class
problem solely in a fixed quadratic field.

The homogeneous principal-change list is already QP at energy4 by
[fourier allocation relation list](FOURIER_ALLOCATION_RELATION_LIST.md).
It lists a class fiber once one member is known; it does not locate the
translate [J]^(-1) from an unrelated allocation. Powers of the fixed
scalar profile h do not distinguish these translates. Mixed tensors
retaining word, phase or class information are not ruled out.

## 6. Local filters and measured allocation cost

For any odd p dividing A, the image of rho has order exactly2n: rho^n=-1
and its order divides the power of two2n. Also p!=3. Thus:

* If3 is a square modulo p, rho lies in F_p, so p=1 mod2n. Exactly two
  degree-one primes of R divide h over p, exchanged by conjugation.
  If e_p=v_p(A), both have h-valuation e_p and allow e_p+1 allocations.
* If3 is a nonsquare modulo p, Frobenius sends rho to rho^(-1), so
  p=-1 mod2n. Exactly one degree-two prime divides h; it is fixed by
  conjugation. Its h-valuation e_p must be even, and then its allocation
  is forced. An odd e_p gives a sound NO for the unary equation.

At two, the unique D0-prime has valuation two in(A), since v_2(A)=1.
Its cofactor valuation is forced to one, matching v_pi(h)=2 in R.
After those fixed-prime tests, the exact allocation count is

    N_alloc=product_(p|A, (3/p)=1) (e_p+1),
    N_alloc<=2^(log(A)/log(2n+1))
            =exp(O(n/log(n+1))).                         (15)

Use e+1<=2^e and p>=2n+1 at flexible primes. Factoring the O(n)-bit A,
finite-field roots, ideal arithmetic and HNF have the charged quantum
polynomial written cost from the unary allocation routine. Candidate
tests(14) are deterministic polynomial. A complete fallback therefore
costs

    (N_alloc+n^{O(24)}) poly(original written bits),      (16)

with factorization error amplified as required. The first successful
candidate suffices for full-ball completion; failure of every candidate
certifies a negative unary query. Every failed trial is charged. A
measured QP allocation count, for example polylogarithmically many
distinct flexible primes, gives a QP processor. No uniform such support
bound is established for A.

Every flexible prime splits completely at the top conductor, so its
dyadic prime-descent cutoff is n. One conjugate pair per rational prime
does not itself give lower-field ideal realization. The fixed quadratic
quotient still has exponential numerical modulus.

## 7. Prior acquisition limits and a top-involution filter

The closest sparse/band acquisition priors are
[hidden sparse profile svp](../../HIDDEN_SPARSE_PROFILE_SVP.md) and
[hidden band metric recovery](../../HIDDEN_BAND_METRIC_RECOVERY.md).
Here h/4 has one active lag and spectral floor above1/2. But its anchor
index H=A obeys

    H^(2/n)>2+sqrt(3)>3/2,                               (17)

whereas sparse anchor acquisition uses H^(2/n)<=3/2. The two-index band
fallback pays polynomial numerical index, exponential here. Conditioning
therefore gives strong readout once the orbit is acquired, not acquisition
by those theorems.

There is a useful input-priced filter. First test whether the unitary J
is principal by prescribed norm-one generation. On success it is exactly
the coefficient lattice R, and the complete coefficient-energy-four list
decides the target in polynomial work.

For nonprincipal J, test whether its ordinary class is fixed by the top
conductor involution sigma(zeta)=-zeta. The norm-compatible generator
test on J/(sigma J), with target (sigma alpha)/alpha, prices recognition.
The unimodular case of
[bounded profile descent](../../BOUNDED_PROFILE_DESCENT.md) then gives an isometry
to U R with coefficient metric, where U is a nonprincipal unitary ideal
in the half-field. Its ordinary lattice is U+zeta U orthogonally. U must
remain nonprincipal, since a principal lower class extends to a principal
upper class.

By [small energy](../../SMALL_ENERGY.md), every nonzero U-word has
energy at least3. An energy-four word therefore occupies only one block,
and its Hermitian profile lies in the half-field, contrary to h's odd
active lag. This recognized nonprincipal descent branch is a sound NO.
It specializes the grade-three argument in
[signed class box coordinates](../../SIGNED_CLASS_BOX_COORDINATES.md); it is not a new
class-recognition algorithm. Every remaining positive nonprincipal class
has full orbit under the cyclic real Galois group.

The initial nonconstant unary supplier remains open on those remaining
classes. Neither orbit conditioning, the fixed-quadratic local quotient,
nor homogeneous relations supply it uniformly. Equations(12)--(16)
identify the remaining arithmetic, while(6a) removes the separate need
to supply every unary solution.


## Review record

Author, root, proof auditor and Socratic peer: full repository-copy
reviews PASS through(17). Source frozen after the review-record update.
