# Quartic integral image and original primitive-class readout

Analytical audit, 8 December 2026. The author, root, proof auditor and
Socratic peer completed full working-copy and final repository-copy
reviews through (14), Sections 1--7: all PASS. The approved final scope
and notation clarifications were saved and read back. This source is
frozen for the separately authorized publication process. No mathematical
program, experiment, verifier, build, import or replay was run; no
previously frozen source or publication checkout is modified.

The existing quartic Hermitian minimum theorem extends to every
projective marked input. A small-index ORIGINAL-module filter enforces
the requested primitive class. The exact quartic image has D^2/8
integer coordinates, half the Gaussian count. Every supplied nonzero
PSD image point through B on an original promised query is decoded in
at most 508 ordinary dimensions, independently of the numerical cap.
The stronger minimum band reduces this to 32 dimensions; a supplied
exact trace optimizer needs at most eight. The image and decoder are
acquired, but an integer PSD point is NOT acquired by this proof.
An acquired integral metric change also preserves the original cap
query and, on positive calls, makes every exact quartic trace optimizer
a genuine S-word covariance with ordinary support four. That statement is restricted
to exact optimizers; arbitrary cap points need not be pure.

## 1. Original class filter

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, pi=1-zeta, and let L
be a positive integral projective R-lattice of ring rank r and ordinary
rank D=rn. Retain its original ordinary Gram G, q(x)=x^t G x, and
unitary mark J. Let B>0 be a rational cap given in binary, and let a!=0
be the requested class in L/pi L=F_2^r.
The original primitive promise is

    mu(pi L)>B.                                           (1)

For completeness of a positive query there is also an original word
in class a through B. The processing algorithm below has bounded cost
on every proposal; no correctness on empty-instance proposals is
assumed for an unconstructed supplier.

Acquire by integer normal form

    L_a={x in L : [x] belongs to {0,a}}.
    [L:L_a]=2^(r-1),   pi L subset L_a subset L.           (2)

The two-element set {0,a} is an R-submodule because R acts on the
quotient through F_2. Thus L_a is a full integral projective R-module.
Its basis, induced mark, original Gram and inclusion into L have
polynomial written height. By (1), EVERY nonzero L_a word through B
has original residue a. No residue constraint on an unknown quartic
tensor is needed after this filter.

Write mu_a=mu(L_a). For a shortest nonzero x in L, both (1-zeta)x
and (1+zeta)x are nonzero words of pi L, and the parallelogram identity
gives the sum of their energies as 4q(x). Therefore

    mu(pi L)<=2mu(L),       mu_a>=mu(L)>B/2.               (3)

All energies and memberships below use the actual filtered lattice
with its inherited original metric. In its acquired ordinary basis
write G_a and J_a for that Gram and mark.

## 2. Exact quartic image, without an operational S-basis

Put xi=zeta^(n/4), E=Q(xi)=Q(zeta_8), S=Z[xi], and m=D/4.
Let J_4=J_a^(n/4), and acquire the exact image

    A_4(F)=(1/4) sum_(j=0)^3 J_4^j F (J_4^t)^j,
    Lambda_4=A_4(Sym_D(Z)).                               (4)

HNF on the INTEGER map 4A_4 computes a basis and recorded integer
preimages; divide the output basis by four. This gives exact image
membership, with no integral overmodule substitution. A_4 preserves
PSD and original trace, and Tr(G_a A_4(xx^t))=q(x).

For the proof only, choose an S-basis of L_a. Such a basis exists:
restriction of a projective R-module to S is projective, and S is the
fixed quartic PID used in the
[prior quartic Hermitian theorem](../../QUARTIC_HERMITIAN_TRACE.md).
Its elementary norm-Euclidean proof is already given there. In the ordinary expansion
of this basis, normalized trace av_E=Tr_(E/Q)/4 makes the coefficient
power basis orthonormal. Let H be the corresponding positive Hermitian
metric over E. The covariance associated to Y=Y^dagger is

    Z_Y=(1/4) Reg_E(Y),
    Tr(G_a Z_Y)=av_E tr(HY)=:T(Y).                        (5)

Here (5) is in the expanded S-basis. Transport to the acquired original
ordinary basis uses inverse congruences on the tensor and Gram, so
their trace pairing is unchanged. In particular, A_4(xx^t) corresponds
to zz^dagger for the S-coordinate vector z of x. The factor 1/4 must
not be omitted.

The exact image Lambda_4 corresponds to ALL Herm_m(S). One inclusion
follows because it is the integer span of original word covariances.
For the other, the scalar norm span is all S^+=Z+Zsqrt(2): it contains
1 and |1+xi|^2-2=sqrt(2). These generate every diagonal entry. For
c in S the covariance of e_i+c e_j, minus its two diagonal
covariances, supplies the pair of conjugate off-diagonal entries.
Hence the integral word-covariance span is precisely Herm_m(S).

This also proves that the rational image dimension is

    2m^2=D^2/8,                                         (6)

compared with D^2/4 for the Gaussian image. The S-basis and its
generators are used only to prove the exact identity and the following
inequalities. HNF on (4), proposal testing and ordinary support
saturation perform the algorithm without acquiring that basis.

In the acquired image basis the integer unknowns are its D^2/8
coefficients. Original trace is integral on Lambda_4, because it is
integral on every ordinary symmetric preimage. Hence nonzero PSD is
equivalent to Tr(G_a Z)>=1. The point-acquisition target is therefore
the explicit CONVEX integer slice Z in Lambda_4, Z PSD,
1<=Tr(G_a Z)<=B. This reformulation does not solve its integer
feasibility problem.

## 3. Prior trace-versus-support minimum inequality

Let 0!=Y in Herm_m(S) be PSD at both complex places, with E-rank k.
In the proof basis, saturate its E-image to an S-direct summand, and
write Y=U C U^dagger with C positive definite integral Hermitian.
Let Lambda be the corresponding original support lattice in L_a,
of ordinary dimension 4k, and let H_U=U^dagger H U. The prior
quartic determinant/AM--GM argument gives

    T(Y)>=k covol(Lambda)^(2/(4k))
                  |N_(E/Q) det(C)|^(1/(4k)).             (7)

The last norm is a positive integer. Consequently
T(Y)>=k mu(Lambda)/gamma_(4k), where gamma is the Hermite constant.
The prior handles the small ranks sharply:

* For k>=3, Blichfeldt gives gamma_(4k)<k, hence
  T(Y)>mu(Lambda).
* For k=2, gamma_8=2 gives T(Y)>=mu(Lambda).
* For k=1, write C=(alpha), alpha in Z[sqrt(2)] totally positive.
  If its real norm is at least two, (7) and gamma_4=sqrt(2) give
  T(Y)>=mu(Lambda). Otherwise alpha is a totally positive unit,
  hence alpha=epsilon^2 with epsilon a real unit of S; the original
  support word U epsilon has energy T(Y).

For the last elementary unit fact, normalize one positive embedding
by a power of (1+sqrt(2))^2 into [1,3+2sqrt(2)). The other embedding
is its reciprocal. The sqrt(2)-coefficient is then zero or one;
one would require an integer square equal to three. The normalized
unit is therefore one. This is the argument in the cited quartic prior.

Thus EVERY nonzero eligible image point satisfies

    mu(Lambda)<=T(Y),
    min_(0!=Z in Lambda_4, Z PSD) Tr(G_a Z)=mu_a.          (8)

A shortest word supplies the opposite inequality in (8). At an exact
trace minimum, k>=3 is impossible, so k<=2 and ordinary support has
dimension at most eight. This result is about the actual quartic image,
not about further averaging a supplied Gaussian point while requiring
it to remain in the Gaussian integral image.

## 4. Absolute support bound under the ORIGINAL promise

We give an explicit coarse constant, rather than hide a numerical
rank search. Blichfeldt's estimate is

    gamma_(4k)<=(2/pi_math)((2k+1)!)^(1/(2k)).

For N>=1, concavity of log and trapezoidal integration on [1,N] give

    N!<=euler sqrt(N)(N/euler)^N.

Put N=2k>=256. Since pi_math*euler/8>17/16 and euler<3, it is
enough to prove

    (17/16)^N>3(N+1)sqrt(N).

At N=256, (17/16)^16>2 implies that the left side exceeds 2^16,
whereas the right side is 3*257*16<2^16. The ratio of the right
side at N+1 to its value at N is less than (N+2)/N<17/16, so the
inequality persists. It follows that

    (N+1)!<(pi_math*N/8)^N,
    gamma_(4k)<k/2  for k>=128.                          (9)

By (3) and (7), a point with T(Y)<=B cannot have k>=128: it would
have T(Y)>2mu(Lambda)>=2mu_a>B. Therefore EVERY accepted point on
an original promised query has k<=127 and ordinary support at most
508. This argument does not assume that the supplied point minimizes
trace, is rank one, or is a word covariance.

Under the stronger band mu(L)>2B/3, the bound improves to k<=8.
Indeed (2k+1)!<k^(2k) for k>=9. The base is 19!<9^18. For
R_k=k^(2k)/(2k+1)!, its successive ratio is

    R_(k+1)/R_k=((k+1)/(2(2k+3)))(1+1/k)^(2k)>1

for k>=3, because the binomial lower bound is 5-1/k. Therefore
gamma_(4k)<2k/3 for k>=9, using pi_math>3. Equation (7) would
then give T(Y)>(3/2)mu_a>B. The support is at most 32 dimensions.

## 5. Complete bounded decoder and fixed original bit costs

Given any written rational tensor proposal Z, first test symmetry,
membership in the exact lattice Lambda_4, nonzeroness, PSD, and
Tr(G_a Z)<=B. Test its ordinary rank BEFORE any lattice optimization.
Reject rank greater than 508 (or 32 for the explicitly stronger
promised interface). On remaining proposals compute

    Lambda=L_a intersect im_Q(Z)

by ordinary saturation/HNF, and run exact fixed-dimensional SVP in
this original support with its inherited Gram. Verify the returned
word in original L, its original class a, and q(x)<=B. Return it only
after those exact checks. On promised inputs (8)--(9) prove success
for EVERY nonzero eligible proposal; on all other proposals the same
algorithm has bounded written-bit cost and returns only verified words.

All coordinates and caps are charged in binary. For eligible PSD Z,
0<=Z<=B G_a^(-1); denominator four and exact rational inverse-Gram
bounds imply polynomial candidate bit length in the original input
and log(2+B). Integer normal forms and support-Gram construction have
polynomial bit cost in the supplied data. Exact SVP in dimensions at
most 508, 32 or eight has a constant dimension factor and polynomial
written-bit cost. Fixed-dimensional algorithms from the existing
quartic readout suffice; no list of all support points is required.

For a supplied exact trace optimizer use the ordinary-rank-eight gate,
compute the exact support minimum, and test it against B. If (1) holds
and the minimum is through B, its original class is a. A minimizer is not
supplied by this decoder.

If the written proposal is oversized or malformed, its reading and
rejection cost is charged to its own written length; a proposed global
supplier must have a uniform output-length and all-call time bound.
Probabilistic support-SVP implementations can be amplified to any
specified total failure budget, or a deterministic fixed-dimensional
exact routine can be used. The decoder does not require a supplier to
certify emptiness.

## 6. Prior credit and remaining obligation

The [prior quartic Hermitian theorem](../../QUARTIC_HERMITIAN_TRACE.md)
proves the native quartic minimum identity,
the support inequality, PID and scalar-unit arguments, and the
eight-dimensional exact-optimizer extraction. Its proof already works
with the inherited positive metric used here. The present composition
extends its exact image identity to arbitrary projective inputs,
acquires that image directly by HNF, filters the original primitive
class by (2), and prices ANY accepted point under the original or
stronger primitive promise.

The published [Gaussian affine PSD capture](GAUSSIAN_AFFINE_PSD_CAPTURE.md) and
[full cyclotomic averaging](FULL_CYCLOTOMIC_AVERAGE_PARITY.md) retain the relevant distinction:
additional averaging changes the integral image. A_4(x x^t) need not
belong to the Gaussian image even for a shortest x. The separate
quartic support decoder above operates on its actual image and is
therefore consistent with that integral-image loss.

No fixed-rank claim about an unknown point reduces the number of
unknown integer coordinates in (6). Fixed-dimension integer convex
optimization charges those coordinates, not the support dimension
proved AFTER a point is supplied. The half-size formulation and its
complete promised decoder do not acquire an integer PSD point in
quasipolynomial time. No uniform arbitrary-binary-cap acquisition or
global minimum algorithm is concluded.

## 7. An integral metric change with odd minimum

First replace the rational cap by b=floor(B). Original word energies
are integers, so this changes no original cap set. Reject b<1, when
there is no nonzero original word through the cap. In this section
assume b>=1 and retain the filtered module L_a from (2).

Choose an F_2-linear functional lambda on L/pi L with lambda(a)=1.
The projective Hom-lifting argument in [full cyclotomic averaging](FULL_CYCLOTOMIC_AVERAGE_PARITY.md)
acquires an R-linear map ell:L->R reducing to lambda: solve the integer
mark-intertwining equations with the required modulo-two coefficient
sums. Projectivity proves solvability, and integer normal forms give
polynomial-height coefficients. Let E_ell be the integer matrix of ell
from the original L-basis to the power basis of R, and put
q_0(z)=Tr_(K/Q)(z bar(z))/n. In the original ordinary L-basis put

    B_ell=E_ell^t E_ell,
    p(x)=x^t B_ell x=q_0(ell(x)),
    p(x) mod 2=lambda([x]).                              (10)

The form p is nonnegative, integral and J-invariant. Acquire an integer
C>=max(1,Tr(G^(-1)B_ell)), for example by rational inversion and ceiling.
The largest eigenvalue of G^(-1/2)B_ell G^(-1/2) is at most its trace,
so 0<=p(x)<=Cq(x) for every real x. Set

    M=Cb+1,
    G'=2MG+B_ell,       q'(x)=2Mq(x)+p(x),
    b'=2Mb+Cb.                                          (11)

This is an acquired positive integral J-invariant Gram on the ORIGINAL
module. Restrict it to the same acquired L_a basis; the module, mark,
inclusion and image lattice Lambda_4 are unchanged.

For any original word, q(x)<=b implies q'(x)<=b'. Conversely, if
q(x)>=b+1 then q'(x)>=2M(b+1)>b', because 2M>Cb. Therefore

    {x in L:q'(x)<=b'}={x in L:q(x)<=b}.
    q(x)<q(y)<=b  implies q'(x)<q'(y).                   (12)

The second assertion is grade ordering WITHIN the old cap: for
integer grades j<k<=b, the largest possible lower-grade value is at
most 2Mj+Cj, strictly less than 2M(j+1). No global ordering assertion
outside the original cap is needed or made.

The original promise mu_q(pi L)>B implies mu_q'(pi L)>b', by (12).
If the requested positive query holds, some nonzero L_a word has
q'<=b'. Every GLOBAL q'-minimum of L_a then lies in this cap, has
original class a, and hence has p odd by (10). Its minimum value
mu'_a is therefore an odd integer. Moreover, grade ordering proves
that each such word minimizes the original q on L_a:

    mu_q'(pi L)>b',
    mu'_a is odd,
    argmin_(L_a minus {0}) q' subset argmin_(L_a minus {0}) q.
                                                            (13)

Here the odd minimum and the argmin assertion concern the FILTERED
module L_a on a positive call; no assertion about the q'-minimum of
the whole unfiltered L is made.

Apply the quartic formulation to L_a with this new metric. In a proof
S-basis its Hermitian Gram H' is integral over S. Indeed the normalized
trace pairing on S has the orthonormal power basis and is selfdual;
all original pairings with S-multiples are integral. This integrality
is retained on every saturated support.

By (8), an exact trace optimizer Y has trace mu'_a and E-rank at most
two. The odd-minimum argument in [prior quartic Hermitian theorem](../../QUARTIC_HERMITIAN_TRACE.md) now
eliminates the two exceptional non-pure cases explicitly. Write its
support decomposition as Y=U A U^dagger and H'_U=U^dagger H'U.

* If its rank is two, equality in (7), the Hermite bound gamma_8=2,
  and all embedding AM--GM inequalities forces
  H'_U A=(mu'_a/2)Id. Both matrices have entries in S, so
  mu'_a/2 belongs to S intersect Q=Z, contradicting oddness.
* In rank one, put A=(alpha). If alpha is not a unit, equality in
  the scalar argument of Section 3 forces its real quadratic norm
  to be two and H'_U alpha=mu'_a. Taking real quadratic norms,
  with H'_U an algebraic integer, makes (mu'_a)^2 divisible by two,
  again a contradiction.

Thus alpha is a totally positive unit and alpha=epsilon^2 as before.
EVERY exact minimizing Y is an actual integral S-word covariance:

    Y=(U epsilon)(U epsilon)^dagger,
    rank_Q Z_Y=4.                                       (14)

Given a purported exact optimizer, first perform all the exact proposal
tests of Section 5 using the restricted new Gram and cap b'. Reject
ordinary rank other than four BEFORE optimization, saturate its
original support, run exact four-dimensional SVP for q', and verify
original membership, class a and q<=b. On the stated optimizer promise
this returns an original
minimum in L_a, hence a requested original cap word. As before, every
other proposal is processed in bounded written time and only verified
words may be returned. This does not test or acquire global optimality.

The lift ell, C, M, G', b' and the filtered Gram all have polynomial
bit length in the fixed original input and log(2+B); the numerical
value of b' is not a running-time parameter in this fixed-dimensional
readout. A general cap point is still handled by Section 5 with its
508-dimensional gate under the transformed original promise. Neither
oddness of mu'_a nor (14) forces arbitrary cap points to be pure, and
no integer-point or exact-optimizer supplier is proved.

All four full working-copy and final repository-copy reviews through
(14), Sections 1--7: PASS. Final scope, notation and factual review
metadata were saved and read back. The source is frozen; publication
is governed by the separate exact-byte batch release.
