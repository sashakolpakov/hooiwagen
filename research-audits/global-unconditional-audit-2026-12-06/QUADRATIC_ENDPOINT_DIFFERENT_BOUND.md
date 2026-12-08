# The different controls a saturated endpoint tensor bank

The quadratic algebra supplied by quartic canonical vanishing is
not an arbitrary relabelling of the original binary lattice. Its
relative order discriminant satisfies an explicit dimension-only
bound. The calculation uses the ACTUAL saturated endpoint bank,
including the ramified dyadic denominators of its spectral
idempotents.

For a selfdual binary lattice presented as an invertible ideal
over its quadratic multiplier order, the degree-k endpoint bank
has ordinary Gram determinant D^(k-1), where D is the absolute
norm of the relative order discriminant. This holds for every
numerical k>=1 and for split as well as nonsplit quadratic
algebras. Both possible ranks of the first quartic canonical
piece then give explicit bounds on D. The subsequent
[rank-two theorem](QUARTIC_RANK_TWO_AUTOMATIC_VANISHING.md) makes
vanishing automatic in both ranks, and the
[determinant twist](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
extends all these consequences to projective nonfree unimodular
binary inputs. Neither extension uses tensor semistability.
The oriented argument below remains a direct proof in its original
setting; the companions give the stronger current scope.

The formulas and canonical consequences were independently
derived before writing. Author, root, proof-auditor and results-auditor
full saved-text reviews are complete, including the final rank-one
and ramification refinements.
No mathematical program, source call, experiment or historical
replay was executed.

## 1. The actual quadratic order and the trace normalization

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K and F=K^+.
The normalized absolute trace pairing on R is unimodular.
Let E be a quadratic etale K-algebra with a positive involution
dagger extending conjugation on K. Write sigma for its
nontrivial K-linear automorphism. The two involutions commute.

Let O be an R-order in E, stable under dagger, and let I be
an invertible fractional O-ideal. Give I the original metric

    H(a,b)=Tr_(E/K)(beta a b^dagger),
    q(a)=av_K H(a,a)=2 av_E(beta a a^dagger),             (1)

where beta=beta^dagger is totally positive. Assume this ordinary
integral lattice is unimodular. In the intended application,
O is the EXACT multiplier order of the original L, and I is
the pullback of the entire original lattice from
[quadratic-site minimum transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md).
Neither O nor I is enlarged to the maximal order. That note
also proves invertibility over this quadratic multiplier order;
no global principal generator or free O-basis is assumed.

Define the relative codifferent and different by

    O^vee={x in E : Tr_(E/K)(x O) subset R},
    Dfr=(O^vee)^(-1),
    dfr=disc_R(O),       D=N_(K/Q)(dfr)>0.                (2)

Every quadratic order over a Dedekind base is locally monogenic
and its different is invertible. To see the relevant formulas
directly, localize R at a prime to a DVR A. The element 1 is
primitive in O_A: an element of K integral over A belongs to A.
Thus choose O_A=A+A tau, with tau^2-t tau+u=0 and t,u in A.
Put Delta=tau-sigma(tau). Then

    O_A^vee=Delta^(-1) O_A,
    Dfr_A=Delta O_A,
    dfr_A=(Delta^2) A.                                  (3)

Indeed the trace matrix on 1,tau has determinant t^2-4u,
and Tr(1/Delta)=0, Tr(tau/Delta)=1. These identities also
hold at dyadic primes and in the split algebra. They imply

    [O:Dfr]=D,
    N_(E/K)(Dfr)=dfr,
    Dfr^2=dfr O,       Dfr^dagger=Dfr.                   (4)

The ideal norm in (4) is the relative norm of an invertible
order ideal; its absolute norm is its lattice index. Dagger
stability follows from the trace definition of the codifferent.

Because R is selfdual for av_K, ordinary selfduality in (1)
is equivalent to Hermitian R-selfduality. Indeed testing all
R-multiples of a lattice word turns integral normalized-trace
pairings into membership of its Hermitian pairing in R.
The Hermitian dual ideal is

    I^#=beta^(-1) Dfr^(-1) (I^dagger)^(-1).

Consequently unimodularity gives the exact ideal identity

    beta I I^dagger=Dfr^(-1).                            (5)

All identities in this section can be acquired and verified by
trace-pairing linear algebra, ideal products, colon ideals and
integer normal forms. Their use does not require factoring the
order discriminant or computing the maximal order.

## 2. Saturating the endpoint bank, with all dyadic factors

Over E the rational K-space V=E splits into its two spectral
lines. Denote their primitive idempotent vectors by e_+,e_-.
For k>=1 the descended endpoint space is the K-space of tensors

    x e_+^k+sigma(x)e_-^k,       x in E.                  (6)

It has K-dimension two. In the actual invariant tensor module
Gamma_R^k I, let J_k denote the saturated intersection with
(6), identified with a fractional O-ideal by the parameter x.

Invertibility of I makes I_A=a O_A for a regular a at each
localized, semilocal order. First take a=1 and the R-local
basis 1,tau. If r=tau and s=sigma(tau), then

    e_+=(-s,1)/Delta,       e_-=(r,-1)/Delta.

Use the invariant orbit-sum basis E_i with i copies of the
second vector. The i-th coordinate of (6) is exactly

    Tr_(E/K)( x (-s)^(k-i) / Delta^k ),   0<=i<=k.        (7)

The trace applies to the WHOLE fraction. This is important for
odd k, since sigma(Delta)=-Delta. No binomial coefficient divides
these coordinates: the coordinates of a pure tensor in the
invariant orbit-sum basis are ordinary monomials.

The powers 1,s,...,s^k span O_A over A because k>=1; conversely
all higher powers lie in O_A. Thus all coordinates (7) are
integral precisely when

    x/Delta^k in O_A^vee=Delta^(-1)O_A,
    that is, x in Delta^(k-1)O_A.

For I_A=aO_A the same calculation in the basis a,a tau replaces
x by x/a^k. Therefore the global answer is

    J_k=I^k Dfr^(k-1),
    H_k(x,y)=Tr_(E/K)(beta^k x y^dagger).                 (8)

The metric follows because the two idempotent directions are
orthogonal. Local changes of generator multiply a by a unit
of O_A and Delta by a unit of A, so (8) glues intrinsically.
The formula retains all conductor and dyadic saturation data.
It is not the lattice obtained by independently rounding the
two spectral coefficients.

## 3. Exact Gram determinant from the dual ideal

Combining (5) with (8) gives

    beta^k J_k J_k^dagger=Dfr^(k-2).

Using the relative trace dual as in section 1 therefore gives

    J_k^#=J_k Dfr^(-(k-1)).                              (9)

In particular J_k is an integral ordinary lattice; for k=1
this is the original selfdual lattice. For k>=2 the relative
pairing values are integral already before normalized absolute
trace, since Dfr^(k-2) is contained in O.

Multiplication by an invertible order ideal preserves the
local lengths that compute the index in (9). Thus

    det G_(J_k)=[J_k^#:J_k]=D^(k-1),
    delta_k=nd(J_k)^2=D^((k-1)/(2n)).                    (10)

Here the ORDINARY dimension is 2n, not n. Equation (10) uses
the metric (1), namely av_K Tr_(E/K), with its factor two
relative to av_E. No additional real-field or trace scaling
is suppressed.

The same local calculation without unimodularity gives the
determinant comparison

    delta_k=nd(I)^(2k) D^((k-1)/(2n)).                   (11)

One can obtain (11) from determinant lines: the ideal I^k and
metric beta^k supply the k-th power of the original determinant,
while the different in (8) leaves exactly k-1 relative
discriminant factors. The selfdual proof (9) is sufficient for
all canonical applications here.

Norming (5) also shows that D is a perfect square integer.
Indeed N_(E/Q)(beta) is the square of a positive rational
number because beta belongs to E^+, and the norms of I and
I^dagger coincide. Hence D^(-1) is a rational square; since
D is an integer, it is an integer square.

## 4. Both ranks of a quartic canonical piece

This section records the oriented proof. The two companion results
above remove its freeness and extra rank-two vanishing assumptions;
their rational involution need not preserve the integral lattice.

Return to a free unimodular binary marked L and its first
canonical S in Gamma_R^4 L. The first canonical slope satisfies

    nd(S)^2<=a_4,
    a_4=(product_(i=0)^4 binomial(4,i))^(1/5)=96^(1/5).

If S has R-rank one, its middle catalecticant P vanishes
automatically. Indeed P is an integral cubic polynomial law
into (det_R L)^6. The
[weighted Frobenius bound](CANONICAL_CATALECTICANT_VANISHING.md#a-valid-frobenius-bound-and-the-symmetric-functional-norm)
at s=2 gives, at every complex embedding,

    ||P(t)||^(2/3)<=||t||^2/C_2,
    C_2=3*2^(2/3).

On a projective line the restriction is an integral linear
map S^tensor 3 -> (det_R L)^6: local cubic coefficients glue
directly, with no polarization denominator. If it is nonzero,
its placewise operator norm is at most C_2^(-3/2). Taking
normalized determinants and the integral image index, while
nd((det_R L)^6)=1, gives

    nd(S)^3>=C_2^(3/2),
    hence nd(S)^2>=C_2>a_4,

a contradiction. This argument uses only multiplicativity
for metrized projective lines, not a general semistability
theorem for tensor products. The vanishing argument itself
also applies to a nonfree projective unimodular binary L;
it does not use the antiunitary. The endpoint-algebra
consequences below retain the free-source hypothesis that
supplies the integral antiunitary T.

In the remaining discussion assume either rank one, where the
preceding proof applies, or verified identical vanishing of P.
The
[quartic common-support theorem](QUARTIC_CANONICAL_COMMON_ANNIHILATOR.md)
and the quaternionic argument in
[quadratic-site minimum transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md)
give a unique reduced orthogonal pair and its actual order O.
The rank of S is one or two, and the pure-power-line alternative
is excluded by the integral antiunitary T with T^2=-1.

### Rank two: the full endpoint bank

If S has R-rank two, its rational space is the entire endpoint
space. Both S and J_4 are saturated intersections with the
same space, so S=J_4. Equation (10) proves

    D^(3/(2n))<=96^(1/5),
    D<=96^(2n/15),
    D^(1/n)<=96^(2/15).                                 (12)

### Rank one: equal endpoint energies

Write T_[4]=Gamma^4(T) for the induced tensor action, not the
fourfold composition of T. It has square one and preserves S.
On any nonzero K-generator t of S_K write `T_[4](t)=lambda t`.
Then lambda bar(lambda)=1. Hilbert 90 here is explicit: if
lambda!=-1, multiply t by 1+lambda; if lambda=-1, multiply
it by i. The resulting generator is fixed by T_[4]. These
field operations have polynomial written-bit cost.

Identify this generator with its regular endpoint coefficient
x in (6). Its two weighted endpoint energies are equal:
T_[4] interchanges the endpoints isometrically and fixes the
tensor. Thus

    h=beta^4 x x^dagger is fixed by sigma and dagger,
    so h belongs to F and is totally positive.           (13)

For an algebraic verification, put rho=sigma dagger.
In the E-model the original antiunitary has form T(z)=c rho(z),
with beta c c^dagger=sigma(beta). The fixed tensor satisfies
x=c^4 rho(x), giving
beta^4 x x^dagger=sigma(beta^4 x x^dagger).
In the split case a fixed nonzero tensor has both endpoint
coefficients nonzero, so x is regular there as well.

Write the actual rank-one module as S=Cx for a fractional
R-ideal C. Its restricted metric is av_K(2h z bar(z)), so

    A=h C bar(C),
    nd(S)^2=2 N_(K/Q)(A)^(1/n).                         (14)

Initially A may be a fractional ideal. Since Cx is contained
in the O-ideal J_4, so is Cx O. Multiply this inclusion by its
dagger conjugate and by beta^4. Equations (4)--(5) give

    A O subset beta^4 J_4 J_4^dagger
              =Dfr^2=dfr O.

Contracting to K gives A subset dfr: O intersect K=R, and
extension and contraction preserve fractional ideals of the
Dedekind base. In particular A is integral and N_K(A)>=D.
Therefore

    nd(S)^2>=2 D^(1/n),
    D<=(96^(1/5)/2)^n=3^(n/5).                          (15)

This argument does not replace a rank-one piece by the whole
endpoint bank. It uses its antiunitary symmetry to compare its
two actual component energies, and keeps its coefficient ideal C.

The rank-conditioned bounds (12) and (15) are exact integer
tests: D^15<=96^(2n) and D^5<=3^n, respectively. They restrict
the SPECIFIC canonical-site algebra and its multiplier order.
They do not follow for the generic balanced algebra chosen in
(19)--(20) of the transfer note.

## 5. Conductor bounds and concrete exclusions

Let O_E be the maximal order of the etale algebra E. Its
relative order discriminant satisfies

    D=N_K(disc_R O_E) [O_E:O]^2.

Thus the uniform bound from (12), valid in either rank, gives

    [O_E:O]<=96^(n/15),
    |disc_Z O|=n^(2n)D<=n^(2n)96^(2n/15).                (16)

For rank one the sharper index bound is 3^(n/10).
The equality for the absolute order discriminant uses
|disc_Z R|=n^n. Computing O_E is not needed to infer either
inequality. These are dimension-only bounds on written
arithmetic data. The index bounds are still exponential in n;
they do not justify enumerating all conductor residues in QP
time or solving the unary metric by a numerical-index method.

There are two immediate exclusions in the nonsplit case.

* For the next dyadic field K'=K(eta), eta^2=zeta_(2n),
  O_(K')=R+eta R has relative discriminant (4). Every smaller
  R-order has discriminant norm at least 4^n. This contradicts
  both (12) and (15). Its full degree-four endpoint bank has
  delta_4>=8; the rank-one estimate is a separate argument.
* More generally E cannot be K(sqrt d) for a genuinely new
  rational quadratic field. For n>=4, K contains Q(zeta_8)
  and hence all three quadratic fields ramified only at two.
  A new rational quadratic field has an odd ramified prime p.
  Since K/Q is unramified at p, tame quadratic ramification
  persists at every prime over p after this base change.
  Hence pR divides disc_R(O_E), and D^(1/n)>=p>=3, again
  contradicting either canonical bound.

In particular the generic K(sqrt 5) construction in the transfer
note cannot be the canonical site algebra in either rank.
This is a restriction on that distinguished algebra, not a
claim that generic CM reinterpretation fails.

There is also a precise local consequence at three. For n>=4,
the order of 3 modulo 2n is n/2, so K has exactly two primes
above 3, each of norm 3^(n/2). They are exchanged by complex
conjugation: -1 is not in the subgroup generated by 3, already
modulo 8. The ideal dfr is conjugation-stable by (4). If one
of these primes divided dfr, so would the other, giving
D>=3^n. But both canonical bounds have D^(1/n)<3. Therefore

    3 does not divide D;
    O is maximal at every prime above 3, and
    E/K is unramified there.                            (17)

This connects the distinguished order to the local arithmetic
in [local shell denominator reduction](LOCAL_SHELL_DENOMINATOR_REDUCTION.md).
It does not change that note's distinction between locally
available shell points and globally realized original words.

### A nonsplit canonical field must ramify at an odd prime other than three

There is only one nonsplit CM quadratic extension E/K with
the compatible positive involution that is unramified outside
two: the next dyadic field. Here is the short classification,
using the dyadic facts already used in
[projective right-order descent](../../PROJECTIVE_RIGHT_ORDER_DESCENT.md#bounded-integral-representatives):
the real class number h(F) is odd and every totally positive
unit of O_F is a square. The former is also explained by the
quadratic-tower argument in
[prescribed norms](../../PRESCRIBED_NORM_HARDNESS.md);
the latter has the explicit signature argument in
[determinant readings](../../SYMMETRY_SHELL_MEASUREMENTS.md#determinant-readings).
These are existing dyadic class/signature inputs, not new
class-number assumptions or algorithms.

The fixed field E^+ of dagger is a totally real quadratic
extension of F and E=K E^+. If E/K is unramified away from
two, so is E^+/F: at an odd place, ramification in a quadratic
extension of F persists under the unramified base change K/F.
Write E^+=F(sqrt(a)) with a totally positive. Put

    pi=2-zeta_(2n)-zeta_(2n)^(-1).

The unique prime of F above two is (pi), and N_F(pi)=2.
All odd valuations of a are even, so

    (a)=(pi)^e A^2,       e in {0,1},

for a fractional O_F-ideal A. Since h(F) is odd, A is
principal: its square is principal and its ideal class has
order dividing two. Consequently a=pi^e b^2 epsilon with
epsilon a totally positive unit. The signature fact makes
epsilon a square. The case e=0 would make E^+=F; hence
the nonsplit case is E^+=F(sqrt(pi)). If eta^2=zeta_(2n),
then sqrt(pi)=(1-zeta_(2n))/(i eta), so

    E=K(sqrt(pi))=K(eta).

This field was excluded above by D>=4^n. Combining that
exclusion with (17), every nonsplit canonical-site field
under the stated rank/vanishing conditions must therefore
ramify at some odd rational prime other than three. The
assertion concerns field ramification, not merely a conductor
prime of a nonmaximal order. It does not give an affordable
enumeration of all remaining fields or their metric minima.

## Acquisition, prior scope and review

The canonical source call on Gamma^4 has already been charged.
Given its piece and the acquired O,I,beta, the different and
its norm are computed by a trace-dual integer lattice and
colon arithmetic. Formula (8) gives every numerical-degree
endpoint module by ideal products, with polynomial bit work
in the written inputs and k. Alternatively its saturation can
be checked directly in the existing invariant-tensor supplier.
No prime decomposition, unit selection, or numerical-index
enumeration is implicit in the determinant proof.

The local codifferent of a monogenic quadratic order and the
discriminant-index identity are classical. The repository's
[canonical catalecticant note](CANONICAL_CATALECTICANT_VANISHING.md)
provides the invariant-tensor normalization and canonical slope;
the [quadratic-site transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md)
provides the exact multiplier order, invertible ideal and metric.
The added composition identifies the saturated endpoint bank
and converts the canonical slope and antiunitary symmetry into
restrictions on the actual order.

The bound does not itself acquire positive profile values or
price optimization over I. It does not establish the original
minimum in either spectral lane; such lane containment is
unnecessary for the exact whole-lattice minimum transfer.
Rank-one first canonical
pieces have automatic catalecticant vanishing and therefore
all the stated consequences without an additional vanishing
premise. The subsequent rank-two theorem and determinant twist
give the same conclusion for either low rank on projective inputs.
No uniform assertion for an arbitrary canonical rank follows.
This is not a global unconditional QP exact-SVP theorem.

Author, root, proof-auditor and results-auditor full saved-text
reviews are complete. Only this new analytic note was edited;
no mathematical execution or replay occurred.
