# Arbitrary-parameter norm jets: residue acquisition and division scope

This extends the linear-parameter construction in
[TRACE_NORMALIZED_NORM_JET_RESIDUES](TRACE_NORMALIZED_NORM_JET_RESIDUES.md)
to a written polynomial in the auxiliary parameter T. The acquired objects
are exact FIRST residue value modules of specified coefficient-integral
jets. Binary multiplicities are permitted; numerical parameter degrees
are charged. This is not a full saturation or global SVP coverage theorem.

## Input and integral normalization

Let A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], pi=1-zeta_(4e), with e a power
of two. Write N=N_(B/A), tau=Tr_(B/A)/e. The map tau:B->A is integral,
and

    B/rho B = F_2[pi]/(pi^e),
    tau(pi^j)=1,  0<=j<e.                                  (1)

Let z in B^R be the common physical input. Supply

    F_i(T,z)=sum_(j=0)^(k_i) f_ij(z) T^j,  1<=i<=t,          (2)

where every f_ij is an integral affine B-linear form in z. Set
K=sum_i k_i. The degrees k_i and K are numerical parameters, even if
the written T-polynomials are sparse. Supply positive binary integers
s_i and put

    g=gcd_i s_i,  A_i=N(F_i),
    B_s(T)=product_i A_i(T)^s_i=sum_h b_h T^h,
    d_h=eg/gcd(eg,h),  Phi_h=b_h/d_h.                         (3)

Use gcd(eg,0)=eg. An out-of-range coefficient is zero; the degree bound
e*sum_i s_i*k_i can be computed in binary.

These are coefficient-integral polynomials in the physical coordinates.
Indeed, if adj_B(F) denotes the element whose multiplication matrix is
the adjugate of multiplication by F, the determinant derivative gives

    T A_i'/e = tau(T F_i' adj_B(F_i)),
    T B_s'/(eg)
       =sum_i (s_i/g)(T A_i'/e) A_i^(s_i-1)
                              product_(l!=i) A_l^s_l.       (4)

Both right sides are coefficient-integral. Thus eg divides h*b_h;
integer Bezout gives d_h | b_h coefficientwise. This is the known trace
divisor mechanism, not an assertion that d_h is the full value divisor.
Antecedents are
[SHARP_DYADIC_NORM_CONGRUENCE](SHARP_DYADIC_NORM_CONGRUENCE.md) and
[RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md).

## Exact residue formulas, including endpoints

Let G_i(T) be the coefficientwise B/pi -> F_2 reduction of F_i(T).
All its coefficients are affine functions of only the R source residue
bits z mod pi. In B/rho B, multiplication by F_i has characteristic
polynomial U^e-G_i(T)^e. Consequently its adjugate element reduces to
F_i^(e-1), and

    A_i(T) mod rho = G_i(T^e),
    D_i(T):=(T A_i'/e) mod rho
          =tau(T F_i'(T) F_i(T)^(e-1)) mod rho.               (5)

No nonunit physical input is inverted. Formula (5) concerns the
adjugate ELEMENT in B, before applying the integral map tau.

For h>0 put a=v_2(eg), b=v_2(h). If b<=a, the integer
h/gcd(eg,h) is odd, so (4) gives directly

    Phi_h mod rho
      =sum_i (s_i/g mod 2) [T^h]
           D_i(T) product_l G_l(T^e)^(s_l-delta_il).          (6)

This includes h divisible by e and all upper endpoints. If b>a,
d_h is odd, so Phi_h has the same residue as the raw coefficient:

    Phi_h mod rho = 0                         if e does not divide h,
                  [U^(h/e)] product_i G_i(U)^s_i otherwise. (7)

For h=0 use the raw constant coefficient. Zeroth powers are one even
when their base is zero. There is no quotient-binomial evaluation or
lifted-precision subroutine hidden in (6)--(7).

In (6), only coefficients D_i,j with j congruent to h modulo e occur;
for each one the remaining query is the coefficient at (h-j)/e of
product_l G_l(U)^(s_l-delta_il). Negative indices are zero. Since
deg D_i<=e*k_i, at most k_i+1 queries occur for a given i.

## Coefficient extraction with binary weights

For fixed physical input, let G_i in F_2[U], deg G_i<=k_i, and let
a_i be nonnegative binary exponents. Frobenius gives

    product_i G_i(U)^a_i = product_(j>=0) H_j(U^(2^j)),
    H_j(U)=product_(i: bit_j(a_i)=1) G_i(U),  deg H_j<=K.      (8)

The coefficient at q is computed by a binary carry dynamic program.
At bit j, choose an exponent nu from H_j, with its coefficient as the
F_2 transition weight, and impose

    carry_previous + nu = bit_j(q) + 2*carry_next.            (9)

The initial and final carries are zero. Every reachable carry lies in
0,...,K. After the last exponent bit, use H_j=1 and flush the carry;
O(log(q+1)+max_i log(a_i+1)+log(K+1)) layers suffice. The coefficient
query therefore costs polynomial(t,K,binary input lengths), for example
O(K^2) transition work per layer in addition to forming the H_j.
First compare q with the binary degree bound sum_i a_i*k_i.

Constructing D_i in (5) uses arithmetic in F_2[pi]/(pi^e) and
T-polynomials of degree at most e*k_i. Since

    F_i^(e-1)=product_(j=0)^(log_2(e)-1) F_i^(2^j),           (10)

this also costs polynomial(e,K,written input size). These operations
do not expand the powers s_i. Huge binary-sparse T-exponents would
give huge K and are NOT priced just by their bit lengths here.

## Boolean degree, exact value span, and sampling mass

Use the eR bits of B^R/rho B^R in its pi-power basis. Every coefficient
of a Frobenius factor in (10) is affine F_2-linear in those bits.
The coefficients of T F_i' are affine too, so every coefficient of
D_i has Boolean degree at most log_2(e)+1. This also covers e=1,
where the product in (10) is empty.

Let r_0 be the rank of the JOINT affine residue coefficient maps used
by the bank; in particular r_0<=R. All the remaining coefficient-query
functions in (6)--(7) depend on those r_0 bits. It follows that a jet
has Boolean degree at most

    r_0+log_2(e)+1.                                          (11)

For a column that is a product of at most v such jets on the same
physical source, the bound is

    d=r_0+v*(log_2(e)+1).                                    (12)

The coefficient functions from different factors still use the SAME
r_0 bits; one need not charge v*r_0. Here r_0 means the joint rank
across all factors/columns, not separate ranks for each summand.

For P written columns, evaluate their residue vector at every physical
Boolean word of Hamming weight at most min(d,eR). Their F_2 span is
the complete first residue value module. To see this, express the
vector-valued function in its multilinear Boolean monomial basis:
each coefficient is an F_2 combination of the evaluations on subsets
of its support, and every evaluation is a combination of those
coefficient vectors. No interpolation of the high physical polynomial
degree is required.

The resulting deterministic cost is bounded by

    P*(1+eR)^O(d) * poly(e,K,t,input bit lengths),              (13)

with binary s_i and h charged only by their bit lengths for these
RESIDUE operations. It is QP in the conductor times polynomial in
coefficient height when R,v are polylogarithmic, e,K and the written
bank are at most QP, and their other stated parameters obey these
bounds. The explicit factor count t may be QP: it contributes to
evaluation work, not to the support exponent in (12).

Every nonzero scalar F_2 combination of the columns has nonzero mass
at least 2^(-d) on the uniform physical residue cube. This is the
standard elementary Boolean polynomial bound, proved by induction on
degree. Thus O(2^d*(P+log(1/epsilon))) independent uniform evaluations
span the complete value image with probability at least 1-epsilon:
union-bound over the at most 2^P dual tests. This is a bounded-error
sampling claim. Exact low-support evaluation gives deterministic
certification; sample consensus alone is not a zero-error certificate.

## Representation and costs not removed by this theorem

A jet is specified by (2), binary weights, the coefficient index and
the exact divisor (3), using a coefficient-extraction representation.
The theorem computes its residue without materializing its full
coefficient array or the large binomial integers. It does not assert
that its full polynomial, dual Gram, exact value, or SOS certificate
can be output in time polynomial in the logarithm of its degree.
Those downstream numerical-degree and output-bit costs remain charged.

The affine B-linearity in (2) matters. Feeding arbitrary trace
polynomials or previously divided jets back as new coefficients does
not preserve that hypothesis. In particular tau(z) modulo rho depends
on all e physical bits, rather than just the one bit z modulo pi.
When many such scalar observables are supplied, their joint dependence
and evaluation cost must be counted; they are not free source variables.

## A fresh value division needs additional information

The first residue representation does not by itself close under a newly
discovered rho-division. This already happens in the present class for
every e. Put

    Y(z)=tau(z)=[T]N(1+Tz)/e,
    Q(z)=(Y(z)^2-Y(z))/rho.                                  (14)

Both Y and Y^2 are allowed columns. Q is integer-valued because every
element of A has residue zero or one. But Q is not coefficient-integral,
and its residue is not determined by z modulo rho B: the inputs 0 and
rho have the same such residue, whereas

    Q(0)=0,   Q(rho)=rho-1=1 mod rho.                         (15)

Thus a congruence vanishing on the first cube cannot be divided using
only its stored first-cube function. This is an information loss in
that representation, not an acquisition lower bound. The example is
easy on an enlarged input cube. The separate
[two-layer norm-jet extension](TWO_LAYER_POLYNOMIAL_NORM_JETS.md)
computes the original bank modulo rho^2 and therefore
permits ONE new division by rho. It does not follow merely from (11),
and no arbitrary repeated-division claim is made here.

There is also a complete elementary repair for a bank written as
bounded-degree polynomials in a bounded number of acquired scalar
linear traces: acquire their linear image and use the appropriate
ordinary integer-coordinate Newton grid. For one Y above, tau(B)=A,
so two Z_2 coordinates suffice. This is the low-dimensional
integer-valued-image construction of
[INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md).
The grid size and numerical degree are charged; this does not replace
the full joint norm problem by one scalar image.

## An explicit possible filtered enlargement

A useful representation-dependent bound goes beyond affine coefficients.
If H in B[z_1,...,z_R] has total degree at most D>=1, then on
B^R/rho B^R its Boolean degree, and that of tau(H), are at most

    R*(floor(log_2 D)+1).                                    (16)

Indeed a monomial product_r z_r^a_r is a product of
sum_r popcount(a_r) affine-linear Frobenius powers. Summation and the
linear map tau do not increase the bound. A product of v such trace
polynomials has at most v times the bound in (16). Coefficient-circuit
evaluation or coefficient extraction must itself be supplied at the
claimed cost; (16) alone is not an algorithm for extracting a coefficient
of an arbitrary succinct circuit.

This suggests tracking both input precision and Boolean degree, together
with a written bounded trace-product representation. It leaves a precise
missing implication: after an arbitrary acquired rho-division, must the
new residue have such a representation with QP evaluation cost and
polylogarithmically bounded trace-product count/source complexity?
Neither (4) nor Boolean degree of the previous residue proves this.
Galois conjugates of the physical input must not silently be treated
as additional independent B-linear source coordinates at no cost;
expanding all conjugates can change the parameter count by a factor e.

The proved advance here is uniform residue acquisition for the entire
written arbitrary-T trace-divisor family, including binary high
multiplicities. Its relation to repeated saturation is the explicit
precision obligation above, not an asserted closure theorem.

## Review and execution status

This is a separate mathematical draft; no signed-off predecessor or
frozen experiment has been changed. Root checked the endpoint derivative
simplification and parameter-degree cost. Proof_audit independently
full-read the complete saved draft and confirmed its normalization,
carry algorithm, joint Boolean-degree scope, and division limitations.
The two-layer extension is stated in
[TWO_LAYER_POLYNOMIAL_NORM_JETS](TWO_LAYER_POLYNOMIAL_NORM_JETS.md) and
independently checked in
[TWO_LAYER_POLYNOMIAL_NORM_JET_AUDIT](TWO_LAYER_POLYNOMIAL_NORM_JET_AUDIT.md).
No numerical experiment or solver execution was performed for this note.
