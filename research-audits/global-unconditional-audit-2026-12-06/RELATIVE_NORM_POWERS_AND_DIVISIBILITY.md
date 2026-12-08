# Relative-norm powers, integer content, and coordinate repair

This sharpens the [relative-norm acquisition operation](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md).
Pure powers of a relative norm have an exact inherited kernel; they
do not receive an additional contraction gain merely by identifying
variables. New integer-valued combinations and genuinely mixed
products are distinct operations and can improve acquisition.

## Exact pure-power kernel

Write C_a=Norm_(E/Q(i))(ell_a*v), with E-degree 2m, and use the
linear-first local dual pairing

    eta_ab=ell_a H^(-T) conjugate(ell_b)^T,
    Gamma_ab=Norm_(E/Q(i))(eta_ab).

For local holomorphic powers ell_a^s, the normalized degree-s pairing
is exactly eta_ab^s. Therefore the reacquired global product-reference
kernel is

    Gamma_(s),ab=Gamma_ab^s.                            (1)

This is an entrywise power, not a matrix power. Each local coefficient
tensor ell_a^s is already symmetric. Tensoring then pulling back adds
no further projection loss on these particular columns. The same is
true of their entire real or complex linear span: its exact kernel is
the one induced by (1), including cancellations between the columns.

Equation (1) does not say that the integer coefficient lattice is
unchanged, or that arbitrary mixed products have this kernel. In
particular, the coefficients of A_v(Z)^s are new integer-valued
polynomials, with their own proved divisors.

## Acquired universal coefficient divisors

Let A(Z)=sum_(j=0)^m A_j Z^j, where every A_j is Gaussian-integer-valued.
For 0<=j<=ms, define

    g(m,s,j)=gcd{ s!/(alpha_0!...alpha_m!):
                  sum alpha_k=s, sum k*alpha_k=j }.     (2)

Every coefficient of the generic polynomial [Z^j]A(Z)^s, considered
as a polynomial in independent A_0,...,A_m, is divisible by g(m,s,j).
Hence

    B_(s,j)=[Z^j]A(Z)^s/g(m,s,j)                       (3)

is a proved Gaussian-integer-valued polynomial. Adding (3) to an
image lattice is justified by this explicit coefficient identity;
it is not arbitrary saturation of a rational polynomial span.

The divisors are acquired without enumerating all compositions.
Use the recurrence

    g(m,s,j)=gcd_(0<=a<=s)
                binomial(s,a)*g(m-1,s-a,j-m*a),         (4)

where inaccessible states have value zero, gcd ignores zeros, and
g(0,s,0)=1. The base s=0 has value one only at j=0. Recurrence (4)
peels off alpha_m=a and factors its multinomial coefficient. There
are O(m^2 s^2) states and O(m^2 s^3) transitions. All integers have
O(s log(m+1)) bits. This is polynomial bit cost in the numerical m,s.
Known individual divisors of the A_j can also be inserted as factors
in the same recurrence, retaining their explicit integrality proofs.

More explicitly, if positive integers delta_j divide A_j, use the gcd of
the weighted coefficients

    s!/(alpha_0!...alpha_m!) * product_j delta_j^alpha_j.

The recurrence gains delta_m^a in each transition, and its base becomes
g_delta(0,s,0)=delta_0^s. Its integer bit bound additionally charges
s*max_j log(delta_j). Thus individual cyclotomic divisors are retained
before the power comparison, rather than being discarded by the baseline.

Acquire the power coefficient Gram by Vandermonde inversion of (1),
then divide its j-th row and column by g(m,s,j). All further integer
image/HNF and quotient-LLL steps are unchanged. This is a concrete
integer-lattice improvement even though the grid kernel (1) is exact.

## A growing-degree calculation and its exact limitation

On the free E-rank-two metric H=I, Gamma_ab=(1+a*conjugate(b))^m.
The raw coefficient Gram for A(Z)^s is consequently

    diag{binomial(ms,j):0<=j<=ms}.                      (5)

At energy cap one, no nonzero Gaussian-integer combination in this
RAW coefficient lattice has squared norm below one, for any s.
This is a statement about that specified lattice, not about the full
integer-valued polynomial lattice.

For j=1, (2) gives g(m,s,1)=s. The divided coefficient is
A_0^(s-1) A_1, with squared norm

    binomial(ms,1)/s^2=m/s.

Choosing s=m+1 therefore acquires a strict new zero relation relative
to the raw bank. But this is not an improvement over every available
integrality normalization of the base bank. In these dyadic fields,

    Tr_(E/Q(i))(O_E)=m Z[i],

and the norm coefficient A_1 is already divisible by m. Its derivative
formula is the trace of an integral element (the product of D*v2
with the other conjugates of D*v1), so A_1/m is Gaussian-integer-valued.
At H=I this base column has squared norm 1/m and already passes when
m>1. A power comparison must retain this stronger acquired divisor;
the raw-lattice calculation alone does not establish new coverage.

There is a uniform divisor for every power coefficient, adapting the
existing trace argument in [sharp dyadic norm congruence](SHARP_DYADIC_NORM_CONGRUENCE.md).
Write a=D*v1 and b=D*v2 in O_E. Coefficientwise,

    A'(Z)=-Tr_(E/Q(i))(b*product_(sigma!=id)(sigma(a)-Z*sigma(b)))
          belongs to m Z[i][Z].

Indeed the traced polynomial has integral coefficients in O_E, and the
power basis of E=Q(i)(zeta), zeta^m=i, has trace m on 1 and zero on
zeta,...,zeta^(m-1). Hence (A^s)'=s*A^(s-1)*A' belongs to sm Z[i][Z],
and for every j,

    sm/gcd(sm,j) divides [Z^j]A(Z)^s,                 (6)

with endpoint convention gcd(sm,0)=sm. Bezout for the ordinary integers
j and sm proves the divisibility in Z[i]. It includes the odd prime
factors of s. At s=1 it gives delta_j=m/gcd(m,j). The weighted recurrence
above retains these base divisors and may acquire additional common
content. Formula (6) supplies a directly priced divisor without that DP.
This is an application of an existing trace mechanism, not a new general
trace-divisibility principle.

## Mixed products have a different exact contraction

The independently checked [mixed-product theorem](HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md)
prices products of different local forms. For two forms its exact
self-kernel is

    kappa_mixed=product_sigma
          (eta_aa,sigma*eta_bb,sigma+|eta_ab,sigma|^2)/2.

The inherited symmetric product of the two GLOBAL coefficient vectors
instead has squared norm

    kappa_inherited=(Gamma_aa*Gamma_bb+|Gamma_ab|^2)/2.

If eta_ab=0, their ratio is 2^(1-m). For m>1 this is a strict
same-variable contraction gain. The mixed local tensor was not
already symmetric at every embedding, unlike the pure powers in (1).

On free H=I, A_0*A_m is up to sign Norm_(E/Q(i))(v1*v2), with squared
norm 2^(-m). At cap one, its Gaussian integrality gives the exact
union v1=0 or v2=0 for rational E-words. The raw power-bank obstruction
(5) does not apply to this mixed-product bank.

The local pointwise inequality 4*|v1*v2|^2<=(|v1|^2+|v2|^2)^2 has
square remainder (|v1|^2-|v2|^2)^2. Product and dyadic AM--GM give
the sharper coefficient 4^(-m) against q^(2m), through the compact
field-SOS/rational matrix descent already priced in the norm-correction
note. This is further Gram correction, distinct from exact product
contraction. These symbolic free-input controls do not establish
hard-input coverage.

## What ordinary LLL can repair under input transport

An arbitrary change of E-chart can change the common-parameter
polynomial bank and its integer image, even for the same underlying
marked lattice. Its ability to express some vanishing slope does
not make that coefficient lattice or its norm certificates
chart-invariant.

There is a priced sufficient repair using the existing
[LLL-prefix and E-stable intersection mechanism](ADAPTIVE_NORM_BANK_ACQUISITION.md).
Let d be the real lattice rank, B an energy threshold, and S the
rational span of all words through B. It is E-stable. Suppose S is
proper and every lattice vector outside S has energy greater than
2^(d-1)*B. A 3/4-LLL basis b_1,...,b_d then has its first dim(S)
vectors inside S and spanning it: the successive-minimum guarantee
bounds their energies by 2^(d-1)*B, and the assumed gap forces
membership. Every remaining basis vector lies outside S and exceeds
that bound. This statement survives every unimodular input transport.

The operation does not need to assume the gap without checking a
certificate. Let k be the last index with q(b_k)<=2^(d-1)*B, or zero
if none. For j>k, LLL and size reduction give

    q(b_j)<=2^(j-1)*||b_j^*||^2,

so every tail Gram--Schmidt squared length exceeds B. The last
nonzero-coordinate argument proves that every word through B lies
in span_Q(b_1,...,b_k). Intersect this span with all its E-rotates
to obtain an E-stable subspace containing every short word. Exact
linear algebra/HNF supplies its child lattice and chart. Under the
stated gap this recovers S exactly; otherwise it can return the
whole space and decline dimension reduction.

For the explicit anisotropic family

    q=2^64*||v1-sqrt(2)*v2||^2+||v2||^2

over the quartic field, with its standard integral two-track module,
every vector outside v1=sqrt(2)*v2 has energy at least 2^64. At d=8,
B=1, this exceeds 2^(d-1)*B=128. Thus the existing LLL mechanism
repairs the transported chart defect for this family without a
norm-bank search or another benchmark run. This is a proof about
that intrinsic gap. Isolation and ordinary LLL do not supply such
a gap for every integral lattice, so it is not a uniform chart
normalization theorem for the unrestricted goal.

No frozen experiment was modified or executed for this note.
