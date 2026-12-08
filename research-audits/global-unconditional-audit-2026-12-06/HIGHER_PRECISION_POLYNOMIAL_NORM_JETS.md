# Higher precision for polynomial norm jets

This gives an explicit precision-dependent algorithm beyond the
[two-layer theorem](TWO_LAYER_POLYNOMIAL_NORM_JETS.md). For products of at
most v specified normalized jets, modulo 2^a the Boolean support bound is

    d_a = 2R + [2(a-1)+v]*(log_2(e)+1).                      (1)

Binary multiplicities do not enlarge this exponent. Characteristic-four
and higher coefficient extraction has a separately charged 2^a cost.
Consequently polylogarithmic precision remains quasipolynomial, including
new joint divisions through that precision. The cost is NOT polynomial
in unrestricted a, and full high-depth saturation/global SVP coverage
does not follow. No numerical experiment is part of this note.

## Columns and source grid

Use A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], pi=1-zeta_(4e), with e dyadic,
and tau=Tr_(B/A)/e:B->A integral. Write E=log_2(e), L=E+1. The common
source is z in B^R. Supply integral affine B-linear coefficient forms in

    F_i(T,z)=sum_(j=0)^(k_i) f_ij(z) T^j,
    A_i(T)=N_(B/A)(F_i(T)),
    B_s(T)=product_i A_i(T)^s_i=sum_h b_h T^h,
    g=gcd_i s_i,  d_h=eg/gcd(eg,h),  Phi_h=b_h/d_h.           (2)

The positive weights s_i and indices h are binary. The numerical
parameter degrees K=sum_i k_i are charged. Use gcd(eg,0)=eg.
The determinant derivative proves coefficient-integrality as in
[ARBITRARY_PARAMETER_NORM_JET_DRAFT](ARBITRARY_PARAMETER_NORM_JET_DRAFT.md).
A bank column may be a product of at most v such jets, all on the same
source, followed by an integral A-linear combination.

For precision 2^a, a>=1, use the 2aeR binary pi-coordinate bits of
B^R/(2^a B)^R. This is a set of representatives because
(2^a)B=(pi^(2ae))B. Fix the LOW 2R bits (the first two pi digits of
each source coordinate), and call the remaining bits high. All Boolean
expansions below are multilinear expansions on the actual binary cube;
their coefficients are finite differences, not formal Taylor coefficients.

## A carry bound for products of traces

Let H in B[z_1,...,z_R] and let w(H) be the largest sum of binary
popcounts of the source exponents of one of its monomials. On any
integral affine binary lift grid, the Boolean coefficient on a support S
of H or tau(H) is divisible by

    2^max(0, |S|-w(H)).                                     (3)

For a monomial, expand each source power by the multinomial theorem.
The 2-adic valuation of the multinomial coefficient is the sum of the
popcounts of its parts minus the popcount of its total exponent. Each
occupied Boolean bit contributes at least one to the first sum. Affine
constant terms only add nonnegative contributions. Boolean reduction
identifies repeated occurrences of a bit, and summation preserves the
bound. The integral map tau also preserves every factor 2^b.

For a product of trace polynomials, add their weights. The union of the
supports in a product has size at most their sum, so (3) is stable under
such products. In particular, apply the multinomial argument DIRECTLY
to the affine binary expression F(T) over B[T]. A coefficient of
tau(F(T)^r) then obeys (3) with the filtered bound popcount(r),
independently of the parameter degree of F. The unweighted monomial
quantity w(H) for an expanded H=F^r can be larger: its compensating
divisible coefficients are retained by this direct argument. A coefficient
of tau(F(T)^r T F'(T)) obeys the filtered bound popcount(r)+1.

This bound accounts for characteristic-four carries. It does not use
the false identity (x+y)^2=x^2+y^2 modulo four.

## Integral Newton partitions at the dyadic place

Write C_j(F) for the coefficient of U^j in det(1+U M_F), where M_F is
multiplication by F. The formal identity over the fraction field is

    sum_j C_j(F) U^j
       = exp(e*sum_(r>=1) (-1)^(r-1) tau(F^r) U^r/r).       (4)

A partition of j with multiplicities m_r has w=sum_r m_r parts and
scalar, up to sign,

    c = e^w / (product_r r^m_r m_r!).                        (5)

For 0<j<=e, every such scalar is 2-adically integral; more precisely

    v_2(c)>=w-1,  and v_2(c)>=w if j<e.                     (6)

Here v_2 is the ordinary valuation of the rational scalar. Odd
denominators in (5) are units and are not discarded. To prove (6), use

    sum_r v_2(m_r!) <= w-1,
    sum_r m_r log_2(e/r) >= w log_2(e*w/j).

The second inequality is Jensen's inequality for -log. Since
v_2(r)<=log_2(r), this gives

    v_2(c) >= w log_2(w)-w+1.

The right side is at least w-1 for integer w>=1. If j<e the Jensen
bound is strict, and integrality of v_2(c) gives the second bound in
(6). For w>=3 the displayed bound is already strictly greater than
w-1; the strict j<e condition handles w=1,2. The empty partition of
j=0 has scalar one.

Thus truncating (4) modulo 2^a uses at most a trace factors for C_e,
and fewer than a for C_j with j<e. This is a proof device: the algorithm
below does not enumerate these partitions.

## The filtered multiplication bound

Fix the low 2R bits. For a high-support coefficient, use ord_2 to mean
the largest INTEGER b for which it lies in 2^b A (coefficientwise in T).
This avoids confusing the integer filtration with half-integral
Gaussian valuations.

The partition bounds and (3) imply that N(F)=C_e(F), modulo 2^a,
has high Boolean degree at most aL. Indeed a partition scalar of
valuation c<a has at most c+1 traces, so its surviving support is at
most

    (c+1)L + a-1-c <= aL.                                  (7)

The adjugate element is a signed sum of C_j(F) F^(e-1-j), 0<=j<e.
Therefore

    D_F(T)=tau(T F'(T) adj_B(F(T)))                         (8)

has the SAME bound aL. For j>0, a scalar of valuation c has at most
c traces by the strict part of (6); the extra trace in (8) has weight
at most L. For j=0 only that extra trace is present. Equation (7)
applies again. These bounds are coefficientwise in T.

Equivalently, a high-support coefficient of either N(F) or D_F whose
ord_2 is b can have support size at most (b+1)L. There is an additional
fact for N(F): its reduction modulo two depends only on the fixed low
bits, by the norm-ring map B/pi^2 -> A/rho^2. Every NONEMPTY high-support
coefficient of N(F) is therefore divisible by two. Consequently

    |S| <= 2bL                                             (9)

for such a coefficient. The empty support satisfies (9) as well.

Property (9) is closed under products, sums and arbitrary nonnegative
integer powers: valuations add and the union support is no larger than
the sum of supports. A D_F factor instead contributes at most (b+1)L.
Thus a product of an arbitrary number of raw norm factors and at most
v derivative factors D_F, modulo 2^a, has high support at most

    [2(a-1)+v]L.                                          (10)

Restore the common low bits. Their coefficient functions are arbitrary
functions of only 2R bits, so they add at most 2R to the total degree.
They are paid once, not once per norm factor or tensor multiplicity.

Finally, for h>0 with v_2(h)<=v_2(eg), the exact derivative relation
expresses Phi_h as an ODD-INTEGER inverse times the coefficient of

    sum_i (s_i/g) D_(F_i) A_i^(s_i-1) product_(l!=i) A_l^s_l.

For h=0 or v_2(h)>v_2(eg), its known divisor is odd and the raw
coefficient suffices after multiplication by its inverse. At precision
above two these odd inverses must actually be computed; they are not
silently replaced by one. Products of v jets use at most v derivative
factors. This proves (1) without a dependence on the binary weights.

## Coefficient extraction in characteristic four and higher

At one physical input, A_i and D_(F_i) modulo 2^a can be obtained by
division-free determinant/adjugate arithmetic in the multiplication
algebra. Degrees are at most e*k_i. The map tau extracts the constant
coefficient in the Gaussian power basis, so its evaluation requires
no division by e at finite precision. This has polynomial cost in
e,K,a and the written coefficient bits.

The powers s_i are handled by the following lifting identity. For any
polynomial P over A and j>=a-1,

    P(U)^(2^j)
      = [P^[2^(j-a+1)](U^(2^(j-a+1)))]^(2^(a-1)) mod 2^a. (11)

Brackets on P raise each coefficient to the displayed power, keeping
the parameter exponent unchanged. To prove (11), first use Frobenius
only modulo two. Then use

    X=Y mod 2  =>  X^(2^b)=Y^(2^b) mod 2^(b+1),

which follows from v_2 binom(2^b,r)>=b-v_2(r) and r-v_2(r)>=1.
This implication holds in any commutative integral ring. It does NOT
assert that Frobenius is a ring homomorphism modulo four.

Expand the exponent of each P_i in binary. Put the finitely many bits
j<a-1 into a polynomial at shift zero. For every higher bit j, use (11)
at shift j-a+1. Group the result as

    product_(b>=0) H_b(U^(2^b)).                            (12)

If D=sum_i deg P_i, every H_b has degree at most 2^a D, including
the shift-zero group. Its coefficients are obtained by literal modular
powers and polynomial arithmetic. Thus the binary carry recurrence

    carry_previous + nu = bit_b(q) + 2*carry_next

has width at most 2^a D+1. Its transition weights are the coefficients
of H_b in A/(2^a). Initial and final carry are zero. After the exponent
bits end, flush using H_b=1. The number of layers is polynomial in the
binary weights/index lengths and log(D+1)+a.

For the derivative branch, contract with each coefficient of D_(F_i),
whose numerical degree is at most e*k_i. Consequently one jet evaluation
has cost polynomial in

    2^a*e*K, a, written factor counts, binary weights/indices,
    original coefficient bit lengths.                      (13)

Use K+1 in degenerate constant-only cases. The number of written
factors is charged separately. Odd inverses in the preceding section
are computed modulo 2^a by ordinary integer modular arithmetic.
There is no precision cost proportional to v_2(eg) and no expansion
of a power of numerical degree proportional to s_i.

The 2^a factor is explicit. This coefficient extractor does not establish
polynomial cost in arbitrary output precision a, nor polynomial cost
in log(K) for a binary-sparse parameter polynomial of huge degree.

## Complete value module and newly acquired divisions

For P written bank columns, evaluate their joint value vector on every
binary input word of support at most min(d_a,2aeR). Boolean finite
differences express every nonzero coefficient row using those values;
conversely every value is a sum of coefficient rows. The values therefore
generate the COMPLETE joint module over A/(2^a). Howell/Smith arithmetic
then acquires it exactly. A bound on the bit cost is

    P*(1+2aeR)^O(d_a)
        * poly(2^a e(K+1),a,written data and input bits).     (14)

This is QP in the conductor times polynomial in original coefficient
height for polylogarithmic a,R,v, conductor-polynomial e, and QP numerical
parameter degrees/explicit bank size. The dependence on binary
multiplicities has a fixed polynomial exponent. The formula, rather
than a hidden fixed-precision convention, prices other regimes.

A bounded-error random acquisition also follows. Let M be the actual
value module. It is a submodule of (A/(2^a))^P, so dim_(F_2)(M/rho M)<=P.
Every proper submodule lies in a maximal submodule; there are at most
2^P such tests M->F_2. Applying one to the Boolean coefficient rows
gives a Boolean function of degree at most d_a. A nonzero test has
nonzero mass at least 2^(-d_a). A union bound and Nakayama's lemma give
complete module generation from

    O(2^d_a * (P+log(1/epsilon)))                            (15)

uniform physical samples with probability at least 1-epsilon. At
characteristic four and above the ambient additive group is NOT treated
as an F_2-vector space. Exact low-support acquisition remains the
deterministic verification route.

Suppose an acquired integral combination H of the ORIGINAL bank is
known to take values in rho^b A, and b+1<=2a. Its residue after division
by rho^b is determined by the acquired precision. Every Boolean
coefficient of H is a finite difference of values divisible by rho^b;
dividing the coefficient rows preserves the support bound d_a. Thus
arbitrarily many successive linear rho-divisions within this fixed
span can be handled up to the charged TOTAL depth b, without assuming
the quotient is a new B-linear source form.

Integral combinations of these divided columns can be tracked with a
common known denominator and the corresponding total precision.
Multiplying newly divided columns changes both the product count and
denominator depth; those parameters must be tracked explicitly. No
unbounded iteration at the original d_1 cost is claimed.

## Exact trace-product count and the remaining transition

The Newton proof makes a precision-dependent representation explicit:
raw characteristic coefficients modulo 2^a use at most a traces, and
proper characteristic coefficients use fewer than a. For fixed low
bits, write each raw norm polynomial as its modulo-two lift plus twice
an integral remainder. At most a-1 remainder factors survive in any
binary power modulo 2^a. Expanding those remainders into Newton terms
therefore gives a finite trace-product representation whose trace count
grows with a. The filtered proof above avoids constructing that expansion.
It does not give an exact precision-independent bounded trace count.

There is a simple reason not to infer such an exact rewrite. After
passing to a splitting field, tau(H(z)) is a sum of polynomials each
supported in ONE embedding block of the original B-linear sources.
Every monomial in a product of v such traces touches at most v blocks.
But N(z_1) contains the monomial product_sigma sigma(z_1), touching all
e blocks. Thus products of fewer than e traces of B-polynomials in
the original sources cannot represent that norm by an exact polynomial
identity, whatever their degrees or scalar denominators.

This is a restriction on that representation, not on norm algorithms:
the scalar norm-image module is already acquired by a different theorem.
Allowing coordinate norm characters separately also avoids this specific
example. Arbitrary affine norm correlations and their divided mixtures
still require a justified representation or acquisition argument.

For a written bounded-trace representation, the complementary
[all-precision trace-product operation](ALL_PRECISION_TRACE_PRODUCT_VALUE_MODULES.md)
uses unit actions and precision-independent valuation strata to make
precision cost polynomial. Its exact identity and determinant-height
steps also price complete subsequent saturation. The trace count in
the present Newton transition grows with a; it is not a free invocation
of that stronger precision guarantee for all norm-jet banks.

Finally, the coefficient-primitive norm-power bank described in
[DYADIC_TWO_NORM_COORDINATE_MODULES](DYADIC_TWO_NORM_COORDINATE_MODULES.md)
can have fixed-divisor depth K-popcount(K). Thus a polynomially large
numerical K need not have polylogarithmic saturation depth. Equation
(14) honestly leaves those cases outside its QP guarantee; it does not
override the separate precision-efficient scalar/pair algorithms.

## Review status

This is a new mathematical note; no frozen artifact or predecessor
has been edited. Root and proof_audit independently full-read the proof.
They checked the proper-partition strict valuation, high-support
filtration, lifted Frobenius with literal coefficient powers, odd
derivative inverses, and Nakayama sampling. The numerical 2^a cost and
total division depth remain explicit. The independent review is saved
in [HIGHER_PRECISION_NORM_JET_INDEPENDENT_AUDIT](HIGHER_PRECISION_NORM_JET_INDEPENDENT_AUDIT.md).
No numerical run was performed.
