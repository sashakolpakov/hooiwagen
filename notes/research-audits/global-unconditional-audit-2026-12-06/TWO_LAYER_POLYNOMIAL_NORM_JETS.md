# Two layers of polynomial norm coefficients and one new joint division

The sparse-support bound extends to arbitrary polynomial dependence on the
tensor parameter and to precision rho^2. Consequently one newly acquired
joint congruence can be divided by rho and its residue acquired within a
uniform quasipolynomial budget. Arbitrary repeated divisions and global SVP
coverage remain open. This is a mathematical result, without a numerical run.

## Columns and their known divisors

Put A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], pi=1-zeta_(4e), with e dyadic.
Let tau=Tr_(B/A)/e. The Gaussian basis gives tau(B) subset A. Since
(rho^2)=(2), use the two characteristic-two rings

    C=A/(2)=F_2[rho]/rho^2,
    D=B/(2)=F_2[pi]/pi^(2e).

The common source is z in B^R. Write

    F_i(T;z)=sum_(l=0)^(a_i) x_(i,l)(z) T^l,

where every x_(i,l) is an integral affine B-linear form, and give positive
binary weights s_i. Define

    A_i(T)=N(F_i(T)),
    B_0(T)=product_i A_i(T)^(s_i)=sum_h B_h T^h,
    g=gcd_i(s_i),  d_h=eg/gcd(eg,h),  Phi_h=B_h/d_h.       (1)

Use gcd(eg,0)=eg. A column is specified by forms, weights and a binary
coefficient index, without expanding powers. Numerical parameter degrees
a_i retain their explicit evaluation cost below.

The multiplication adjugate of F_i is multiplication by an element S_(F_i)
in B, polynomial in the physical coordinates. Thus the exact identity

    T A_i'(T)/e = tau(S_(F_i) T F_i'(T))

is coefficient-integral. The product derivative gives

    T B_0'(T)/(eg)
      = sum_i (s_i/g) A_i^(s_i-1) product_(j!=i) A_j^s_j
                       * tau(S_(F_i) T F_i').             (2)

Therefore eg divides h B_h coefficientwise, and Phi_h is integral. These
are specified trace divisors, not asserted maximal value divisors.

## The adjugate and norm modulo two

Every mixed coefficient of N(U+u) is even: the trace-divisor identity
e | j A_j implies this for 0<j<e, since e is a power of two. This holds
coefficientwise in the physical coordinates of u. Cayley--Hamilton inside
the multiplication algebra consequently gives

    S_u = u^(e-1) mod 2B.                                  (3)

The characteristic-zero sign disappears modulo two; for e=1, S_u=1.
Applying the integral map tau to a difference in 2B preserves divisibility
by two. Dividing the trace of an arbitrary matrix congruence by e would
not justify this step; the multiplication-algebra argument does.

The norm is additive modulo two by the same mixed-coefficient divisibility,
and is multiplicative. It induces the ring isomorphism

    nu: B/pi^2 B -> A/rho^2 A,  nu(pi)=rho.                (4)

Its kernel is pi^2 B because v_rho(N(u))=v_pi(u). Both quotient rings
have four elements. For the formal parameter, additivity and homogeneity
therefore give

    A_i(T) = P_i(T^e) mod 2,
    P_i(U)=sum_l nu(x_(i,l)) U^l in C[U].                 (5)

Formula (3) also gives

    T A_i'(T)/e = D_i(T) mod 2,
    D_i(T)=tau(F_i(T)^(e-1) T F_i'(T)) in C[T].          (6)

Here tau is F_2-linear from D to C, not a ring map.

## A parity branch avoids higher-precision division

Put a=v_2(eg). For h>0 with v_2(h)<=a, the exact relation

    [T^h] T B_0'/(eg) = (h/gcd(eg,h)) Phi_h

has an odd integer multiplier, which equals one in C. Hence

    Phi_h mod 2
      = [T^h] sum_i (s_i/g mod 2) D_i(T)
            P_i(T^e)^(s_i-1) product_(j!=i) P_j(T^e)^s_j.  (7)

For h=0, or h>0 with v_2(h)>a, d_h is odd and

    Phi_h mod 2 = [T^h] product_i P_i(T^e)^s_i.             (8)

These branches include indices divisible by e. No quotient is taken
after reducing its even divisor to zero. No precision proportional to
the valuation of the known divisor is needed. Reducing (7)--(8) further
modulo rho gives the corresponding first-layer formulas.

## Uniform Boolean support

Represent z modulo 2B by N=2eR binary pi-coordinate bits. Every F_i
coefficient is an affine F_2-linear map to D. Put ell=log_2(e). In
characteristic two,

    F_i^(e-1) = product_(j=0)^(ell-1) F_i^(2^j).

Every Frobenius power has coefficients affine-linear in the input bits.
Multiplication by T F_i' adds one such factor, and tau is linear. Every
coefficient of D_i has Boolean degree at most ell+1.

All coefficients of every P_i depend only on the SAME 2R low pi digits
of z. Let r_2<=2R be the rank of their combined affine residue map. Any
function of these bits with values in C has Boolean degree at most r_2.
Each coefficient in (7) is a sum of one D_i coefficient times such a
function. Equation (8) contains only such a function.

Products of at most v columns Phi_h, from possibly different written
families on this same source, consequently have Boolean degree at most

    d_2 = r_2+v(log_2(e)+1) <= 2R+v(log_2(e)+1).           (9)

Use the combined residue map of all families. Its bits are paid once
across the product. The bound is independent of numerical multiplicities
and parameter degrees, which still affect evaluation work.

## Coefficient extraction and its actual cost

Put L=sum_i max(1,a_i). Each D_i has degree at most e a_i and can be
computed over D using ell Frobenius powers and polynomial arithmetic,
then applying tau. This costs a polynomial in e,L and the written data.

For a coefficient of product_i P_i(U)^w_i, expand the nonnegative weights
in binary. At bit j, form

    Q_j(U)=product_(i: bit_j(w_i)=1) P_i^[2^j](U),

where the brackets apply Frobenius to every COEFFICIENT, keeping U
unchanged. The full product is product_j Q_j(U^(2^j)), and degree(Q_j)
is at most L. This coefficient twist is essential over C:
(a+b rho)^2=a. It is absent over F_2 but cannot be omitted here.

For requested exponent q, process its binary digits. A carry c and local
exponent k contribute to next carry (c+k-q_j)/2 precisely when this is
a nonnegative integer. Carries stay between zero and L. Start at zero
and require zero after the high digits have been flushed; transition
weights are the coefficients of Q_j. This has width L+1 and polynomial
cost in L, factor counts and binary exponent lengths. In (7), sum over
the at most e a_i+1 coefficients of D_i, requesting quotient exponent
(h-j)/e when it is a nonnegative integer. Cost remains polynomial.

For a bank of P columns, one physical evaluation has fixed polynomial
cost in e,R,L,P, written factor/product counts, binary weights/indices
and coefficient bits. Binary-sparse descriptions with exponentially large
numerical parameter degree do NOT establish polynomial-in-log(L) cost.
Full rational coefficients, expanded divisors and downstream outputs
retain their separate bit costs.

## Complete two-layer acquisition and sampling

Over C, Boolean finite differences express each coefficient row using
values on its support. Conversely every value is a sum of coefficient
rows. Coefficients supported on more than d_2 variables vanish. Values
on words of support at most d_2 therefore generate the entire joint
value module over C, with bit cost

    P (1+2eR)^O(d_2) poly(e,R,L,written data).              (10)

Dependence on binary weights has a fixed polynomial exponent. For
polylogarithmic R,v, quasipolynomial numerical L and explicit bank size,
and e polynomially bounded by the conductor, this is QP in the conductor
times a polynomial in original coefficient height.

Regard C^P as a 2P-dimensional F_2-space. Every additive scalar test on
the row function has Boolean degree at most d_2. A nonzero such function
is nonzero on at least 2^(-d_2) of the physical cube. A union bound over
at most 2^(2P) tests shows that

    O(2^d_2 (P+log(1/epsilon)))

uniform physical samples span the full F_2 value-row span, hence its
C-module span, with error at most epsilon. The exact low-support test
can independently certify proposed congruences.

## One newly discovered division

Let H=sum_j a_j Psi_j be an integral linear combination of these bank
columns. Suppose its acquired first layer proves H(z)=0 mod rho for all
z. The two-layer values determine (H/rho) mod rho exactly.

Every Boolean coefficient of H modulo rho^2 is divisible by rho: it is
a finite difference of values in rho C. Dividing those coefficients by
rho and reducing modulo rho retains degree d_2. Thus this NEW joint
division has exact sparse acquisition and the same proved mass bound,
on the ENLARGED 2eR-bit cube. It need not have the old eR-bit representation.
The coefficients a_j need only their residues modulo rho^2. Sums of
quotients retain degree; products have the sum of the degree bounds.

Full two-layer acquisition can also certify that a combination is
divisible by rho^2. Obtaining the residue AFTER that division can need
rho^3 precision, whose characteristic is four. The characteristic-two
argument does not apply there unchanged. Thus arbitrary repeated division
is not proved. Nor does this operation establish that a bank forces an
exact SVP threshold or a minimum-bearing locus for every input.

The root derived this extension. The proof auditor independently checked
the multiplication-algebra argument, coefficient Frobenius twist, enlarged
input cube, sampling bound and one-new-division procedure in the
[separate audit](TWO_LAYER_POLYNOMIAL_NORM_JET_AUDIT.md). No frozen
experiment or earlier result changed.
