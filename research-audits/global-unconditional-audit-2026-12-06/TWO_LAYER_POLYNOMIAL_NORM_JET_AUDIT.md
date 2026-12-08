# Two dyadic layers for polynomial-parameter norm jets

The arbitrary-parameter norm-jet formulas extend to A/rho^2=A/2, with
an enlarged input cube and Frobenius-twisted coefficient extraction.
They acquire two complete value-module layers and the first residues
after one new rho-division. They do not support unrestricted repeated
division. This is a mathematical audit; no numerical run is asserted.

The preceding [arbitrary-parameter first-layer draft](ARBITRARY_PARAMETER_NORM_JET_DRAFT.md)
was independently read in full. Its valuation split, endpoint handling,
binary-carry extraction with numerical local degree charged, and joint
residue-rank bound all check. The argument below strengthens that stated
family by one layer; it does not remove its representation restrictions.

## Input and known trace divisor

Let A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], pi=1-zeta_(4e), with e
dyadic. Put tau=Tr_(B/A)/e. Write

    F_i(T)=sum_(l=0)^(L_i) x_(i,l) T^l,
    A_i(T)=N(F_i(T)),
    H(T)=product_i A_i(T)^s_i=sum_h H_h T^h,
    g=gcd_i(s_i),  d_h=eg/gcd(eg,h),  Phi_h=H_h/d_h.

Weights s_i are positive integers in binary. Each x_(i,l) is an
integral affine B-linear form in a COMMON word z in B^R. The trace
derivative gives eg | h H_h coefficientwise, so the stated columns
are coefficient-integral. Numerical local degrees L_i and written
coefficients are charged; arbitrary binary-sparse exponents are not
given free coefficient-extraction oracles.

## Adjugates and the trace division modulo two

For any Z in B, every intermediate characteristic coefficient of
multiplication by Z is coefficientwise divisible by two. This is the
same trace-divisor fact applied to N(U-Z). Consequently its adjugate
is multiplication by an element a_Z satisfying

    a_Z = Z^(e-1) modulo 2B.

For e=1 this is exact. For e>=2 the sign disappears modulo two.
Crucially, this is a congruence in the MULTIPLICATION ALGEBRA B, not
only an entrywise congruence of arbitrary matrices. Since tau maps B
integrally to A, division of the matrix trace by e is safe:

    T A_i'(T)/e
       = tau(F_i(T)^(e-1) T F_i'(T)) modulo 2A[T].       (1)

An arbitrary matrix difference divisible by two would not by itself
justify dividing its trace by e.

The norm is additive modulo two, so

    A_i(T) = sum_l N(x_(i,l)) T^(el) modulo 2A[T].      (2)

This remains a formal-polynomial identity; no evaluation or interpolation
in T is being substituted for coefficientwise divisibility.

## Exact formulas for the two layers

Work in C=A/2, the dual-number ring F_2[rho]/rho^2. Set

    P_i(U)=sum_l (N(x_(i,l)) mod 2) U^l,
    M_i(T)=tau(F_i(T)^(e-1) T F_i'(T)) mod 2,
    M_(i,r)(U)=sum_q [T^(eq+r)]M_i(T) U^q.

For h=eq+r, 0<r<e, the derivative divided by eg and (1)--(2) give

    Phi_h = [U^q] sum_i (s_i/g mod 2)
              P_i(U)^(s_i-1) product_(j!=i)P_j(U)^s_j
              M_(i,r)(U)       in C.                   (3)

Here h/gcd(eg,h) is odd, hence equals one in C. There is no second
trace residue class contributing to this coefficient.

For h=eq, replace A_i(T) by sum_l N(x_(i,l))T^(el). The difference
is twice an integral polynomial. Its s_i-th power differs from the
unperturbed power by a multiple of 2^(v_2(s_i)+1), because
v_2(2^w binom(s_i,w))>=v_2(s_i)+1 for w>=1. The mixed-product error
is therefore divisible by 2^(v_2(g)+1). After division by
d_(eq)=g/gcd(g,q), the error STILL vanishes modulo two.

Thus the endpoint answer is the coefficient of the integral polynomial
quotient

    [U^q] product_i (sum_l Y_(i,l)U^l)^s_i
                         / (g/gcd(g,q)),               (4)

evaluated at Y_(i,l)=N(x_(i,l)) mod 2. The weighted Euler identity
proves coefficientwise divisibility before reduction. It is not legal
to divide by an even element of C.

There is a direct extraction rule avoiding that illegal operation. Let
P=product_i P_i^s_i. If q=0, or v_2(q)>v_2(g), the divisor in (4)
is odd and the answer is [U^q]P. Otherwise q/gcd(g,q) is odd, and
the answer is

    [U^q] sum_i (s_i/g mod 2) P_i^(s_i-1)
                          product_(j!=i)P_j^s_j U P_i'. (5)

Both alternatives use only polynomial arithmetic in C. Odd INTEGER
multipliers reduce to one modulo 2A; this observation would not hold
for arbitrary odd-looking Gaussian expressions without checking them.

## Boolean degree and the input cube

By the independently verified norm ring isomorphism
B/pi^2 B -> A/rho^2 A, each coefficient of P_i depends only on the
first TWO pi-digits of each input coordinate. The coefficient-query
functions contributed by the P_i in (3)--(5) therefore depend on a
common set of at most 2R binary input bits, regardless of the number
of factors or their T-degrees. The separate M_i trace coefficients
are treated on the larger cube in the next paragraph.

The full input for (1) is z modulo 2B, with 2eR independent binary
coordinates. Frobenius is F_2-linear in B/2. Since
e-1 has log_2(e) nonzero binary digits, every coefficient of
F_i(T)^(e-1) T F_i'(T) has Boolean degree at most log_2(e)+1.
Applying tau preserves this bound. Sums from coefficient extraction
do not increase it.

Consequently a mixed jet has Boolean degree at most

    2R+log_2(e)+1.

A product of at most v such jets on the SAME source has degree at most

    d_2=2R+v(log_2(e)+1).                              (6)

The coefficient-function cost is paid only once: products of those
functions remain functions of the same 2R low bits. One may replace
2R by the rank of their combined affine low-digit map. This is a
bound on the enlarged 2eR-bit cube, not the earlier eR-bit first-layer
representation.

## Coefficient extraction with binary multiplicities

The multiplicities need not be expanded numerically. For a product of
univariate polynomials over C raised to binary exponents, write each
power as a product of Frobenius layers. At binary layer j, coefficients
must also be raised to 2^j. In particular

    (a+b*rho)^2=a,    a,b in F_2.

Repeating the same coefficient polynomial at every binary layer would
be wrong. The local coefficient arrays have degrees bounded by the sum
of the numerical local degrees. A binary carry c satisfies
c_previous+chosen_exponent=q_j+2c_next, so its width is bounded by
that degree sum, independently of multiplicities. Dynamic programming
over these carries, with addition and multiplication in C, extracts
the exact coefficient with polynomial numerical-degree and binary-weight
cost. The fixed M_(i,r) factor can be included with exponent one.

Computing M_i explicitly modulo 2 has degree at most eL_i and polynomial
cost in e,L_i and the written coefficient arrays. Thus (3)--(5) have
polynomial residue-evaluation cost in numerical local T-degrees and
binary weights. This is not a polynomial-in-log-degree theorem for
arbitrary sparse T-exponents or an arbitrary coefficient circuit.

## Exact module acquisition and one new division

Boolean monomials form a basis for functions on the binary cube over
ANY coefficient ring, including C. For degree at most d_2, evaluations
at inputs of support at most d_2 recover every coefficient row by
Boolean finite differences; every other coefficient row is zero.
Thus these evaluations acquire the entire value module modulo rho^2.
The cost is the bank size times (1+2eR)^O(d_2) and the residue-evaluation
cost above. In the declared polylogarithmic rank/support regime it is
quasipolynomial, with numerical local degrees and output costs charged.

Every scalar additive F_2-dual of the bank values has Boolean degree
at most d_2. A nonzero such function has mass at least 2^(-d_2).
There are at most 2^(2P) additive duals for P C-valued columns. Hence
O(2^d_2(P+log(1/epsilon))) samples span the full F_2 value-row space
with probability at least 1-epsilon, and therefore also generate its
C-module. The deterministic low-support procedure can certify exact
congruences; random consensus alone is not a zero-error certificate.

Suppose an acquired integral combination F of the columns vanishes
modulo rho on every word. Its Boolean ANF over C then has EVERY
coefficient in rho C: uniqueness follows from the unitriangular Boolean
evaluation matrix. Dividing these coefficients by rho defines F/rho
modulo rho and preserves the degree bound (6). This is a controlled
single new division on the enlarged cube.

One can also certify a division by rho^2 when the two-layer module
proves the combination vanishes modulo rho^2. Its NEW residue modulo
rho, however, requires raw precision rho^3 and is not supplied here.
Similarly a second division of F/rho is not automatically available.
The example (Y^2-Y)/rho, Y=tau(z), illustrates why the old first-layer
cube alone was insufficient; the two-layer construction supplies the
extra information for exactly this first division.

The root proposed the two-layer extension and additive-dual sampling
bound. The proof auditor independently checked the adjugate-in-B step,
endpoint error after division, Frobenius coefficient twist, common-input
degree, exact module recovery and single-division limit. General
ramified saturation and uniformly useful SVP certificates remain open.

## Final saved-theorem review

The proof auditor subsequently read the complete saved
[TWO_LAYER_POLYNOMIAL_NORM_JETS](TWO_LAYER_POLYNOMIAL_NORM_JETS.md)
in full. Its presentation preserves the adjugate-in-B justification,
valuation branch before reduction, coefficient Frobenius twist, enlarged
2eR-bit cube, numerical parameter-degree cost, additive-dual sampling
bound and exactly one newly divided residue. The statement correctly
distinguishes certifying rho^2-divisibility from acquiring the resulting
residue, which needs rho^3 information. No mathematical correction was
required, and no numerical experiment or historical check was rerun.
