# Independent all-rank Pfaffian and SOS audit

Let n>=2 be dyadic, d=rn, G integral positive definite, and J an integral
G-isometry with J^n=-I. Set m=n/2, X=[x,Jx,...,J^(n-1)x], A=GJ^m,
h=sum_(k<n)<x,J^k x> zeta^k, and P=Norm_(F/Q)(h), F=Q(zeta+zeta^-1).
No free integral module presentation is assumed.

## Sign and coefficientwise divisibility

A is nonsingular alternating because (GJ^m)^T=-GJ^m. Multiplication by
the integral unimodular J^m preserves the Smith list of G. Alternating
integral congruence normal form has blocks d_i[[0,-1],[1,0]], with d_i
dividing d_(i+1), so that list is d_1,d_1,d_2,d_2,... . Hence
delta=prod_(i<=m)d_i is the integer square root of the product of the first
n Smith invariants, computed without enumerating minors.

The orbit order gives J^m X=X T0, T0=[[0,-I_m],[I_m,0]]. Its Pfaffian is
epsilon_n=(-1)^(m(m+1)/2). The orbit Gram H=X^T GX is multiplication by h,
commutes with T0, and X^T A X=H T0. For nonzero rational x, irreducibility
of X^n+1 makes the orbit independent. H is positive definite, and Pfaffian
congruence by its positive square root yields

    Pf(X^T A X)=epsilon_n P(x).

This is a polynomial identity, extending from a dense rational set.

The gcd of order-n principal Pfaffians of A is delta: in alternating normal
form the nonzero values are products of m alternating divisors, and the
smallest such product divides all others. Pfaffian minor-summation makes
this generated ideal invariant under integral unimodular congruence. Then

    Pf(X^T A X)=sum_(|S|=n) det(X_S) Pf(A_(S,S))

proves coefficientwise divisibility. In particular P/delta belongs to Z[x],
not merely the set of integer-valued polynomials. This identity is a proof,
not an instruction to enumerate the binomial number of subsets.

For nonzero integral or rational x, every embedding of h is strictly
positive, so P is a positive integer multiple of delta on integer inputs.
For nonzero real x, strict positivity can fail: x may lie in fewer than all
embedding planes. Only nonnegativity holds there. Thus P>=delta uses both
integrality and nonzero x; it does not follow from q>0 over the reals.

## Polynomial-size compiler and its exact scope

At the m real embeddings, Fourier decomposition gives PSD quadratic forms
h_i with q=(sum h_i)/m and P=prod h_i. The balanced AM–GM construction in
[NORM_POLYNOMIAL_GRAM_CORRECTION.md](NORM_POLYNOMIAL_GRAM_CORRECTION.md)
therefore proves q^m-P as a compact weighted field-SOS, of degree n.
The integer bound q^m>=P>=delta is the previous Smith floor q^n>=delta²,
not a stronger minimum estimate. P/delta supplies additional explicit
integer arithmetic for a larger encoding.

A compiler can form the F-valued symmetric quadratic matrix of h directly
from G,J. It is PSD of rank2r at every embedding. Exact semidefinite LDL
over F is uniform: a zero pivot has a zero row, while a nonzero pivot is
positive at every embedding, since a nonzero field element has no zero
conjugate. For each totally positive pivot b, rational LDL of the inverse
trace matrix in

    b=e^T [Tr_(F/Q)(b^-1 e_i e_j)]^-1 e

gives m positive-rational weighted field squares. Alternatively, a rational
K-basis and Hermitian LDL at rank r give these leaves. Neither route needs
a free integral basis. Field inverses and matrix minor bounds give
polynomial written heights and operation counts.

Balanced means, products and geometric sums share subexpressions; powers
and degrees are O(n). A relative multiplication determinant gives P as a
polynomial circuit, without expanding coefficients or Pfaffian minors.
For rational descent, retain each field-SOS as an m-by-m polynomial matrix.
Products use L(A tensor B)L^T for the constant field multiplication tensor.
The final contraction Tr(TA)/m, T_ij=Tr(e_i e_j), equals q^m-P. Entries
remain shared rational circuits. Each m²-dimensional intermediate contracts
back to m, giving polynomial overhead per gate. Positivity follows from
positive leaves, sums, Kronecker products and constant congruences. This is
a declared matrix-SOS proof, not an expanded square list or a generic
implicit polynomial-matrix PSD oracle.

## Independent implementation guidance

One real-field norm routine can serve every rank. A fixed-sign Pfaffian of
M_f T0 computes Norm_F(f); Pf²=det(M_f) alone cannot test its sign. Include
n4, f=zeta+zeta^-1, whose real norm is -2. Zero interpolation values are
valid and must retain correct permutation signs.

For n2, P=q; for n4, P=q²-2<x,Jx>². An independent contraction can transform
these quadratic forms by the augmented inverse metric before squaring,
then apply factorial monomial weights. This avoids generic quartic
substitution. Check h(Ju,v)=zeta h(u,v), h(u,Jv)=zeta^-1 h(u,v), and Hermitian
symmetry: a conjugation error can hide inside the kernel's real-part term.
Basis-invariance tests must transport u,v together with G,J.

Useful fixed controls include a coupled rank-two Gaussian metric, the
degree-four alpha=3+sqrt2 metric, degree4/rank2 with G=I8 (diagonal
multinomial symmetric Gram), and diag(2I2,6I2), where delta=2. These test
the global operation; exact-SVP coverage is a separate question. This
audit ran no new experiment.

## Shared arithmetic between shifted norm polynomials

The root proposed, and the proof auditor independently checked, an
all-rank extension of the [dyadic norm congruence](SHARP_DYADIC_NORM_CONGRUENCE.md).
For every even positive integer Q and integral x,u,

    P(x+Qu) = P(x) mod nQ.                              (7)

This is coefficientwise in the universal x,u variables. To prove it,
write a=h(x,x) in O_F[x], and let beta be its integral norm adjugate:
Norm_F(a)=a*beta. The element beta is an integral polynomial in a,
obtained from its characteristic polynomial, so no division by a or
nonzero specialization is needed. The directional derivative is

    D_u P=Tr_F(beta*(h(u,x)+h(x,u)))
         =Tr_K(beta*h(u,x)).

The last identity uses beta fixed by conjugation and Hermitian symmetry.
Its argument lies in R[x,u], whose trace is n times its constant power-
basis coefficient. Thus every coefficient of D_u P is divisible by n.
If P(x+tu)=sum_j a_j t^j, this proves n divides j*a_j. Since n is dyadic
and Q is even, Q^(j-1) absorbs the 2-part of j. Hence each a_j Q^j,
j>=1, is divisible by nQ, proving (7). The argument is valid for
nonfree modules and every ring rank; it uses the marked Gram directly.

Dividing by delta requires explicit accounting. The earlier coefficientwise
divisibility gives Z=P/delta in Z[x]. Put

    n'=n/gcd(n,delta).

Every first derivative of Z is divisible by n'. Applying the same dyadic
Taylor argument yields

    Z(x+Qu) = Z(x) mod n'Q.                              (8)

In particular Q is retained even when delta absorbs every factor of n.
Claiming modulus nQ after normalization without further information would
be unjustified. This is a guaranteed modulus, not a maximality assertion
for a particular marked lattice.

The polynomials P and Z already have polynomial-size determinant/Pfaffian
circuits. Equations (7)--(8) supply input-derived exact arithmetic rules
between shifted compact certificates, with polynomial-bit modulus and
divisor acquisition. They do not assert that their congruences characterize
all jointly represented values, nor that a successful global proof can
always be acquired at the desired cost. No extra benchmark is run.
