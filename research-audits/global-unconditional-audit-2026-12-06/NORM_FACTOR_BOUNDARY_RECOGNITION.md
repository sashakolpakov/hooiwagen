# Recognizing norm factors in acquired boundary equations

This is an exact readout branch for a=0 boundaries of the
[compact profile operation](COMPACT_HIGH_DEGREE_PROFILE_ACQUISITION.md).
It can recover a lower-field linear kernel from an acquired polynomial
equation without selecting that kernel beforehand. It does not promise
that every acquired relation, or a chosen basis of relations, has the
recognized structure.

## Descend the acquired equations before recognition

Supporting pencils can have real algebraic coefficients even for
rational input. Keep their exact acquired coefficient field and charge
its degree and height. Choose independent coefficient columns C_0 by
the acquired dual Gram, write C=C_0 L, and set M=L R L^T. At an a=0
PSD boundary, M is PSD and every actual profile satisfies

    M F_0(x,1)=0.

No square roots are required. Exact LDL is optional; the matrix rows
already give polynomial equations. Expand every row coefficient in a
Q-basis of its acquired number field. Since the column polynomials are
rational and x is rational, these equations are equivalent to the
resulting explicit list of rational polynomial equations. The number
of rows grows by at most the field degree. The compact-profile algebraic
sample bounds price this degree, height and linear algebra; none is
silently assumed constant.

Return the rows to the original column coordinates and include the
known column identities from the nullspace of K_C. Rational row-space
intersection can then eliminate padding and undesired columns.
Apply the recognizer below to a resulting rational basis of
equations involving only a designated unshifted norm-product portfolio.
This is a priced finite procedure. It does not search every possible
linear combination of the relation space for a favorable factor.

## Exact local coefficient-density test

Let F be a totally real number field of degree m. Let g_i be written
local homogeneous polynomials of one common degree, with coefficient
vectors a_i in F^L in a fixed monomial basis. In Hermitian applications,
real and imaginary local coordinates put these coefficient vectors in
the real subfield. Suppose the acquired equation is

    f=sum_i c_i Norm_(F/Q)(g_i)=0,    c_i in Q.        (1)

Each embedding has its own local variable block. The actual polynomial
variables are related to these blocks by the invertible real embedding
coordinate change. Define

    G_ij=a_i dot a_j,
    beta(g)=Norm_(F/Q)(g)/g for g!=0,
    beta(0)=0 if m>1, and beta(0)=1 if m=1,
    rho=sum_ij c_i c_j beta(G_ij) a_i a_j^T.           (2)

All calculations take place in F. The beta convention is exactly the
product over the other embeddings, including the empty product at m=1.
It can be computed by a norm adjugate or by the displayed division after
testing g=0.

The coefficient tensor of (1), without expanding it, is

    T=sum_i c_i tensor_sigma sigma(a_i).

At each embedding sigma, sigma(rho) is its reduced coefficient-density
matrix: take the outer product T T^T and contract every block other than
sigma. Thus every sigma(rho) is PSD. Its trace is

    U=sum_ij c_i c_j Norm(G_ij)=||T||² in Q.

If U=0 the equation is identically zero and gives no readout. Otherwise
test rank(rho)=1 by exact field linear algebra. Since nonzero field
minors stay nonzero under embeddings, this means every one-block
flattening of T has rank one. Successive separation of the blocks then
proves that T is one pure product tensor.

Take any nonzero column b of rho and let g_b be its local polynomial.
Each sigma(b) spans the corresponding tensor factor. The following
explicit rational check acquires and verifies the scalar of the product:

    S=sum_i c_i Norm(a_i dot b),   V=Norm(b dot b)>0,
    kappa=S/V,   U-S²/V=0.                            (3)

The last equality is exactly the squared coefficient norm of
f-kappa*Norm(g_b). Thus it proves the identity without expanding the
full tensor or invoking polynomial identity testing. For rank-one rho
it holds and kappa is nonzero. The identity check can always be retained
as an independent exact verification step.

For a written portfolio of p local polynomials, this uses p² field
inner products/norms, a matrix of order L, and polynomially many further
field operations. Rational output heights are polynomial in p,L,m and
the written coefficient heights. For products of s Hermitian quadratic
factors on E-rank R, local expansion has (s+1)^{O(R)} coefficients,
which is the already charged local contraction scale. No global
monomial tensor of dimension L^m is formed.

For the disjoint embedding-variable formulation this detects a single
local norm up to a nonzero rational scalar. If the columns involve a
shared homogenizing variable t, first give each local block its own t
copy. Recognition on that polarized tensor is still a sufficient
identity certificate after diagonal pullback. It need not detect every
identity that appears only after the local t copies are identified.

## Readout of a recognized Hermitian factor

Suppose F=E^+ for a dyadic CM field E, and the input local polynomials
have balanced holomorphic and antiholomorphic degree s. The recovered
g_b has the same property. Its unique coefficient representation is

    g_b(z,conjugate(z))=m_s(z)^* B m_s(z),

where m_s lists degree-s holomorphic monomials and B is Hermitian over E.
The coefficient matrix is read directly; acquiring it is not an SDP
search for a Gram representation. Test whether B or -B is PSD at at
least one real place, using exact algebraic signs of its characteristic
coefficients or an exact Hermitian LDL test.

For z in E^R, Norm(g_b(z))=0 exactly when g_b(z)=0 in E^+. At a
semidefinite place, this holds exactly when B*m_s(z)=0: the embedding
is injective on every resulting field entry. No square roots or
extension-field factorization of B is required. If B is definite at
one place, no nonzero rational word can satisfy the equation. For s=1,
its kernel is an acquired E-linear subspace. In E-rank two, rank-one B
gives one E-line, with either sign of its nonzero eigenvalue allowed.

In E-rank two and arbitrary s, the rows of B*m_s(z) are binary
homogeneous polynomials of degree s over E. Compute their dehomogenized
gcd, take its E-linear factors, and separately check z_2=0. This yields
at most s projective E-lines containing every rational solution.
Number-field univariate factorization has polynomial written-bit cost;
see [A. K. Lenstra, Factoring polynomials over algebraic number fields,
abstract and introduction](https://ir.cwi.nl/pub/2541/2541D.pdf).
Exact integer intersection and metric transport turn each line into
an actual lower-field lattice child.

The PSD condition is a genuine recognition condition. A nonnegative
local polynomial need not have a PSD holomorphic coefficient matrix:
(|z_1|²-|z_2|²)² has an indefinite such matrix and an infinite projective
zero set. Norm-factor recognition alone does not turn that set into a
finite union of E-lines. Likewise, no result bounds the cost of finding
a favorable combination somewhere in an arbitrary relation space.

The proof auditor independently checked the adjugate convention,
partial-trace ranks, exact residual, algebraic coefficient descent and
the stated Hermitian/binary readout branches. No benchmark is asserted.
