# Acquiring a product reference for homogeneous norm portfolios

This is an input-derived improvement of the compact dual Gram for a
written homogeneous norm portfolio. It applies to every real linear
combination of its columns, and therefore to integer-polynomial lattice
reduction and to algebraic parameter selection. It does not guarantee
that these operations acquire a useful relation on every lattice.

The ingredients are the existing [local Hermitian contraction](ALL_RANK_HERMITIAN_TENSOR_KERNEL.md),
the [circle reference correction](POSITIVE_REFERENCE_BOUNDARY_READOUT.md),
and the [compact dyadic AM--GM and rational matrix-SOS construction](NORM_POLYNOMIAL_GRAM_CORRECTION.md).
The new repository operation combines the local reference corrections
with a product reference before the AM--GM comparison. It is not a claim
of mathematical novelty for these Hilbert-space inequalities.

## Setup and exact normalization

Let E be a dyadic CM field of degree f=2m, F its real subfield, and let
the E-module rank be R. Use the linear-first convention

    h(z,w)=z^T H conjugate(w),   H=conjugate(H)^T,
    q(x)=av_F h(x,x)=sum_sigma q_sigma(x_sigma),
    q_sigma=h_sigma/m.

Here sigma ranges over the m embeddings of F. The real embedding blocks
are independent and have dimension 2R. A rational E-chart and H are
acquired by the orbit linear algebra in the local-kernel note; an
integral principal chart is not required.

Fix a positive numerical integer s and put K=sf=2sm. Each portfolio
column is

    P_i(x)=Norm_(F/Q) g_i(z,conjugate(z)),                (1)

where the local polynomial g_i is real-valued and has holomorphic and
antiholomorphic degrees exactly (s,s). In particular, g_i can be a
written product of s Hermitian quadratic forms. Rational scalar
normalizations of the P_i are allowed and rescale Gram rows and columns.
No positivity of g_i is needed for the Gram theorem.

In formal independent variables X=(z,w), define the local covariance

             [ 0             f H^(-T) ]
    Omega =  [ f H^(-1)      0        ],

and the unnormalized differential contraction

    L_ij=g_i(Omega partial_X) g_j(X)|_(X=0) in F.         (2)

The transpose is fixed by the linear-first convention. The acquired
canonical degree-K dual Gram is

    Gamma_can,ij=Norm_(F/Q)(L_ij)/K!.                    (3)

The field norm in (3) is applied entrywise. This matrix is nevertheless
PSD: it is the tensor-product pairing of the conjugate local coefficient
vectors. It is not a matrix determinant.

## The all-combination product-reference theorem

Define

    R0(x)=m^K product_sigma q_sigma(x_sigma)^(2s)
         =product_sigma h_sigma(x_sigma)^(2s),

    Gamma_bal,ij = Norm_(F/Q)(L_ij)/[f^K (s!)^f],
    gamma       = K!/[f^K (s!)^f].                       (4)

Then Gamma_bal=gamma*Gamma_can, and for every real coefficient vector c
and every real x,

    (sum_i c_i P_i(x))^2
       <= (c^T Gamma_bal c) R0(x)
       <= (c^T Gamma_bal c) q(x)^K.                      (5)

This is a simultaneous quadratic-form bound, not only a list of
individual column bounds. Exact polynomial dependencies are unchanged,
since gamma is a strictly positive rational scalar.

To prove it, the local degree-2s canonical dual pairing is L_ij/(2s)!.
Every g_i is invariant under the local complex phase. Circle projection
with its diagonal renormalized preserves q_sigma^(2s) and multiplies
the dual Gram on this invariant subspace by

    c_(2s)=binomial(2s,s)/2^(2s)
          =(2s)!/[4^s(s!)^2].                           (6)

Thus the local corrected dual pairing is L_ij/[4^s(s!)^2]. Take the
tensor product of these m local Hilbert spaces and scale the reference
diagonal by m^K. Its exact coefficient Gram on the pure norm columns is

    Norm_(F/Q)(L_ij)/[m^K (4^s(s!)^2)^m],

which equals (4), because m^K*4^(sm)=f^K. Hilbert-space Cauchy applies
to the entire tensor sum sum_i c_i P_i and proves the first inequality
in (5). Finally AM--GM gives

    product_sigma q_sigma <= (q/m)^m,

and proves the second inequality. These arguments also cover zero
embedding blocks by continuity.

Gamma_bal is the exact dual Gram of this declared product reference
on its supported tensor space. It is a valid acquired bound relative
to q^K. It is NOT asserted to equal the inverse Gram obtained by adding
an arbitrary SOS completion for q^K-R0. In particular, no large inverse
or choice of such a completion is hidden in (4).

## Comparison with the earlier reference corrections

Let c_K=binomial(K,K/2)/2^K. The global circle correction multiplies
Gamma_can by c_K. Applying independent circle corrections without
changing the canonical allocation of embedding degrees gives the
factor c_(2s)^m. The product reference satisfies both exact comparisons

    gamma/c_(2s)^m = K!/[m^K ((2s)!)^m] <= 1,

    gamma/c_K = [(ms)!/(s!^m m^(ms))]^2 <= 1.            (7)

Each inequality is the bound on one multinomial coefficient by the
sum of all coefficients. Both are strict for m>1. Also
c_(2s)^m<=c_K: balancing every block of 2s fair signs is an event
contained in balancing their total. For m=1 all three factors agree.

Thus (4) dominates both previously priced circle bounds on this
homogeneous portfolio. This comparison is about complete small Grams,
so it survives arbitrary real combinations and exact quotienting.

## Acquisition, proof representation, and bit cost

Local polynomials of degree 2s in 2R formal variables have at most
binomial(2R+2s,2R) monomials. The contraction in (2) is acquired in
(s+1)^O(R) field operations, with polynomial additional factors in
f,R,s and the written coefficient heights. For p columns, acquire all
p^2 contractions and their exact degree-m field norms. The normalizing
factorials contribute O(K log(K+1)) bits. The rational output heights
are polynomial in these numerical parameters and the written heights.
This charges s and K, not only their binary lengths if an exponential
number of factors was supplied by a repeated-squaring circuit.

The proof can retain local feature matrices, tensor-product gates,
their written sum of p pure coefficient tensors, and the exact small
Gram (4). The Cauchy step is verified by these local contractions and
the usual rank-one Hilbert-space PSD test. No full degree-K symmetric
tensor, product feature matrix, or expanded square list is needed.
For rational c all acquired Gram constants and the scalar conclusion
are rational. This is a compressed matrix/tensor proof with specified
positive operations, not an assertion about arbitrary circuit PSD
verification.

The AM--GM remainder is also constructive. The earlier dyadic balanced
AM--GM proof gives q^m-product_sigma h_sigma as a field SOS, now using
the positive Hermitian blocks in place of scalar blocks. Exact
Hermitian LDL and the existing positive trace-form construction supply
the field-square leaves. Multiplying by the positive geometric sum
gives

    q^(2sm)-(product_sigma h_sigma)^(2s)=q^K-R0.

The existing rational matrix-SOS descent retains all field-coordinate
cross terms through sum, Kronecker-product and rational congruence
gates. These supplied derivation rules price the rational certificate;
traces of products are not replaced by products of traces. Neither
this construction nor (5) asserts an equally small scalar-only square
list. There is no new implementation or numerical run in this note.

## Sharp normalization on unary inputs and rank-one maps

For E-rank one, let P0=Norm_(F/Q) h(x,x), the metric norm polynomial.
The balanced self-kernel of P0^s is exactly one. If the marked Gram G
is integral, its unary Pfaffian image divisor is

    delta=sqrt(det G),

and the integer orbit-index polynomial is Z=P0/delta. Consequently

    kappa_bal(Z^s)=delta^(-2s).                          (8)

The strict integer-vanishing test kappa_bal(Z^s)*B^K<1 therefore gives
exactly B<delta^(1/m)=(det G)^(1/f), independently of s. The normalizer
delta must not be silently omitted: the metric polynomial P0 and the
integer index polynomial Z have different self-kernels.

The same exactness has a useful higher-rank control. For a local
linear form ell_a (written as a row), put g_a=|ell_a z|^(2s) and

    eta_ab=ell_a H^(-T) conjugate(ell_b)^T.

Direct contraction gives

    L_ab=(s!)^2 f^(2s) (eta_ab conjugate(eta_ab))^s,
    Gamma_bal,ab=Norm_(E/Q)(eta_ab)^s.                  (9)

For a single nonzero map, (5) is pointwise sharp: independently align
each embedding vector with the dual of that local linear form and
choose equal local energies. These are real vectors; they need not
belong to the integral module. Thus sharpness does not supply a short
integral word or resolve a class obstruction. It explains precisely
why the unary single norm ray stops at the determinant floor.

## Integer-polynomial acquisition and family selection

When the written normalized columns are integer-valued on the actual
integral lattice, their integer span has an exact polynomial image
lattice. Use ker(Gamma_bal) to quotient coefficient identities by
integer normal forms, retaining integer lifts. The
[zero-lock and quotient-LLL operation](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md)
then applies with Gamma_bal: any returned polynomial P with

    kappa_bal(P)*B^K<1                                  (10)

vanishes on every integral word through B. Its subsequent conditioned
quotient Gram is valid because all candidates evaluate the already
certified equations to zero. The rank/height accounting and the
determinant sufficient condition are those in that note. Merely
saturating the integer-valued polynomial lattice is not permitted.

This supplies an acquired relation space without requiring absence of
eligible interior integer profiles. The [whole slope-family selector](GLOBAL_SLOPE_RELATION_SEARCH.md)
and its product-family extension can then search that space. Algebraic
common-parameter specializations lie in the real span of the rational
interpolation-grid columns. Since (5) holds for every real c, the Gram
bound remains valid before and after that selection. Integrality,
however, is used only for the correctly acquired integer-valued
polynomials; an arbitrary algebraic specialization is not thereby
declared integer-valued.
Common formal parameters are kept fixed across embeddings in this
interpolation statement. Substituting an algebraic parameter and then
applying an E-field norm that conjugates it is generally a different
family; formulas such as (9) do not authorize that substitution.

No general lower bound on the number of successful LLL rounds or
guarantee of a useful slope-family intersection is proved. The missing
global statement is a uniform relation-acquisition/readout guarantee
for an input-derived portfolio of affordable local size. Improving
the reference is a concrete acquisition improvement, not that guarantee.

Finally, the uniform factor gamma is restricted to homogeneous local
bidegree (s,s). Translated norm columns have several local x-degrees
and charge sectors. They require their own sector-dependent reference
and contractions; applying (4) unchanged to shifted columns is invalid.
The separate [shared-variable product reference](SHARED_T_PRODUCT_REFERENCE_ACQUISITION.md)
prices one such extension and projects out exactly acquired identities
from identifying the auxiliary variable. It has no uniform gamma rule.

The root and proof auditor independently checked this note's complete
Gram normalization, comparison inequalities, and rank-one-map formula.
