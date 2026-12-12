# Acquiring relations from Gaussian-valued relative norms

The full absolute norm is the squared modulus of a smaller relative
norm. Retaining that Gaussian-valued polynomial yields an acquired
coefficient lattice of half the polynomial degree and linear, rather
than quadratic, coefficient dimension. This uses the existing
[relative-norm two-square construction](NORM_POLYNOMIAL_GRAM_CORRECTION.md)
and [homogeneous product-reference bound](HOMOGENEOUS_PRODUCT_REFERENCE_ACQUISITION.md).
It is a concrete relation-acquisition operation, not a proof of uniform
successful capture.

## A coefficient bank with proved Gaussian integrality

Let E be a dyadic CM field of degree 2m, with Q(i) inside E. In an
acquired rational E-chart write an integral lattice word as v=(v1,v2).
Choose a positive integer D clearing this chart into O_E^2. Its bit
length and its acquisition by rational linear algebra are polynomial
in the written input. Define

    A_v(Z)=Norm_(E/Q(i))(D*v1-Z*D*v2)
          =sum_(j=0)^m A_j(v) Z^j.                     (1)

All A_j are Gaussian-integer-valued on the integral lattice. Indeed,
the multiplication determinant over the integral Gaussian basis of
O_E has entries in Z[i][Z] after the coordinate substitution. Thus
its determinant coefficients lie in Z[i]. Equivalently they are
algebraic integers fixed by Gal(E/Q(i)).

The polynomials A_0,...,A_m are linearly independent over Q(i). In real
embedding coordinates the m conjugate pairs (v1_sigma,v2_sigma) are
independent complex pairs, and their products of linear polynomials
give every complex polynomial of degree at most m. A coefficient
identity therefore has every coefficient zero. Rational E-words are
dense, so this also proves polynomial independence in the original
rational coordinates.

One may acquire the coefficient bank by the relative multiplication
determinant directly, or by evaluations at m+1 distinct Gaussian
integers a, followed by exact Vandermonde inversion. The latter is
permitted despite its rational inverse: the coefficient integrality
has been proved independently by (1). It is not arbitrary saturation
of a lattice of integer-valued grid polynomials. No multivariate
coefficient expansion in the physical word coordinates is required.

## Exact holomorphic product-reference Gram

Use the linear-first Hermitian convention

    h(z,w)=z^T H conjugate(w),   q=av_F h,
    F=E^+,   [F:Q]=m.

For a Gaussian grid point a, let ell_a=(1,-a) and define

    C_a(v)=Norm_(E/Q(i))(v1-a*v2),
    eta_ab=ell_a H^(-T) conjugate(ell_b)^T,
    Gamma_holo,ab=Norm_(E/Q(i))(eta_ab).                 (2)

Then for every complex coefficient vector c and every real embedding
word x,

    |sum_a c_a C_a(x)|^2
          <=(c^T Gamma_holo conjugate(c)) q(x)^m.        (3)

In one embedding the exact holomorphic linear dual pairing for the
reference h_sigma is eta_ab. Tensor these m local complex Hilbert
spaces. Their reference diagonal is product_sigma h_sigma, and their
coefficient pairing is precisely the relative norm in (2). Complex
Hilbert-space Cauchy applies to the entire sum. Finally
product_sigma h_sigma<=q^m by AM--GM. This proves (3) and its
linear-first orientation without a real symmetric-tensor expansion.

Scaling the grid columns to C_a(D*v) multiplies their Gram by D^(2m).
If V_aj=a^j, the coefficient-bank Gram is

    Gamma_A=D^(2m) V^(-1) Gamma_holo conjugate(V^(-1))^T. (4)

It is an exactly acquired positive definite Gaussian-rational matrix.
The relative norms in (2) are degree-m field determinants. All field
arithmetic, Vandermonde inversion, denominator scaling and output
heights have polynomial bit cost in m and the written input heights.

For comparison, the corrected absolute-norm bank P_a=|C_a|^2 has
Gram entries |Gamma_holo,ab|^2. The relative-norm bank has degree m
and rank m+1 over Q(i); its absolute-norm family has degree 2m and
rank (m+1)^2 over Q. This is a smaller acquired representation. It
does not assert that its linear relations dominate every quadratic
relation available from the larger norm bank.

## Exact Gaussian image lattice and quotient-LLL

Take the Z[i]-span of the proved integer-valued coefficient columns.
If additional written products or columns are used, compute their
exact image lattice, with integer lifts, by realifying and applying
integer normal forms to the kernel identities. Do not replace an
arbitrary independent subbank by its unproved saturation.

Write Gamma_A=A+i*B with A real symmetric and B real skew-symmetric.
For u=a+i*b in Z[i]^r the squared dual norm is

    kappa(u)=u^T Gamma_A conjugate(u)
       =[a;b]^T [[A,B],[-B,A]] [a;b].                  (5)

The displayed real rational Gram is positive definite and integral
coefficient vectors correspond exactly to Gaussian-integer
polynomial combinations. In particular,

    kappa(u)*Bcap^m<1                                  (6)

implies sum_j u_j A_j(x)=0 on every integral word of energy at most
Bcap. A nonzero Gaussian integer has squared modulus at least one;
this is the full integrality argument, with no separate real and
imaginary threshold losses.

Exact real Gram-LLL and the [bounded-height quotient closure](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md)
apply to (5). Adjoin i times every certified relation as well, so
the known-zero space is a Gaussian submodule. Multiplication by i is
an exact integral isometry of (5). Saturating the certified zero
submodule inside the fixed image lattice preserves vanishing. The
real proof of bounded lifts and recomputed quotient Grams then applies
unchanged; at most 2r successful real rounds are possible.
More explicitly, start a pair with an i-stable known-zero submodule.
After certifying a primitive real quotient vector c, the residual
of i*c is orthogonal to that of c and has the same norm. Its second
primitive real quotient round therefore also passes (division to
primitivity can only shorten it). Saturating this real two-plane
inside the original image lattice restores i-stability. Thus the
cited real bounded-lift argument applies to both rounds, rather than
assuming a separate Gaussian height theorem.

Equivalently, if columns of U are known-zero complex coefficient
vectors, the linear-first complex Schur complement is

    Gamma_cond=Gamma_A-Gamma_A conjugate(U)
       (U^T Gamma_A conjugate(U))^+
                         U^T Gamma_A.                 (7)

The inverse is on an exactly rank-selected positive subspace.
Integer lifts of projected polynomial classes have the same values
on candidates, since their difference is a Gaussian-rational combination of
already known zeros. Thus the projected small norm still proves an
integer-valued relation. Formula (7) need not be implemented if the
existing exact real quotient routine is used.

For a positive complex quotient Gram of rank r, real 3/4-LLL has
the sufficient first-vector bound

    kappa_first <= 2^(r-1/2) det(Gamma_A)^(1/r).

Indeed the real rank is 2r and the real determinant is
det(Gamma_A)^2. Individual returned vectors can satisfy (6) even when
this determinant sufficient condition fails. No bound guaranteeing
enough successful rounds on all inputs is proved here.

## Linear rigidity and exact codimension-one readout

For u in E,

    A_(u*v)(Z)=Norm_(E/Q(i))(u) A_v(Z).                 (8)

Consequently, on a nonempty candidate set in one E-line, the true
linear relation space among A_0,...,A_m has codimension exactly one
over Q(i). This is the relative-norm form of the
[isolated-line rigidity theorem](NORM_MATRIX_RIGIDITY_AND_LINE_READOUT.md).
The annihilator is the complex ray through the rational coefficient
vector of A_v, before taking its rank-one Hermitian outer product.

Let R be the relations actually acquired by (6), quotient closure,
or another sound operation. If its Gaussian rank is m, ordinary
linear algebra gives a nonzero vector b in its one-dimensional
annihilator. Form p(Z)=sum_j b_j Z^j. Every actual candidate has
A_v proportional to p. Thus:

* A nonzero constant p gives the infinity line v2=0.
* A degree-m p gives at most m E-roots alpha and the lines v1=alpha*v2.
* Any other degree, or no compatible E-root, excludes all candidates.

The optional exact norm-pattern check p proportional to
Norm_(E/Q(i))(alpha-Z) rejects additional spurious rays. All field
factorization, HNF intersection, metric transport and child-height
refresh are as priced in the norm-matrix readout. No algebraic
projective search or square-root extraction is needed in this
codimension-one branch.

If the acquired relation rank is m+1, every coefficient of A_v
vanishes. The norm polynomial is zero only when v1=v2=0. Thus this
case directly excludes the requested nonzero candidates. As before,
isolation proves the true minimum line exists, but does not prove
that the current acquired row space has reached either rank.

## Gcd rigidity: readout without a small annihilator dimension

Let W be the acquired annihilator, viewed as a Q(i)-linear subspace
of polynomials of degree at most m. Every candidate's A_v belongs
to W. If v2!=0 and alpha=v1/v2 has monic minimal polynomial h_alpha
over Q(i), of degree d, then

    A_v(Z)=c*h_alpha(Z)^(m/d),   c in Q(i), c!=0.        (9)

This follows because E/Q(i) is Galois: each distinct conjugate of
alpha occurs exactly m/d times in the norm. Thus a physical
nonconstant norm polynomial is a pure power of ONE irreducible
polynomial, not an arbitrary degree-m polynomial splitting in E.

Compute a Gaussian-rational basis of W and its monic polynomial gcd
g. The following complete decision rules for this branch use only
polynomial-time gcd, number-field factorization and linear algebra:

1. If W=0, all norm coefficients vanish, so there is no nonzero
   candidate.
2. If the largest degree in W is less than m, finite slopes are
   impossible. If 1 belongs to W, return only the infinity line
   v2=0; otherwise exclude every nonzero candidate. Membership of
   1 is a linear-algebra test, even when W contains other lower-degree
   polynomials.
3. Otherwise, if g=1, decline this gcd readout. Do not report
   emptiness. Infinity can coexist with unresolved finite slopes.
4. If g is nonconstant and has two distinct irreducible factors,
   exclude every candidate by (9). Infinity is also impossible,
   since W cannot contain a nonzero constant.
5. In the remaining case g=h^e with h irreducible. If h has no root
   in E, exclude every candidate. Otherwise d=deg(h) divides m and
   h splits completely in E. Form p*=h^(m/d) and test p* in W.
   If membership fails, exclude every candidate. If it succeeds,
   return the at most d conjugate lines v1=alpha*v2, for the E-roots
   alpha of h.

All normalizations are immaterial to W, since it is a vector space.
In rule 5 the gcd exponent must satisfy e<=m/d; this is automatic
from the degree bound when h has an E-root, and can also be tested
explicitly. The membership test is stronger than divisibility alone:
it checks the unique possible physical polynomial ray. A returned
line still requires exact intersection with the original lattice and
the energy test; membership in W does not produce a short vector.

This acquisition is independent of dim W and uses no energy scan.
For example, W=h*Q(i)[Z]_(<=m-d) can be large, yet its nonconstant
gcd already identifies the one possible Galois orbit. Equivalently,
a common root alpha of W means that the evaluation vector
(1,alpha,...,alpha^m) lies in the acquired relation row space after
scalar extension. The gcd acquires this whole common-root condition
without guessing an evaluation center.

The branch is complementary to the
[finite rank-one norm-matrix readout](NORM_MATRIX_RIGIDITY_AND_LINE_READOUT.md).
Two disjoint physical ratio orbits can have relatively prime norm
polynomials, so their linear span has gcd one; quadratic matrix
relations can still leave exactly their two normalized rays. The
gcd branch correctly declines there, whereas the finite matrix
readout recovers both. It also declines on span{1,Z^m}, whose
infinite physical family is displayed below.

## Two remaining directions can already contain infinitely many lines

For m>=2, choose zeta with zeta^m=i, so
E=Q(i)(zeta). The two-dimensional coefficient space

    W=span_(Q(i)){1,Z^m}

contains the physical norm polynomial rays

    Norm_(E/Q(i))(t*zeta-Z)=(-1)^m (Z^m-i*t^m),
                                      t in Q(i).       (10)

Positive integer t already gives infinitely many distinct rays and
distinct E-lines v1=t*zeta*v2. These are integral words of the free
module O_E^2. Thus a remaining complex annihilator of dimension two
does not, by itself, have finite physical line readout. It cannot be
treated as the finite real rank-one locus from the norm-matrix note.
An energy bound can restrict t, but its uniform efficient acquisition
has not been supplied by the two-dimensional coefficient space alone.
This free-input example is not an exact-SVP hardness statement.

More general acquired quadratic relations among the relative-norm
coefficients may still reduce this projective set to finitely many
rays. The norm-matrix readout retains those relations and can be used
alongside the smaller linear coefficient lattice. There is no claim
that one representation subsumes every useful relation of the other.

## Written products and same-variable tensor powers

The operation extends to a written portfolio of local holomorphic
polynomials f_i(z) of degree s, with global columns

    C_i(x)=Norm_(E/Q(i)) f_i(z).

Their physical degree is sm. Define the local Hermitian pairing

    B_ij=1/s! f_i(H^(-T) partial_w) conjugate(f_j)(w)|_0.

Its relative norm gives the exact product-reference Gram

    Gamma_ij=Norm_(E/Q(i))(B_ij),
    |sum_i c_i C_i(x)|^2
             <=(c^T Gamma conjugate(c)) q(x)^(sm).     (11)

The proof tensors the local holomorphic degree-s reference h_sigma^s
and then uses AM--GM, exactly as in (3). Coefficient acquisition uses
(s+1)^O(R) local field operations in E-rank R, and polynomial further
factors in the written portfolio, field degree and numerical s.
Integer-valued columns need their own determinant/product or
denominator-clearing proof, as in (1).

For the single-parameter family A_v(Z)^s, the sm+1 coefficient
polynomials are Gaussian-integer-valued. They are independent: the
specializations A_v(Z)=(a+b*Z)^m already make their degree-sm powers
span the full coefficient space. They can be acquired and contracted
from sm+1 grid evaluations with the product kernel (11). On one
E-line their evaluations still lie on one complex coefficient ray,
so full relation capture again has codimension one. The actual ray
now has polynomial p_v(Z)^s; extracting roots yields the same E-lines.

The gcd readout extends to this one-parameter power family: replace
the degree bound m by sm, while physical nonconstant rays have the
specific form h_alpha^(sm/d), d=deg(h_alpha) dividing m. A sole
irreducible gcd factor h must have an E-root, and the exact target
membership test is now h^(sm/d) in W. The returned orbit still has
at most d<=m lines, not sm distinct lines. This statement is for
A_v(Z)^s; arbitrary products with different parameter variables do
not automatically have the same one-irreducible form.

Reacquiring (11) after multiplication accounts for same-variable
polynomial identities; its result is not identified with a power of
the inherited coefficient norm. This leaves room for a genuine gain from
certificate tensoring. Nevertheless, (11) alone does not prove the
needed relation rank: local degree, integer-image covolume and
successive small relations must all be charged. Thresholds below the
minimum still require acquired exclusion or complete rejection of
the generated children.

## The precise remaining acquisition implication

Gcd readout needs no small bound on dim W. It replaces that condition
by an explicitly testable nonconstant common divisor, with the
degree-drop and full-coefficient exclusion branches stated above.
It does not remove all necessary rank growth: if an irreducible
common divisor has degree d, then

    W subset h*Q(i)[Z]_(<=m-d),
    codim(W)>=d.

For a true ratio generating E over Q(i), d=m. The degree-m gcd branch
then still requires the acquired relation rank to reach m. In the
degree-sm power bank, the same common factor only requires codimension
at least d, rather than full capture of its sm+1 coefficient ray.
This is a genuine difference between common-divisor readout and
codimension-one readout, not a proof that those d relations are small
in the acquired metric.

A sufficient global theorem would provide an input-only, bounded-cost
schedule of charts, these polynomial banks, and exact arithmetic
certificates which, at every needed threshold, acquires relations
whose annihilator passes one of the exclusion, infinity, nonconstant
gcd, or independently priced finite-matrix-locus tests. The schedule
must have a uniform quasipolynomial total degree, portfolio, bit-height
and child-branch cost. Isolation ensures the exact true-minimum space
has such a common factor; it does not prove that the acquired space
does. Below-minimum thresholds still need exclusion or complete child
rejection. This is the remaining implication, rather than a request
to identify an unspecified useful certificate.

Algebraic closure of existing linear coefficient relations alone
does not supply that implication. Their generated ideal vanishes on
the entire acquired coefficient subspace W; multiplication and taking
its real radical cannot discard the physical family (10) when W is
span{1,Z^m}. New arithmetic/energy information or an improved acquired
metric is needed. This does not rule out compact tensor proofs which
acquire new relations rather than merely multiply the existing ones.

One exact fixed-bank diagnostic is also available. If a verified
integral image-lattice basis has Gram--Schmidt squared lengths d_i,
every nonzero integer combination has squared norm at least min_i d_i:
use its last nonzero coefficient in the triangular Gram--Schmidt
expansion. Thus min_i d_i*Bcap^K>=1 proves that NO polynomial in that
particular image lattice passes its strict norm test. This conclusion
is stronger than an LLL-vector decline and prevents that strict test
from starting quotient closure. It does not apply automatically to
another chart, a different integer image lattice, new polynomial
powers, or an improved reference Gram.

No new experiment or change to a frozen acquisition panel is claimed.
The root independently reviewed the holomorphic kernel, coefficient
integrality, realification and Schur signs, LLL bound, and readout.
The proof auditor independently checked those items, the paired
primitive real quotient rounds, and the gcd rigidity/readout rules.
