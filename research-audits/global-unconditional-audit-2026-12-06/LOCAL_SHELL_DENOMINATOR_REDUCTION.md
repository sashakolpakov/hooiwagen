# Exact local polynomial reduction on supplied Hermitian shells

Low-degree local shell arithmetic can be acquired without enumerating
the exponentially large residue field. For every integral marked binary
dyadic cyclotomic input, including nonfree modules, and every supplied
nonzero profile h, this note gives an exact local emptiness test and a
direct test for polynomial integrality on the entire 3-adic shell Q=h.
Reduction modulo the shell equation produces an integral representative
whenever one exists in the stated degree range; failure supplies a local
counterwitness. The proof first treats unimodular profile six, then removes
both restrictions in the final two sections.

For the holomorphic invariant-power bank, the same calculation shows
that powers of every nonempty local shell span the full module at both
primes above three. Thus this particular low-degree local conditioning
supplies no additional index at three. It does not compute the span of the GLOBAL
minimum shell or exclude global relations and mixed-Galois features.

The final sections extend the operation to every integral marked
binary projective module, including nonfree and nonunimodular inputs.
They also allow any supplied nonzero profile h in F.
The earlier unimodular proof is retained as the simplest special case.

The complete note, including the general binary and supplied-profile
extensions, received full saved-text PASS from the root, proof auditor,
Socratic peer and as-of auditor.
This is analytic work only:
no mathematical program, source import, experiment or historical replay
was executed.

## The local input and acquired coordinate charts

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, F=K^+, and O=O_F.
The original input is a free integral unimodular R-module L of rank two,
with its positive Hermitian form H and original marking. Its ordinary
energy is average(H(x,x)). Put m=[F:Q]=n/2.

The order of 3 modulo 2n is n/2, and its cyclic subgroup does not
contain -1: reduction modulo eight already excludes -1. Therefore
three is inert in F, with residue field

    kappa=O/3O,          q=|kappa|=3^m,

whereas K has two conjugate primes over three. Write A=O_(3) for the
localization and Ahat for its completion. Then

    R tensor_O Ahat = Ahat direct-product Ahat.

Use an acquired A-basis of L tensor_O A, of rank four, and write its
Hermitian norm as the quadratic polynomial Q(X_1,...,X_4) over A.
The polynomial Q is integral and has nondegenerate polar form at three.
Indeed two is a unit, the normalized trace different is supported at
two, and original unimodularity makes the local pairing perfect.
No global principal basis of L over O is required.

These coordinates have polynomial written acquisition cost. In the
original basis, reduce modulo three and select four independent vectors
over kappa using the action of zeta+zeta^{-1}; their original lifts
form an A-basis by Nakayama. Exact rational field linear algebra gives
the chart and Q. The field kappa can be represented using a degree-m
irreducible factor of X^n+1 over F_3. Fixed-characteristic polynomial
factorization is deterministic polynomial time here. If r is the image
of X, the two scalar eigenvalues are r and r^{-1}; the real field
generator maps to r+r^{-1}.

Modulo three the eigenspaces are two-dimensional and isotropic, with
a perfect pairing between them. An invertible change of coordinates
over kappa therefore puts the reduction of Q into the explicit form

    Qbar=u_1 v_1+u_2 v_2.                              (1)

The change is obtained by linear algebra on these eigenspaces and their
pairing; it requires no search through kappa or square-root oracle.
This split chart is only a RESIDUE chart. The positive real quadratic
form need not split over F itself.

For the exact quotient calculation, diagonalize Q over A instead.
A nondegenerate symmetric matrix at the odd prime three has a unit
pivot after choosing some e_i or e_i+e_j. Orthogonal elimination with
unit pivots gives an A-unimodular coordinate change and

    Q=a_1 X_1^2+...+a_4 X_4^2,       a_i in A^*.       (2)

There are only four steps. Their rational coefficient heights are
polynomial in the original written input. Equations (1) and (2) are
different charts and are transported by their acquired residue change
of basis when evaluating the interpolation points.

The local shell in this note is

    S_6={x in Ahat^4: Q(x)=6}.                         (3)

Every reduction of a shell point is primitive: a point divisible by
three would have Q divisible by nine. Conversely every nonzero zero
of Qbar lifts to S_6. Its gradient is nonzero by nondegeneracy, so
one-coordinate Hensel lifting solves Q=6. In particular every point
of the chart u_1!=0 in (1) lifts. This asserts local points, not
original global lattice words.

## A polynomial-size interpolation certificate

Supply a numerical degree d>=0 satisfying

    2d<q-1.                                           (4)

Choose 2d+1 distinct nonzero elements for u_1 and d+1 elements each
for u_2 and v_2 in kappa. At each resulting triple set

    v_1=-u_2 v_2/u_1.                                 (5)

There are (2d+1)(d+1)^2 points. They can be acquired by writing the
required number of distinct field elements in the fixed field basis;
no enumeration proportional to q occurs.

If fbar has total degree at most d, substitution into (5) followed by
multiplication by u_1^d gives a polynomial with separate degrees at
most 2d in u_1 and d in each of u_2,v_2. Vanishing on the entire grid
therefore forces that polynomial to be identically zero. The kernel
of substitution after inverting u_1 is generated by Qbar. The rank-four
quadric in (1) is irreducible, and u_1 is not its factor, so saturation
does not enlarge that ideal. Hence

    fbar vanishes on the grid  iff  fbar belongs to (Qbar),
    deg(fbar/Qbar)<=d-2 when fbar!=0.                  (6)

Equivalently, grid evaluation has full rank on the truncated quotient
of dimension

    N_d=binomial(d+4,4)-binomial(d+2,4).                (7)

The second binomial is zero when d<2. A full-rank evaluation minor,
found by finite-field elimination, is an explicit certificate. The
number of grid points is O((d+1)^3); the monomial and relation matrices
have polynomial dimension in d. Every point is primitive and smooth,
so all these evaluation rows come from local shell points after lifting.

## Exact denominator reduction and a local counterwitness

Supply P in F[X_1,...,X_4], of total degree at most d, in the acquired
diagonal chart (2). The numerical degree and written coefficients are
part of the input. Divide by the monic shell relation

    X_1^2 = -sum_(i=2)^4 (a_i/a_1) X_i^2 + 6/a_1.     (8)

This gives a unique remainder R_P whose X_1-exponent is at most one.
The total degree does not increase. The remainder monomials form a
free A-basis of the degree-at-most-d part of

    A[X_1,...,X_4]/(Q-6),

of rank N_d in (7). In particular this quotient has no three-torsion.
The exact division also records P-R_P=(Q-6)S with deg(S)<=d-2.

The constructive local criterion is

    P(x) belongs to Ahat for EVERY x in S_6
      iff every coefficient of R_P belongs to A.      (9)

The forward direction is the substantive one. Suppose that a
coefficient of R_P has negative valuation, and put

    a=-min_coefficient v_3(coefficient)>0,
    g=3^a R_P.

Then g has integral coefficients and its reduction is a nonzero
normal form modulo Qbar. The interpolation certificate (6) finds a
grid point where gbar is nonzero. Lift that point smoothly to x in
S_6. Its g-value is a unit, and therefore

    v_3(P(x))=v_3(R_P(x))=-a.                         (10)

This disproves local integrality. Conversely integral coefficients
of R_P make its values integral at every integral shell point, and
P and R_P have the same shell values. This proves (9).

The test uses ONE exact normal-form calculation and exact coefficient
valuations. It does not iterate a denominator-stripping operation a
times. Valuations at three are computable by rational field arithmetic
in the integral power basis of F: three is inert and unramified, so
the valuation of an integral coefficient vector is the minimum of its
ordinary three-adic coefficient valuations, with the rational common
denominator then subtracted. No factorization of arbitrary rational
integers or prime ideals is needed.

An explicit finite counterwitness consists of the normal-form identity,
the exponent a, and a grid point with nonzero gbar-value and a unit
partial derivative of Qbar. These certify an exact local counterexample
by Hensel's lemma. If a truncated point is wanted, one-coordinate
lifting to precision a+1, with the other coordinates fixed at chosen
integral lifts, suffices when evaluating the NORMAL FORM R_P and using
the recorded identity to certify its exact shell value. Evaluation of
the original expression P at an approximate point needs allowance for
the quotient S in P-R_P=(Q-6)S. Set

    b=max(0,-min_coefficient v_3(coefficient of S)),

with b=0 when S=0. Precision a+b+1 is sufficient for that optional
evaluation as well. Both valuation exponents and the required
precision are polynomially bounded by the written coefficient and
coordinate-change heights.

Equivalently, choose N_d grid points giving a nonsingular evaluation
minor in (7), and smoothly lift them. Their evaluation matrix on the
normal-form basis has unit determinant over Ahat. Thus the local shell
evaluations span the full Ahat-dual of the acquired truncated quotient.
This is an exact finite certificate of the local coefficient lattice;
it does not require writing infinite three-adic expansions.

## Holomorphic shell powers have full local span

Let 1<=k<q. In the single-marked holomorphic invariant-power module

    Gamma_k=(L tensor_R ... tensor_R L)^(S_k),

consider the module generated by x^k for ALL x in the local shell S_6,
over R tensor_O Ahat. Then

    span_(R tensor Ahat){x^k: x in S_6}
       = Gamma_k tensor_O Ahat.                      (11)

Here a power is the actual tensor x tensor ... tensor x, and the
orbit-sum basis has monomial coefficients: no factorial denominators
are introduced. This distinction matters in residue characteristic
three.

To prove (11), work first modulo three in the split chart (1). Every
point (u,0) with u!=0 is a smooth zero of Qbar and lifts to Q=6. Its
power has first split component u^k and second component zero. The
vectors u^k, u in kappa^2, span the entire binary invariant-power
space: a linear functional annihilating all of them is a homogeneous
polynomial of degree k<q vanishing on kappa^2, hence is zero by
coordinatewise interpolation. The point (0,0) contributes only the
zero power and can be discarded. Using points (0,v) similarly gives
the second split component. Nakayama now proves (11).

For acquisition, a grid of k+1 distinct values in each of the two
coordinates, with the zero pair omitted if present, supplies the same
spanning certificate in O((k+1)^2) residue points. All remaining points
are smooth. Finite-field elimination and optional Hensel lifts provide
the certificate without enumerating the q^2 points of either plane.

Thus, in this degree range, imposing the COMPLETE LOCAL profile-six
shell cannot shrink this holomorphic value span at either prime above
three. Equation (11) is a statement about linear combinations of local
powers; it does not assert that every resulting vector is a power.

## Cost, scope and antecedents

All four-coordinate calculations have polynomial cost in n, the
NUMERICAL degree d (or k), and the written bit length beta of the
original input and supplied polynomial. The exponent on beta is an
absolute constant, independent of d, k and the denominator valuation.
There are O(d^4) input monomials and O(d^3) remainder coordinates;
ordinary polynomial division, four-variable substitution and residue
linear algebra have polynomial dimensions. Exact coordinate changes,
field inversion, coefficient normalization and optional Hensel precision
have polynomial written height. Fixed-characteristic factorization and
the O(d^3) grid use polynomial work in n and d, not work proportional
to 3^(n/2). The analogous power-span grid costs polynomial(n,k,beta).

The degree condition (4) is essential to this proof. For larger degree,
finite-field polynomial functions can vanish on all residue points
without belonging to the quadric ideal. No unrestricted-degree
integer-valued-polynomial assertion is made here. The construction
also does not apply without modification to arbitrary Q-valued
polynomials in the n-dimensional coefficient coordinates, to
mixed-Galois features, or to a bank whose coefficients are merely
specified by an unpriced circuit expansion.

The result is LOCAL at three. Global profile-six words need not be
dense in the local shell, and their power span can be a proper
K-subspace. In particular the explicit norm-six neighbor has only two
minimum K-lines although its complete local shell satisfies (11).
This note neither acquires those global lines nor excludes equations
that use other primes, original coefficient arithmetic, a smaller
globally justified locus, or other tensor features.
In particular the mixed-Galois constructions in
[global odd-norm value saturation](GLOBAL_ODD_NORM_VALUE_SATURATION.md)
and the [Frobenius binary frame](../../FROBENIUS_BINARY_FRAME.md) retain
their own scope. Their cross-embedding features are not polynomials
in the four F-coordinates at one fixed embedding considered here.

The positive operation is an exact local quotient and value-lattice
acquisition: it removes denominator searches, tests local integral
functions directly, and returns a certified local failure when the
test fails. A global tensor method may use that acquired arithmetic,
but still needs an independently justified restriction retaining an
original global minimum.

The split prime and profile-six setting are inherited from the
[norm-six neighbor construction](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md).
Conditioning known zero equations before acquiring polynomial lattices
is already developed in
[zero-lock polynomial acquisition](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md).
The holomorphic module and its original marking are those of the
[balanced tensor readout](BALANCED_TENSOR_WEAK_WORD_READOUT.md), and
the distinction between coefficient and actual-value modules is
explicit in
[divided-power and q-ordering acquisition](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md).
The separation between complete local/image arithmetic and global
integral fibers is also central to
[exact projected-image certificates](EXACT_PROJECTED_IMAGE_CERTIFICATES.md).
The new composition here is the fixed four-variable split-shell grid,
its unit evaluation minor, and the resulting direct monic normal-form
test, with the local holomorphic full-span consequence.

## General integral binary modules, with an empty-shell test

The unimodularity and global freeness assumptions can be removed.
Let L now be ANY integral marked projective R-module of rank two,
with its positive Hermitian metric. Keep n>=4 dyadic and the same
localization A=O_(3). The original marked module has an acquired
rank-four A-basis by the same reduction, linear algebra and Nakayama
construction. Its norm polynomial Q is integral over A, though its
polar form need not be perfect modulo three.

Set e equal to the minimum three-adic valuation of the coefficients
of Q in this basis. It is nonnegative. If

    e>=2,                                                   (12)

then Q(x)=6 has no integral local solution, since every Q-value is
divisible by nine. This is an exact local rejection of profile six.
In this empty case integrality of functions on the shell is vacuous,
and its power span is zero; no full-span conclusion is claimed.

Otherwise e is zero or one. Put

    Q'=Q/3^e,             c=6/3^e.                          (13)

The reduction of Q' is nonzero and retains the original scalar
isometry. The two eigenspaces r and r^{-1} still have dimension two.
Because r^2!=1, each is isotropic for Q'bar. Its cross-pairing matrix
has rank one or two. Row and column reduction therefore acquires

    Q'bar=u_1 v_1+epsilon u_2 v_2,   epsilon in {0,1}.        (14)

This uses finite-field linear algebra, not a nondegeneracy promise.

If epsilon=1 or cbar!=0, use the grid from (5), replacing its last
coordinate by

    v_1=(cbar-epsilon u_2 v_2)/u_1.                         (15)

The same separate-degree bounds (2d,d,d) hold after multiplication
by u_1^d. The polynomial u_1v_1+epsilon u_2v_2-cbar is irreducible
in these cases and is not divisible by u_1. Thus grid vanishing is
equivalent to divisibility by Q'bar-cbar, exactly as in (6).

The remaining case is epsilon=0 and cbar=0, with reduced equation
u_1v_1=0. Use TWO grids. In the first set v_1=0, let u_1 range over
2d+1 nonzero values, and let u_2,v_2 range over d+1 values each.
In the second interchange u_1 and v_1. Grid vanishing implies
vanishing identically on both coordinate hyperplanes, so

    fbar in (u_1) intersect (v_1) = (u_1v_1).                (16)

The converse is immediate. Every grid point is smooth: its surviving
u_1 or v_1 is nonzero. The grids in (15) are smooth for the same
reason, namely partial_(v_1) Q'bar=u_1. All these points Hensel-lift
to Q'=c, equivalently Q=6. Each case therefore has a nonempty local
shell and an O((d+1)^3) interpolation certificate, under (4).

For the exact normal form only ONE unit quadratic pivot is needed.
Since Q'bar is nonzero, some e_i or e_i+e_j has unit Q'-value.
Eliminating the cross terms with that vector gives an A-unimodular
change and

    Q'=a_1 X_1^2+Q_rest(X_2,X_3,X_4),      a_1 in A^*.

The ternary remainder is integral and may be degenerate. Divide by
the monic relation X_1^2=(c-Q_rest)/a_1. Its normal forms again have
X_1-exponent at most one and dimension N_d. The relevant interpolation
grid, including (16) when necessary, proves the same unit-minor and
coefficient-integrality criterion:

    P is Ahat-valued on every local Q=6 point
      iff the coefficients of rem_(Q'-c) P belong to A.     (17)

The negative-valuation counterwitness and precision accounting are
unchanged, using the identity P-R_P=(Q'-c)S. No iteration through a
denominator exponent or enumeration of the residue field is required.

The holomorphic full-span result (11) also persists whenever e<=1.
For any t in kappa, equation (14) has the smooth shell point

    u=(1,t),        v=(cbar,0).

Its first component power is (1,t)^k. The split idempotents of
R tensor_O Ahat separate the two components of its tensor. The
k+1 distinct t-values available when k<q give a Vandermonde spanning
set for the first binary invariant-power component. Interchanging
u and v gives the second one, again with a smooth point for every t.
Hensel lifting and Nakayama prove full local span. When cbar!=0,
neither component needs to vanish at the chosen shell point; it is
the MODULE action of the split idempotents that separates them.
This is still a linear-span assertion, not a claim that those
idempotent projections are themselves shell points.

All acquisition bounds remain polynomial in n, the numerical degree,
and the written input bits with an absolute bit exponent. Nonfree
global ideal classes cause no new local chart search. Degeneracy
introduces at most the second grid in (16), and an empty shell is
recognized by (12). The initial four-coordinate/fixed-F scope and
the distinction between local shell points and original global words
remain essential.

## Any supplied nonzero profile

The same operator applies to a supplied nonzero h in F, with its
written coefficients charged. Retain the general integral projective
binary input and let

    t=v_3(h),        e=min_coefficient v_3(coefficient of Q).

If e>t, then the local shell Q=h is empty. This includes every t<0,
since Q is integral. Otherwise set

    Q'=Q/3^e,        c=h/3^e in A.                         (18)

The nonzero reduction of Q' again has the paired form (14). If the
reduced quadric Q'bar-cbar is irreducible, the chart (15) gives the
interpolation grid. If it is u_1v_1=0, the two grids in (16) apply.
Their points are smooth and Hensel-lift to Q'=c for every valuation
t-e>=0. Only these CHOSEN grid points need to be primitive and smooth;
when t-e>=2 other shell points can have zero reduction, and no claim
that every shell point reduces primitively is used.

One unit pivot and division by Q'-c therefore give exactly the same
criterion (17), now for the entire local shell Q=h, under 2d<q-1.
The normal-form coefficient lattice, unit evaluation minor and
negative-valuation counterwitness are acquired with the same methods.
The idempotent/Vandermonde argument also proves full local holomorphic
power span for k<q whenever the shell is not rejected by e>t.

The cost remains polynomial in n, the numerical degree and the
written input INCLUDING h, with an absolute exponent on the bit
length. The integers e and t and the powers of three used in (18)
have polynomial written cost; they introduce no uncharged precision
or valuation-depth loop. This is a local operator for a supplied
profile. It does not acquire a useful global profile or decide
whether that profile has an original global realization.

## Review

The root, proof auditor, Socratic peer and as-of auditor all completed
full saved-text review and returned PASS, including the normal-form
versus original-expression precision distinction, the mixed-Galois
scope, the general extension (12)--(17), and the supplied-profile
corollary (18). The latter reviews include the empty-shell branches,
reducible two-grid case and split-idempotent power-span argument.
Only this new analytic note was edited; no mathematical execution,
source import, fixture, numerical experiment or historical replay was
performed.
