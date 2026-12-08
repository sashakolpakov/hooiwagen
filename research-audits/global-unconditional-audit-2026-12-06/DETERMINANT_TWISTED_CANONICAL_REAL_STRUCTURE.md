# A determinant-twisted real structure on the canonical quartic piece

The antiunitary needed by the canonical quartic arguments does not
require a free source module or a principal determinant line. A
projective unimodular binary lattice has an integral antiisometry
into its determinant-line twist. Twisting by that unitary line
preserves the ordinary canonical filtration. After a rational
trivialization, the fourth tensor action becomes an antiunitary
involution of the canonical rational space.

The normalized involution need not preserve the integral tensor
lattice. No such claim is needed: polynomial integrality is kept
on the original canonical module, while the involution supplies
its real form and the intrinsic symmetry of its apolar support.
This removes freeness from the rank-at-most-two canonical
vanishing, quadratic-order transfer and endpoint-discriminant
consequences. It does not give a small-rank first piece on every
input or a quasipolynomial optimizer over the resulting CM order.

Author, root, proof auditor and results auditor completed full
saved-text review and returned PASS. The derivation was also
independently checked before writing.
Only this new analytic note is edited here; no mathematical program,
source call, experiment, build or replay was executed.

## 1. The intrinsic determinant-valued antiisometry

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K and F=K^+.
Let L be an integral projective R-module of rank two with positive
Hermitian form H, linear in its first argument, and ordinary metric

    q(x)=av_K H(x,x),       det G_L=1.

The normalized trace pairing on R is selfdual. Consequently
ordinary selfduality implies Hermitian R-selfduality: testing every
scalar multiple of a word recovers membership of its Hermitian
pairing in R. Put

    D=det_R L,       nd(D)=1.                              (1)

This is a metrized projective line, not a chosen principal ideal.
The determinant Hermitian pairing gives an integral isometric
identification bar(D)=D^(-1). In particular D and all its tensor
powers are unitary Hermitian lines. Here nd denotes ordinary
covolume to the reciprocal of ordinary rank.

The wedge pairing is an R-linear isomorphism

    j:L -> L^* tensor_R D,
    j(x)(y)=x wedge y.

Hermitian selfduality identifies L^* with bar(L). Conjugating the
resulting map L -> bar(L) tensor_R D gives a conjugate-linear
integral isomorphism

    T:L -> L tensor_R bar(D).                            (2)

Its metric is the tensor metric, and it is an antiisometry. This
is the determinant-valued version of the ordinary rank-two
quaternionic construction. It does not trivialize D, find a free
R-basis of L, or call a prescribed-generator algorithm on D.

For exact chart formulas choose a K-basis e_1,e_2 of V=L tensor K,
write omega=e_1 wedge e_2, and put

    d=H_D(omega,omega)=det H in F,       d>>0.

Use bar(omega) to trivialize bar(D), writing
T(x)=T_0(x) tensor bar(omega). Then T_0 is K-antilinear and

    T_0^2=-d^(-1) id,
    H(T_0x,T_0x)=d^(-1)H(x,x),
    H(x,T_0x)=0.                                       (3)

For example, in a Hermitian-orthogonal chart with diagonal
alpha,beta and d=alpha beta,

    T_0(x_1,x_2)=(-bar(x_2)/alpha,bar(x_1)/beta).

The general identities follow by change of chart. Equivalently,
if H(x,y)=x^t B bar(y) and J_0=[[0,-1],[1,0]], then
T_0(x)=bar(B)^(-1)J_0 bar(x). Thus all of (2)--(3) can be
formed by exact field and projective-module linear algebra.
The factor d^(-1) in (3) is canceled by the metric d on
bar(omega), which verifies the antiisometry in (2).

## 2. Why the ordinary canonical filtration survives the twist

Let M be any marked projective R-lattice, and let A be an
invertible Hermitian R-line with nd(A)=1. The canonical source
is the ORDINARY lattice filtration, so it is not enough merely
to assert a theorem about R-module slopes.

First, every ordinary canonical rational subspace of M is stable
under its scalar isometry zeta_(2n), by uniqueness of the canonical
filtration. It is therefore a K-subspace. The same is true for
M tensor_R A with its scalar marking. Thus the first minimizing
canonical space on either side is among the K-subspaces.

Fix a rational trivialization of A. For every K-subspace W,
local principality of A gives the exact saturated-lattice identity

    (M tensor_R A) intersect W = (M intersect W) tensor_R A.
                                                               (4)

This means the corresponding rational W after that trivialization.
Ideal multiplication is exact, so the identity is independent of
the chosen local generators. If W has K-rank j, the determinant
line of its lattice is multiplied by A^j. The ordinary norm/index
formula, together with the embeddingwise tensor metric, gives

    nd((M intersect W) tensor_R A)=nd(M intersect W) nd(A)
                                 =nd(M intersect W).     (5)

The largest minimizing first K-space is consequently identical
on both sides. Its actual first lattice is the twist of the
original one. Quotient covolumes between successive K-spaces
are also preserved, so induction gives the complete canonical
flag and slopes. No correspondence between arbitrary nonmarked
integer sublattices is asserted or required: their extremal
canonical spaces have already been proved scalar-stable.

This is an existing principle in
[binary determinant reweighting](../../BINARY_CHART_DETERMINANT_REWEIGHTING.md#exact-failure-of-the-geometric-exposure-gate-on-the-self-dual-family)
and the all-rank
[unitary-ideal covariance audit](../dyadic-single-row/COVARIANCE_MINIMUM_AND_IDEAL_TWISTS.md#exact-description-using-ideal-twists).
The argument above retains a general metrized line, rather than
requiring a norm-one ideal in a fixed coefficient metric.
Preservation of canonical slopes does not imply preservation of
shortest vectors under arbitrary ideal twists; those same priors
explicitly distinguish these statements.

## 3. A rational real structure on the quartic canonical piece

Put Gamma=Gamma_R^4 L, the invariant fourth tensor power with
its inherited metric. Since an invertible line is locally free,
invariant tensors commute with its tensor twist. Equation (2)
therefore gives an integral ordinary antiisometry

    Gamma^4(T): Gamma -> Gamma tensor_R bar(D)^4.        (6)

It conjugates the scalar marking, which does not affect canonical
uniqueness. Let S be the first canonical submodule of Gamma.
By (4)--(5) and (6), its image is exactly S tensor_R bar(D)^4.
In the rational chart of section 1, Gamma^4(T_0) hence preserves
S_K as a rational K-space.

Define the K-antilinear map

    U=d^2 Gamma^4(T_0).                                 (7)

Equation (3) gives

    U^2=id,       ||U t||=||t||,       U(S_K)=S_K.        (8)

Only the rational scalar d^2 is used; no square root of d is
chosen. At every complex embedding, the fixed vectors of U
give a real form of S_sigma with its Euclidean metric, and
there is a U-fixed orthonormal basis at that embedding.

In general U(Gamma) is NOT Gamma, and U(S) need not be S.
The integral isomorphism is (6), whose target includes the
determinant-line twist. Keeping that distinction avoids assuming
an integral determinant orientation on a nonprincipal line.

Let P be the middle catalecticant, the integral cubic law

    P:Gamma -> (det_R L)^6.

Use omega^6 to write its scalar coordinate. The coefficient
matrix of T_0 has determinant d^(-1), and P has relative
GL_2 weight six. Consequently

    P(Gamma^4(T_0)t)=d^(-6) bar(P(t)),
    P(Ut)=bar(P(t)).                                    (9)

Thus P restricted to the U-fixed real form has real values in
the corresponding determinant chart. The Hermitian norm on
that target line is still its original determinant metric;
one may choose unit coordinates at each embedding for the
analytic estimates. No integral coefficients are inferred from
such embeddingwise choices. They come from the original law
P on the original projective S.

## 4. Automatic vanishing and the orthogonal support

The companion
[rank-two automatic-vanishing theorem](QUARTIC_RANK_TWO_AUTOMATIC_VANISHING.md)
uses precisely (8)--(9): the real form identifies a quartic with
a traceless selfadjoint three-by-three operator; its real-plane
bound controls the restricted cubic discriminant. If that
discriminant vanishes but the cubic does not, its real repeated
factors and primitive quotient lines give the second contradiction.
All polynomial, discriminant and quotient integrality remains
on S. An integral automorphism U of S is not an assumption.

The rank-one argument in the
[endpoint different note](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md#4-both-ranks-of-a-quartic-canonical-piece)
is simpler and needs no real structure: its integral cubic is
a map of projective lines, with no polarization loss. Together
these arguments show

    rank_R S<=2  ==>  P|S_K=0                           (10)

for every projective unimodular binary source under consideration.
No tensor-semistability theorem is used in this fixed-degree
conclusion. It does not prove rank_R S<=2 on every source.

By the
[quartic common-support theorem](QUARTIC_CANONICAL_COMMON_ANNIHILATOR.md),
the support is either a pure-power line or a unique reduced pair.
It is intrinsic to S_K, so the projective action of T_0 preserves
it: multiplication by d^2 in (7) does not change tensor directions.
At a complex embedding T_0 has no fixed projective line, since
T_0v=lambda v would imply |lambda|^2=-d^(-1). Thus the
pure-power case is impossible. The pair is exchanged by T_0,
and (3) makes its two sites Hermitian-orthogonal.

The diagonal quadratic K-algebra E of this pair is therefore
stable under the Hermitian adjoint. It is quadratic etale; in
the nonsplit case its positive involution makes it a CM field.
The same exact construction as in
[quadratic-site minimum transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md)
acquires

    O=E intersect End_Z(L),
    I=phi^(-1)(L) subset E,
    H(phi(a),phi(b))=Tr_(E/K)(beta a b^dagger),
    q(phi(a))=av_E(2 beta a a^dagger).                   (11)

Here phi is a cyclic rational E-chart and beta is totally
positive. For a split algebra, choose a regular cyclic vector
by avoiding its two zero-divisor lines. These operations do
not require a free R-basis of L. Unimodularity makes the actual
order O adjoint-stable. The quadratic-order local calculation
in that note proves I invertible over O also in the projective
case. There is no enlargement to O_E I.

Equation (11) preserves the ENTIRE original lattice and metric,
in the same ordinary dimension 2n. An exact minimum there
decodes to an exact original minimum. It is unnecessary to
place an original minimum on one individual spectral site.
This is exact representation and decoding, not a new unary
optimization algorithm.

## 5. The rank-one normalization and the unchanged different bounds

For clarity, the equal-endpoint argument does not need U(S)=S.
Suppose S has rank one. On a rational generator t write
U(t)=lambda t. Then lambda bar(lambda)=1. Multiplying t by
1+lambda when lambda!=-1, or by i when lambda=-1, gives a
U-fixed rational generator. Its coefficient ideal is then
recomputed from the original S. That ideal is not assumed
conjugation-stable.

In the E-chart of (11), put rho=sigma dagger, where sigma is
the nontrivial K-linear involution of E/K. The original T_0
exchanges the spectral sites and therefore has the form

    T_0(z)=c rho(z),
    beta c c^dagger=sigma(beta)/d.                       (12)

The second equality is exactly the similarity factor d^(-1)
in (3). If the fixed endpoint tensor has coefficient x, (7)
becomes

    x=d^2 c^4 rho(x).

Taking its dagger product and using (12) cancels every d:

    beta^4 x x^dagger
      =sigma(beta)^4 rho(x x^dagger)
      =sigma(beta^4 x x^dagger).                        (13)

The last equality uses that x x^dagger is dagger-fixed. The
left side is already dagger-fixed and positive, so it lies
in F. In the split case both components of a nonzero fixed
tensor are nonzero. This is the regular coefficient needed
by the endpoint ideal calculation.

Write Different for the relative different of O/R and let
D_abs=N_(K/Q)disc(O/R). The notation D_abs distinguishes this
integer from the determinant line D used above. Selfduality
and the saturated endpoint calculation give

    beta I I^dagger=Different^(-1),
    J_k=I^k Different^(k-1),
    det G_(J_k)=D_abs^(k-1).                             (14)

Those formulas were already projective and nonfree. In rank
two S=J_4. In rank one, (13) gives the same fractional-ideal
inclusion and metric bound as before. Therefore, with no
freeness or extra vanishing premise when rank_R S<=2,

    rank_R S=2:  D_abs^15<=96^(2n),
    rank_R S=1:  D_abs^5<=3^n.                          (15)

All conductor, dyadic and ordinary-dimension factors in the
[endpoint theorem](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md)
are unchanged. Its exclusions also persist: the next dyadic
field and genuinely new rational quadratic composita cannot
be these canonical fields; O is maximal and E/K unramified
above three. In the nonsplit case the field must ramify at
an odd rational prime other than three.

## Acquisition cost, antecedents and remaining scope

Starting from the original Gram and marking, acquire the
projective module, H, D, its conjugate line, and the wedge and
Hermitian maps by the existing exact module arithmetic.
The rational chart T_0, d and U use fixed-degree field
operations. Tensor degree four has R-rank five. Its canonical
source cost is already charged by the existing fixed-rank
canonical-decomposition interface. There is no new source
call on an enlarged tensor rank, no principal-ideal search
and no Lenstra--Silverberg determinant-orientation call.

Subsequent apolar linear algebra and quadratic factor tests,
centralizers, trace-pairing equations, original module
preimages and multiplier-order normal forms have polynomial
written-bit cost. All spaces have dimension polynomial in
n; the exponent of the original input length is fixed.
Only the separately priced canonical source contributes its
stated quantum quasipolynomial cost and explicit failure
semantics. Every acquired equality may be checked against
the original module and metric.

The determinant-valued wedge construction is standard. Its
free, oriented version was used in
[symmetry-shell measurements](../../SYMMETRY_SHELL_MEASUREMENTS.md#determinant-readings)
and the transfer note. Canonical invariance under unitary
ideal twisting was already proved in the references of
section 2. The addition here is their orientation-free
composition and the rational fourth-power normalization,
with its exact consequences for the new real-plane proof
and the actual quadratic order.

Neither the twist nor a small discriminant makes distinct
unitary ideal classes have equal minima. The codifferent
[profile menu](TRACE_PROFILE_CODIFFERENT_MENU.md) still has
only an exponential complete bound, and higher-rank first
canonical pieces are not handled by (10). No uniform
unconditional quasipolynomial exact-SVP theorem follows.

Author, root, proof auditor and results auditor completed full
saved-text review and returned PASS. No mathematical execution
or replay occurred.
