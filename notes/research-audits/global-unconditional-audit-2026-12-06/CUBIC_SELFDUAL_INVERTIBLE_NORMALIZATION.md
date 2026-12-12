# Uniform selfdual and invertible normalization of the cubic tensor module

Every projective integral selfdual binary source in the canonical
rank-four quartic branch has an acquired integral selfdual weighted cubic
lattice whose underlying ideal is invertible over its actual adjoint-stable
Gorenstein order. One explicit dyadic scaling retains every original
square and the original-anchor bound. Its complete square supplier below
corrected energy eight also remains available. Uniform ordinary-six
square capture and unrestricted numerical-minimum optimization remain open.

**Review status:** author, root, proof auditor and results auditor completed
full saved repository-copy reviews through (11), including the strict
low-square corollary, all PASS. The mathematical source is frozen;
only this factual review record followed the completed final reviews.
No mathematical program, experiment, verifier, build or import was run.

## 1. Source and the actual multiplier order

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K, and pi=1-zeta_(2n).
Write p2=pi R, so v_pi(2)=n and N(p2)=2. Let L be the ORIGINAL integral
selfdual PROJECTIVE Hermitian binary source in the canonical rank-four
quartic branch. Put V=K L and S=Gamma_R^2 L, using invariant orbit sums
and the induced metric H_S. Write h_z=H_L(z,z), q_L=av(H_L), and let av
be normalized absolute trace on real Hermitian values.

The published [full cubic tensor module](CUBIC_TENSOR_MODULE_AND_DYADIC_ANCHOR_TRANSFER.md) acquires
the cubic etale algebra E, its adjoint-stable resolvent order O3, the
cyclic-vector isomorphism B_y:S_K->E, and M=O3 S. In particular

    S subset M subset (1/2)S,
    2O3 S subset S,    2H_S(M,M) subset R.                 (1)

Put I=B_y(M) and O=(I:I). This is the ACTUAL multiplier order, not an
assumed maximal order. Invertibility will be proved below.

Choose a rational determinant frame omega and write det_R L=D omega,
where D is an invertible fractional R-ideal. With
d_omega=H_det(omega,omega), selfduality gives d_omega D bar(D)=R.
The [determinant-twisted real structure](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md) supplies a K-antilinear map
kappa on V such that

    kappa L=bar(D)L,   kappa^2=-d_omega^(-1)Id,
    H_L(kappa x,kappa y)=d_omega^(-1)overline(H_L(x,y)).

Thus kappa is a SIMILITUDE in this rational chart, not necessarily a
unitary map. Put tau=Gamma^2(kappa). The determinant pairing B_omega
and the cubic action satisfy

    B_omega(v,u)=H_S(v,tau u),
    tau a tau^(-1)=a^dagger for a in E,
    tau M=bar(D)^2 M.                                     (2)

The first identity follows in a diagonal chart from the Hermitian weights
alpha^2,2alpha beta,beta^2 and the determinant-pairing matrix
[[0,0,1],[0,-2,0],[1,0,0]]. The second uses B_omega-selfadjointness of E.
The last follows from O3^dagger=O3. Multiplication by an invertible base
ideal preserves the multiplier order, so

    O^dagger=O,    O contains O3.                           (3)

Its discriminant divides disc_R(O3) by the square-index formula.

## 2. Canonical discriminant bounds the dyadic content

In a local integral basis of L and a local generator of its quartic
coefficient line, write F=sum_(i=0)^4 z_i X^(4-i)Y^i. Put

    a=min(v_pi(z1),v_pi(z3),n).

The local resolvent order has discriminant Delta(F), the ordinary binary
quartic discriminant. Its polynomial satisfies the coefficient-ideal
inclusion

    Delta(F) in (16, 4(z1,z3)^2, (z1,z3)^4).               (4)

Indeed its terms of odd-coefficient degree zero are
256 z0^3 z4^3-128 z0^2 z2^2 z4^2+16 z0 z2^4 z4;
every term of odd-coefficient degree two has coefficient divisible by
four, and all other terms have odd-coefficient degree at least four.
Consequently

    v_pi Delta(F)>=min(4n,2n+2a,4a)=4a.

Let D3=N_(K/Q)(disc_R O3). The [actual canonical-order bound](CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md) is

    D3^(1/n)<=32/96^(3/5)-1/27<4.

Since D3>=2^(v_pi Delta(F)), it follows that

    0<=a<n/2.                                             (5)

No integrality or principality of a global quartic generator is assumed:
the local coefficient line is generated integrally here, and its local
discriminant generates the actual order-discriminant ideal. The published
index formula also makes a intrinsic and computable; Section 4 gives
its direct recovery from the index of M.

## 3. Exact local dual and uniform selfdual scaling

At p2 interchange the two local basis vectors of L if needed so that
z1=pi^a b with b a unit. Write z3=pi^a d with d integral. Such an
interchange preserves the problem and exchanges z1,z3. Let e0,e1,e2 be
the invariant square basis. The published order-action calculation gives

    M=S+R_pi pi^(a-n)e1
         +R_pi pi^(2a-n)(-d e0-b e2).

Here equality is local at p2; units from 2/pi^n do not change these
modules. Because b is a unit and 2a<n, a basis of M is

    p=e0,
    q=pi^(a-n)e1,
    r=pi^(2a-n)(-d e0-b e2).

Normalize the D^2-valued pairing locally by its generator: if
e_1 wedge e_2=d0 omega, divide B_omega by d0^2. The resulting B has
matrix [[0,0,1],[0,-2,0],[1,0,0]] in the square basis. The only nonzero
entries of the Gram matrix of 2B in the displayed basis are

    2B(p,r)=-2b pi^(2a-n),
    2B(q,q)=-4 pi^(2a-2n),
    2B(r,r)=4bd pi^(4a-2n).

The first two have valuation 2a; the last has valuation at least 4a.
After division by pi^(2a), this Gram matrix is unimodular. Therefore
the D^2-valued bilinear dual of M is p2^(-2a)M at p2.

This bilinear dual is EXACTLY its Hermitian dual for 2H_S. Indeed (2)
gives H_S(v,tau M)=D^2 H_S(v,M); hence the D^2 factor cancels in

    N={v:2B_omega(v,M) subset D^2}=M^#_(2H_S).

At odd base primes M=S, and both local duals equal S, since two is a
unit and the displayed determinant pairing is perfect. Globally,

    N=p2^(-2a)M,
    Mhat=p2^(-a)M=Mhat^#_(2H_S),
    S subset Mhat subset (1/2)S.                          (6)

For Hermitian duality use bar(p2)=p2; no particular equality of scalar
generators pi and bar(pi) is required. The upper inclusion follows
directly by multiplying the local basis by pi^(-a): its coefficients
have valuations at least -n. Away p2 the module remains S. Thus the
ACTUAL metric Hhat=2H_S on Mhat is integral and selfdual. The inherited
H_S itself need not be integral.

## 4. Fixed-bit acquisition and invertibility

The published exact index becomes, by (5),

    d=log_2[M:S]=2n-3a,
    a=(2n-d)/3,    [Mhat:S]=2^(2n).                       (7)

So ordinary HNF/index arithmetic acquires the scale without factoring
any input ideal or choosing a local quartic chart. Multiplication by
the explicit principal fractional ideal p2^(-a) acquires Mhat. Its
multiplier order is the same O from (3).

The primary local classification is
[Drozd--Skuratovskii, Section 1 p. 2 and Section 3 p. 6](https://arxiv.org/pdf/1001.0230):
over a complete DVR, every full ideal of a cubic order in a separable
etale algebra is homothetic to an overorder B or its trace dual B^vee.
Taking multiplier orders shows that a proper ideal of fixed multiplier
O is homothetic to O or O^vee. The independent secondary check is
[Cho--Hong--Lee, Lemma 2.7 p. 8](https://arxiv.org/pdf/2607.07063), including
its semilocal case. Apply the classification after completion;
characteristic zero supplies separability.

By (6), Mhat is also selfdual for the D^2-valued pairing 2B_omega.
In its E-chart this is self-isomorphism to the trace dual, up to a
nonzero local scalar. If its proper local class is O it is invertible;
if its class is O^vee, duality identifies its dual with O, and the
self-isomorphism makes O^vee homothetic to O. Thus, at EVERY prime,
the ideal is invertible and the actual order is Gorenstein. We obtain

    Ihat=B_y(Mhat) is an invertible fractional O-ideal,
    O is adjoint-stable and Gorenstein.                   (8)

The original I=B_y(M) is homothetic to Ihat and is also invertible.
These are assertions over the ACTUAL multiplier order, not necessarily
over O3. Local homotheties are used only in the proof. No overorder or
local-class enumeration is needed. If desired, the exact equality
Ihat(O:Ihat)=O verifies the conclusion by multiplication and a colon.

For completeness, write the acquired metric as
H_S(v,u)=Tr_(E/K)(beta B_y(v)overline(B_y(u))) with beta totally positive,
and put alpha=2beta. Selfduality and ideal invertibility give the exact
trace-codifferent compatibility identity

    alpha Ihat bar(Ihat)=O^vee.                           (9)

Indeed the trace dual of an invertible ideal J is J^(-1)O^vee; apply
the Hermitian-dual formula to Ihat. This supplies a normalized
trace-compatible Hermitian ideal, but no norm-prescribed generator,
conic point or arbitrary weighted CM minimizer is thereby acquired.

## 5. Actual-order codifferents and the original-anchor map

In the acquired chart retain

    H_S(v,u)=Tr(beta B_y(v)overline(B_y(u))),
    B_omega(v,u)=Tr(delta B_y(v)B_y(u)),
    gamma(v)=2beta B_y(v)overline(B_y(v)),
    theta(v)=-2delta B_y(v)^2.

Here delta is regular; its rational determinant twist is retained.
The actual order O preserves Mhat and is B_omega-selfadjoint. For
a0 in O and v in Mhat, (6) gives

    Tr(a0 gamma(v))=2H_S(a0 v,v) in R,
    Tr(a0 theta(v))=-2B_omega(v,a0 v) in D^2.

Consequently the stronger ACTUAL-order constraints are

    gamma(Mhat) subset O^vee,
    theta(Mhat) subset D^2 O^vee.                         (10)

No determinant trivialization or removal of the D^2 twist is assumed.
The original null-conic and K-square scalar tests are unchanged.

Put i=zeta_(2n)^(n/2). If a NONZERO acquired v in Mhat is the K-square
z^2, then 2v belongs to S. Since (1-i)^2=-2i, local diagonal tensor
coordinates and integral closedness give (1-i)z in ORIGINAL L. With
qhat(v)=av(2H_S(v,v)), Jensen gives

    q_L((1-i)z)<=sqrt(2 qhat(v)).                         (11)

The square test is on B_y^(-1)(w), not a claim that w is a square in E.
Every original square is retained because S subset Mhat. At any fixed
ordinary cap, [Cohen's theorem](COHEN_SPARSE_POSITIVE_PROFILES.md) bounds 2av(h_z^2) by a constant depending
only on that cap; the normalization does not add an n-dependent metric
loss. A bounded or suitable polylogarithmic-energy square in Mhat
therefore supplies an original anchor. Complete ordinary-six output
via the [symmetry-shell prior](../../SYMMETRY_SHELL_MEASUREMENTS.md) still requires its known integral isometric
determinant-line embedding, automatic for free selfdual binary sources
but not supplied automatically in the general projective case.

### The complete strict low-square supplier also applies to Mhat

The [complete low-square supplier](CUBIC_LOW_SQUARE_COMPLETE_SUPPLIER.md) applies to Mhat
with the same strict corrected cap qhat<8. Its required hypotheses are
S subset Mhat subset (1/2)S, integrality of 2H_S, O3-stability, and
gamma(Mhat) subset O3^vee; the last follows from (10) because O contains
O3. The codifferent norm bound still excludes regular readings below
three. For a pure square, the same original word x=(1-i)z and trace-two
classification leave energies two or three; rescaling the latter by
the same R-unit excludes regularity as well.

Thus every nonzero K-square in Mhat with qhat<8 lies on a sextic-zero
K-line. The same at most six original line intersections and complete
rank-one energy-two lists acquire every such square in polynomial
written time, now testing membership in ACTUAL Mhat at the final filter.
The cubic-field case is empty. This does not capture all original words
of ordinary energy at most six: an original constant-profile-six square
still has qhat=72.

All field, trace, module, index, multiplier and colon operations have
fixed-polynomial written-bit cost after the already-priced canonical
source and cyclic calibration. The exponent a is less than n/2, so its
scalar has polynomial written height. This repair requires no integer
factorization, maximal-order computation, ideal-class oracle or local
allocation enumeration. The canonical source's quantum calls and all
their failures remain separately charged.

The new uniform conclusion is an acquired integral SELFDUAL weighted
cubic lattice whose underlying fractional ideal is invertible over its
actual adjoint-stable Gorenstein order. It contains every original
square and has the exact original-anchor readout (11), together with
the complete strict low-square supplier just stated. A uniformly useful
square whenever the original ordinary-six ball is nonempty, and an
unrestricted numerical-minimum algorithm, remain unacquired.

The linked tensor-module, resolvent-order and determinant-twisted
real-structure sources supply the actual input and prior arithmetic.
The local cubic classification is credited to the primary references,
not claimed new. The new composition is the uniform scalar normalization,
its actual-order invertibility and its retained original-word interface.

Final full saved repository-copy reviews through (11) and the low-square
corollary: author, root, proof auditor and results auditor all PASS.
