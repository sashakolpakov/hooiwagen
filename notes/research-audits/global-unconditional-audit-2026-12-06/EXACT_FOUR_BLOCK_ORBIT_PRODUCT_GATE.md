# Exact sharp gates for sparse block orbit products

A relative block of size h gives a product of h linear forms whose sharp
norm is an EXACT maximum of h scalars in the original real cyclotomic
field. The source may be nonfree and the original Hermitian metric may
vary across embeddings. Complete value-ideal acquisition and a proper
child cover are priced below. Selecting a passing covector, and keeping
successive recursive ranks small, remain separate unproved tasks.

The four-block case motivated this theorem; the proof works for every
dyadic h. It extends the existing
[mixed-product kernel](HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md) and
[small-block arithmetic](SMALL_GALOIS_BLOCK_VALUE_MODULES.md), using
the exact-sign mechanism of the
[intrinsic sharp gate](EXACT_INTRINSIC_UNARY_QUADRATIC_SHARP_PRODUCT.md).
No numerical experiment or historical verifier is used.

## Input and the orbit polynomial

Let E=Q(zeta_(2n)), n a power of two, and choose a dyadic h>=2 such that
F=Q(w), w=zeta^h, still contains Q(i). Put

    [E:F]=h,  m=[F^+:Q]=n/(2h),  R=rh.

The actual source L is an O_E-module of E-rank r, supplied in original
integer coordinates, with its actual integral isometry J=zeta. In a
rational E-chart the positive Hermitian form is linear first:

    h_E(x)=x^T H_E bar(x),
    q(x)=av_(E^+/Q) h_E(x).

No globally free ideal or module basis is assumed. Under restriction
to F, use h_F=(1/h)Tr_(E/F) h_E; then q=av_(F^+/Q) h_F.

Choose a nonzero E-covector beta. The associated F-covector and product
are

    ell(x)=Tr_(E/F)(beta x),
    ell_j=ell composed with J^j,  0<=j<h,
    f_beta(x)=product_(j=0)^(h-1) ell_j(x).          (1)

Every F-covector on E^r has this form, by the nondegenerate trace
pairing, so beta is acquired by an exact linear solve. The h covectors
are F-linearly independent: a relation gives
Tr(beta*(sum_j a_j zeta^j)*x)=0 for every x; surjectivity of the
nonzero E-linear beta and nondegeneracy of trace force all a_j=0.
Also

    f_beta(Jx)=w*f_beta(x).                        (2)

The h image ideals ell_j(L) coincide, since J^j L=L. For this entire
orbit, the COMPLETE product value ideal is exactly their product for
EVERY permitted dyadic h. Simultaneous local trace attainers prove this
stronger fact; it is not a rule for arbitrary products.

## Fourier orthogonality gives the exact sharp coefficient

Fix a complex embedding of F and its h extensions to E. Number them
so sigma_j(zeta)=zeta_0*xi^j, where xi is a primitive h-th root of
unity. This numbering of embeddings suffices; no assumption that xi
lies in F is needed. Write H_j,beta_j,x_j for the corresponding data.
Choose whitened coordinates X_j with h_E,j(x_j)=h*||X_j||^2, so
h_F(x)=sum_j ||X_j||^2. Fourier orthogonality and Hermitian
Cauchy--Schwarz give

    sum_(s=0)^(h-1) |ell(J^s x)|^2
      =h*sum_j |beta_j x_j|^2
      <=h^2*(max_j a_j)*h_F(x),
    a=beta H_E^(-T) bar(beta)^T in E^+,
    a_j=sigma_j(a)>0.                              (3)

Apply arithmetic--geometric mean to the h nonnegative row energies:

    |f_beta(x)|^2 <= (h*max_j a_j)^h*h_F(x)^h.      (4)

Equality holds. Set all embedding blocks except a maximizing one to
zero, and choose its vector in the Hermitian dual direction attaining
|beta_j x_j|^2=a_j h_E,j(x_j). The h Fourier outputs then all have
the same modulus. Thus (4) is the exact ambient sharp coefficient.
The attaining ambient point need not be an actual lattice word.

For r=1, H_E=c and a=beta*bar(beta)/c. For h=4 the coefficient is
256*(max_j a_j)^4, including its factor 256.

## Exact global norm gate in the original field

Partition the real embeddings of E into the m fibers over F^+.
For each fiber compare its h conjugates of a by exact signs at the
reference real embedding, and choose a maximum, with deterministic
ties. Let A_beta in E^+ be the PRODUCT of the chosen conjugates.
The choice pattern need not be Galois invariant: the product still
belongs to E^+. The product of sharp coefficients is

    U_beta=h^m*A_beta,
    C_beta=U_beta^h.                              (5)

Let J_beta=<f_beta(x):x in L>_(O_F) be the complete fractional value
ideal, acquired below. At cap B>0 define

    rho_beta=B^(h*m)*C_beta/Norm_(F/Q)(J_beta).     (6)

The exact ideal theorem below gives J_beta=A_ell^h for every permitted
h. The strict comparison is equivalently

    B^m*U_beta-Norm_(F/Q)(A_ell) < 0.             (6a)

Indeed rho_beta=(B^m*U_beta/Norm(A_ell))^h. This original-field
comparison needs no expansion of the degree-h product.

Local inequalities and AM--GM across the m real places give
|Norm_(F/Q(i))(f_beta(x))|^2 <= C_beta*q(x)^(h*m).
After dividing by a Gaussian generator of Norm_(F/Q(i))(J_beta),
the values are Gaussian integers. Thus rho_beta<1 certifies
f_beta(x)=0 for EVERY actual word of energy at most B.

Equation (6) is also the exact ambient sharp norm ratio: embedding
maximizers can be chosen independently with equal local energies.
Thus rho_beta>=1 excludes the strict whole-ball test for this fixed
ray, including every inherited or reacquired same-variable power.
It does not exclude other covectors, mixtures or conditioned domains.

The maximum product requires no compositum of independent radicals.
There are O(n) comparisons and O(n) products in E^+, of degree n/2.
Heights remain polynomial in n, written source/metric/covector height,
and numerical h. Exact zero is a coefficient test. For a nonzero
real algebraic element, clearing denominators and using its nonzero
integral norm gives 2^(-poly(n,height)) separation from zero. Certified
real-root isolation or Sturm--Tarski signs therefore decides (6),
including equality, in deterministic polynomial written-bit work,
without a favorable-margin promise. An external process timeout is
still an incomplete computation.

## Complete single-ray arithmetic without polynomial interpolation

Let A_ell=ell(L), the actual fractional O_F-image ideal. Acquire it
from ell evaluated on the original integer generators, integral-basis
multiplication, and exact Z-HNF. The coefficient ideal of the product
on L is exactly A_ell^h: all rotated forms have coefficient ideal
A_ell, and Gauss content is multiplicative over every local DVR.

For every dyadic h with F containing Q(i), the exact VALUE identity is

    J_beta=A_ell^h.                               (7)

Here is a simultaneous local attainer. The E-image beta(L) is a
fractional O_E-ideal. At the unique dyadic prime write

    beta(L)_dyadic=P_E^(qh+t),  0<=t<h,
    pi_F=1-w.

The relative different is (h), by the derivative of X^h-w, hence

    A_ell,dyadic=h*pi_F^q*(O_F)_dyadic.

In E put

    g0=1+w^(-1)*sum_(a=1)^(h-1) zeta^a
      =zeta*(w-1)/(w*(zeta-1)).

Its E-dyadic valuation is h-1. Direct coefficient extraction in the
relative power basis gives Tr_(E/F)(g0*zeta^j)=h for EVERY 0<=j<h.
Thus pi_F^q*g0 belongs to beta(L)_dyadic, including fractional q,
and simultaneously attains the minimum of all h trace coordinates.
A preimage under beta exists in the local source. Their product
therefore has exactly the valuation of A_ell^h.

For an odd prime, work over the completed local field of F, of
residue size q. Write conductor(E)=2^a and t=v_2(q-1). Since F
contains Q(i), t>=2. Each field component of E over this completion
is unramified of degree

    f=ord_(2^a)(q)=2^max(a-t,0),

and f divides h. The root zeta^f in that component belongs to the
base completion: it is the Teichmueller lift of a root of unity of
order dividing q-1. Thus the component has integral basis
1,zeta,...,zeta^(f-1), with minimal polynomial X^f-zeta^f and unit
different. Its trace pairing is unimodular.

Let k be the smallest valuation of beta(L) among these components.
Its trace-image ideal A_ell is the base ideal (pi^k), since unramified
trace is surjective. In a component attaining k, unimodularity supplies
g in pi^k times its integer ring such that

    Tr(g*zeta^r)=pi^k,  0<=r<f.

Set every other component to zero. For any 0<=j<h write j=r+sf.
Then Tr(g*zeta^j)=(zeta^f)^s*pi^k, again a minimum-valuation value.
This simultaneously attains all h trace-image minima. It also works
for fractional k. Approximating this completed source word by global
source words preserves these finitely many valuations. Source CRT
therefore identifies the computed local value ideals with J_beta's
localizations. Together with the dyadic attainer this proves (7)
without any residue-size restriction.

Consequently one ray requires only an image ideal and its h-th power;
no divided-power module, simplex, determinant factorization or unknown
precision loop is required. The Gaussian norm of (7) is its exact
norm-ray divisor, again by source CRT. Exact ideal/HNF acquisition and
the gate have polynomial cost in n,r,h, the source/covector written
height and output size. The factored product (1) need not be expanded.
Thus the single-ray operation permits every dyadic h<=n/2 for which
F contains Q(i), not merely h=O(log n). The odd-completion argument is
a structural proof; the algorithm computes A_ell globally and does
not enumerate or factor odd primes.

## A written joint bank still has a compact arithmetic supplier

Equality (7) does not acquire the value module of mixtures of different
orbit products. For that task use the existing
[divided-power/q-ordering supplier](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md)
with source rank R=rh and degree D=h. Propagate Gamma^d(L), 0<=d<=h,
from original generators, compressing by HNF after each simultaneous
old-module update. Its total feature dimension is

    H=binomial((r+1)h,h).

Pair with the bank to acquire its coefficient module C. Select R
ORIGINAL words giving a dyadic local basis by DVR elimination. For
unary L=I, an original word v of least E-dyadic valuation gives the
local basis v,Jv,...,J^(h-1)v. Evaluate the bank on the H actual
binary pi_F-digit q-ordering simplex words, and call their module S.
Let M be the conductor of F. For h<=M the complete joint value module is

    V=S+pi_F^(h-1)*C.                             (8)

This follows from w_2(h)=h-1 and Q>h at every odd residue. Apply each
coefficient direction to V BEFORE taking a dual or ideal norm. This
prices mixtures BEFORE the outer norm, not Gaussian mixtures of
separate outer norms. It does not say that those mixtures retain the
max formula or the linear-factor child cover.

For fixed r and h=O(log n), H<=exp(O_r(h)) is polynomial in n. Original
coefficient-height dependence remains polynomial. Numerical h, field
degrees, bank size, feature dimensions and output bits are charged.
For h>M the general q-ordering theorem treats additional small odd
primes; the one-prime formula (8) is then not asserted.

## Proper children and what the gate does not select

If (6) passes, every through-cap word lies in one of the h written
hyperplanes ker ell_j. Their F-rank is R-1. Acquire their intersections
with L by exact integer kernel saturation in ORIGINAL coordinates.
Equation ell_j(Jx)=ell_(j+1)(x), including the terminal unit w, shows
that J permutes these h actual saturated children transitively and
isometrically. Verify the integral child maps in their saturated bases.
One representative child suffices to determine the through-cap minimum
or exclusion for the whole cover. Its integer rank is

    (rh-1)*[F:Q]=rn-n/h.

No root factorization is needed: (1) already supplies all linear
factors. The child generally retains only the F-module action; it is
not automatically E-stable or unary. Iterating h-block restrictions
can therefore increase the new module rank. No quasipolynomial
recursion invariant is claimed from this rank decrease alone.

The real parameter count of the covector is rn, even though (1) has
only h distinct factors. This theorem supplies a complete arithmetic
and exact geometric processor for each acquired beta, and complete
arithmetic for a written joint bank. It does not find a passing beta
on every input. Small feature count, a finite bank, or exact signs do
not supply that missing selection theorem.

## Fock kernels, powers and the canonical positive control

For a local F-chart with linear-first metric H_F, put

    eta_ij=ell_i H_F^(-T) bar(ell_j)^T.

The local Fock squared norm of (1) is permanent(eta)/h!. The existing
mixed-product contraction prices this OPTIONAL kernel, for example by
O(h*2^h) field operations; this cost is not needed for the polynomial
exact sharp gate at larger h. Same-variable powers
have exact value ideal J_beta^s, since minimum valuations multiply.
Their homogeneous coefficient dimension is binomial(R+hs-1,hs).
For fixed r,h this grows polynomially in numerical s; their sharp
ratio is rho_beta^s. The exact gate (6) needs no power expansion or
unknown convergence margin. Exact Fock reacquisition remains a valid
alternative certificate.

In particular take r=1,h=4, L=O_E and the canonical c=1 metric.
The relative basis 1,zeta,zeta^2,zeta^3 is orthonormal for h_F.
For ell=X_0=Tr(z)/4, beta=1/4 and

    f_beta=w^3*X_0 X_1 X_2 X_3,
    J_beta=O_F,
    C_beta=(1/4)^(4m),
    rho_beta=(B/4)^(4m).                         (9)

The value ideal is the unit ideal because the coordinate tuple of
four ones gives a unit. At cap B=2 even the UNPOWERED Fock test
passes: the four covectors are orthogonal unit covectors, the local
Fock norm is 1/24, and its global score is (2/3)^m<1. This is an
explicit gain over the pure-trace families' determinant cutoffs.
The canonical free subclass already has a simple minimum algorithm;
(9) is not a claim of new hard-family coverage.

For this four-variable quartic, degree-4s coefficient storage is
binomial(4s+3,3)=O(s^3). Straightforward multiplication by the fixed
quartic through s=S costs O(S^4) field operations; storage must not
be mistaken for that total work. The general sphere/Fock overhead
is binomial(4s+3,3), and all numerical powers/output sizes are charged.

## A scoped unary determinant preflight

For r=1 only, let Delta=det(G)^(1/n),
N_c=Norm_(E^+/Q)c, N_I=Norm_(E/Q)I. Then
Delta^(n/2)=N_c*N_I and A_ell=Tr_(E/F)(beta I).
The relative different is (h), since zeta has monic equation X^h-w
with unit zeta and derivative h*zeta^(h-1). At the unique dyadic
prime, with exponents allowed to be negative,

    Tr(P_E^a)=P_F^(v_(pi)(h)+floor(a/h)).

At odd places, the trace-ideal exponent is at most the weighted
average of the E-prime exponents. Thus

    Norm_(F/Q)(A_ell)<=h^(n/h)*Norm_(E/Q)(beta I)^(1/h).

The exact identity (7) gives
Norm(J_beta)<=h^n*Norm_(E/Q)(beta I).
The maximum in each embedding fiber is at least its geometric mean,
so (5) gives C_beta>=h^(n/2)*Norm_(E/Q)(beta)/N_c. Consequently

    rho_beta >= [B/(h*Delta)]^(n/2).              (10)

This is a uniform refusal preflight for this SINGLE orbit-product
family, with complete normalization, when the right side is at least
one. It does not cover mixtures of different orbit products. Nor does
it establish a converse: B below that threshold does not guarantee
that some beta passes. Thus the affordable h=O(log n) feature count
does not itself imply global coverage on arbitrary unary inputs.

The peer, parent and independent auditor independently derived the
sharp formula and arithmetic/readout composition. See the
[independent derivation](ORBIT_PRODUCT_SHARP_GATE_INDEPENDENT_AUDIT.md).
The parent and independent auditor completed full-text reviews of this
final all-h revision, including the completed odd algebra, simultaneous
attainers, exact signs, polynomial single-ray cost, separate joint-bank
restriction, readout and (10). No candidate, kernel, producer, historical
checker or frozen artifact was evaluated or changed.
