# Independent review of complete local modules at prime-power precision

The two complete branches in
[UNRAMIFIED_NORM_COEFFICIENT_MODULES](UNRAMIFIED_NORM_COEFFICIENT_MODULES.md)
check mathematically, with the stated parameter costs. This review uses
no numerical run or frozen-artifact changes. It does not remove the
large-local-degree, small-characteristic gap or prove global SVP capture.

For an unramified B/A, the integral embedding matrix has unit
discriminant. Its inverse is integral at every requested precision.
Consequently both directions of the linear coordinate substitution
express polynomial coefficient rows as integral combinations of the
other rows. No division by a factorial is needed for this substitution.
In the independent embedding blocks, norm coefficient rows are exactly
Hadamard products of conjugate local coefficient rows. Replacing an
intermediate generating set by a DVR/Howell module basis preserves the
next generated module by bilinearity, including its torsion.

Descent is also valid over the truncated rings. Every component of a
generator of B_a C_a belongs to C_a. If U is the A_a-module generated
by those components, then U is contained in C_a and B_a U=B_a C_a.
The extension is free and faithfully flat, so U=C_a. Residue-field rank
alone would not justify this conclusion; the note correctly keeps
prime-power modules throughout.

The coefficient/value sandwich D! C_a subset M_a subset C_a follows
from multivariate forward differences and Newton polynomials. The
factorials of each Newton multi-index divide D!, since its total degree
is at most D. Integer coordinate evaluations suffice for this lower
inclusion even when ordinary integers are not dense in A. If p>D=fk,
D! is a unit, and the acquired coefficient module is the complete value
module at arbitrary precision. The dependence on requested precision,
local arithmetic and Frobenius lifts is retained.

For the separate small-local-degree branch, writing each A-coordinate
as u+i v supplies the required dense Gaussian-integer inputs. The
degree remains at most dk. The simplex with 2dR integer coordinates
therefore acquires every value module, including at ramified primes,
at its explicitly charged binomial evaluation count. This does not
make a growing dyadic local degree small.

Independent local block values combine by CRT and Hadamard module
products. The unramified threshold uses the degree of each block;
it does not unnecessarily replace it by the sum of all block degrees.
Both local representations and their complete value modules must be
acquired before invoking this combination.

The denominator transport remains valid for known divided mixtures,
not merely norm products. With a common denominator rho^b, apply the
integral numerator matrix to the raw module at precision a+b. The
result is contained in rho^b A^P when the normalized columns are
certified integer-valued. Division then gives exactly their module at
precision a. Diagonal scalings are the displayed special case; a known
general rational linear change uses the same common-denominator
argument. Precision a alone would not suffice before division.

Finally, if E consists of actual evaluation rows and
b_0=v_rho(det E), the adjugate identity gives
rho^b_0 A^d subset rowspan(E) subset M. Thus acquiring M modulo
rho^(b_0+1) and taking its inverse image recovers the full local module,
including every Smith exponent. The determinant factorization and all
denominator precision shifts remain charged. Failure to cover a local
block by either proved branch must remain unresolved, as the source
explicitly states.

## Stronger Teichmuller-grid equality when Q>k

There is a stronger sufficient condition than p>fk. Write Q for the
residue cardinality of A and q=Q^f for that of the unramified extension
B. If k<Q, the coefficient module C equals the complete value module
M at every precision.

On the q-point Teichmuller set in B, Frobenius acts exactly by
X -> X^Q. In the norm product, every exponent in a local factor lies
between zero and k<Q. The independent embedding-block monomial indices
therefore encode distinct ordinary exponents by base-Q digits. Each
resulting exponent in a variable is at most

    k(1+Q+...+Q^(f-1)) <= q-1.

Consequently the evaluation polynomial on this Teichmuller grid has
exactly the independent-block coefficient rows, relabeled with no
collision. The full q-point Vandermonde for degrees zero through q-1
has unit determinant: distinct Teichmuller elements have distinct
residues. Its multivariate tensor product is also invertible at every
precision. Coefficient rows and actual grid value rows generate the
same B-module. These norm value rows lie in A, so faithful descent gives
C=M over A. The endpoint k=Q-1 is valid; the origin distinguishes the
exponents zero and q-1. A torus-only argument would miss that detail.

This proof is an identity of modules over truncated DVRs, and therefore
also transports arbitrary known rational mixtures at the requisite
denominator precision. It does not rely on residue-field rank alone.

## Logarithmically many input digits suffice at every output precision

The following stronger elementary interpolation lemma removes the
remaining unramified small-Q restriction, once the Teichmuller carry
operation is performed over the truncated rings with Howell modules.

Let P be any vector of polynomials over a finite extension of Q_p in
d variables with total degree at most D. Coefficient vectors may be
fractional. Choose u>=1
with D<p^u, and choose ANY complete representatives of (Z/p^u)^d in
Z_p^d. The Z_p-module of their value rows equals the module of all
values on Z_p^d.

To prove this, expand P in the multivariate binomial basis indexed by
|alpha|<=D. For each such alpha choose the representative congruent to
alpha. These representatives are distinct, since each coordinate of
alpha is less than p^u. For j<p^u, binomial(x,j) modulo p depends only
on x modulo p^u. Indeed in the Vandermonde shift identity every term
binomial(p^u h,l), 1<=l<p^u, is divisible by p; equivalently this is the
usual base-p digit rule for binomial coefficients. The square evaluation
matrix is therefore congruent modulo p to the Newton-simplex matrix.
Order its indices by total degree. That matrix is unitriangular, with
diagonal one, so the perturbed matrix has unit determinant in Z_p.
Every binomial coefficient row is thus a Z_p-linear combination of the
chosen value rows. Conversely all binomial(x,alpha) lie in Z_p, so every
other value is a Z_p-linear combination of the coefficient rows. This
argument does not require the coefficient rows themselves to be integral.

Now let B/A be the unramified local extension in the source theorem.
Let e_A be the ramification index of the Gaussian completion A over
Z_p; e_A is either one or two. The norm columns of local degree k have
physical degree at most D=fk in a Z_p basis. Taking

    u = max(1,ceil(log_p(D+1))),   a=e_A u

means that the a-digit Teichmuller representatives of B/rho^a are
complete representatives modulo p^u. Their R-fold products therefore
generate the FULL value module at arbitrary requested output precision.
This argument only uses the representatives as a mathematical grid;
it does not enumerate its q^(aR) points.

Substitute z_r=sum_(h<a) rho^h X_(r,h) in each local polynomial. Its
degree stays at most k in aR Teichmuller variables. The previously
proved carry/mask/zero-stratum construction then works over B/rho^T,
using Howell module compression and the unit Teichmuller Vandermonde.
Frobenius must be lifted on the COEFFICIENTS; ordinary Q-th powering of
general non-Teichmuller coefficients would be incorrect. On the digit
variables its action is exactly X -> X^Q. The output module descends
to A by the same component argument as above.

The resulting cost is

    (k+1)^O(aR) * poly(f,P,T,log(q),written bits),

including local coefficient expansion. Here a=O(log(fk+1)), independently
of coefficient height and output precision. Known denominator rho^b
requires raw output precision T+b before division, but does not require
more input digits. Constant banks can be handled directly; the displayed
choice of u also safely covers D=0.

Thus every acquired UNRAMIFIED block has a complete value-module
operation in this parameter bound. Large ramified blocks remain outside
this Frobenius proof. Complete normalization also remains logically
separate from existence or acquisition of a successful SVP certificate.
These are independent proof checks, with no experiment or frozen change.
