# Complete odd-prime saturation for norm coordinates and their conjugates

The complete odd-prime normalization operation extends to written monomials
in relative norms AND their complex conjugates. The necessary change is to
use every absolute embedding and, at inert odd primes, an alternating-layer
carry computation over the rational residue characteristic. The shortcut is
then **p>k**, not the earlier Gaussian-residue bound Q>k.

This is a complete normalization theorem for a written bank. It does not
assert successful-certificate coverage, complete general dyadic saturation,
or an unrestricted exact-SVP algorithm. No numerical calculation or frozen
artifact is changed.

## Input, physical coordinates, and the global coefficient module

Let A=Z[i], K=Q(i), E=Q(zeta_(2n)), O=O_E, and e=[E:K]=n/2.
Give an O-module L of E-rank R and a bank

    P_j(x)=Norm_(E/K)(F_j(x)) * conjugate(Norm_(E/K)(G_j(x))),
    deg F_j, deg G_j <= k.                              (1)

Products of written norm factors are included by collecting their local
factors into F_j and G_j. Their numerical degrees remain charged. A missing
factor is the constant one. Subsequent known Gaussian-linear mixtures and
divisions are transported after acquiring the raw module; they need not
retain representation (1).

The physical variables are the ordinary INTEGER coordinates of L, including
both real and imaginary coordinates of a Gaussian basis. Thus (1) is a
Gaussian-coefficient polynomial in 2eR integer variables, of total degree

    D <= 2ek.                                          (2)

It must not be treated as a holomorphic polynomial in eR independent
Gaussian variables. That distinction controls the local split/inert cases.

Acquire a pseudo-basis L=direct_sum I_r e_r as in
[GLOBAL_ODD_NORM_VALUE_SATURATION](GLOBAL_ODD_NORM_VALUE_SATURATION.md).
For each absolute embedding tau in Gal(E/Q), use the coefficient rows of
tau(F_j), if tau(i)=i, and of tau(G_j), if tau(i)=-i; attach the corresponding
ideal weights tau(product I_r^nu_r). Take the Hadamard product of these
O-row modules, compressing by Gaussian normal forms after every layer.
Extract Gaussian components in a fixed A-basis of O; call the resulting
row module C'. If C is the true joint physical coefficient module, then

    (2e)^D C' subset C subset C'.                       (3)

Indeed O tensor_Z L maps integrally to the sum of all absolute embedding
modules. Its inverse is a Fourier change of coordinates whose denominator
divides 2e. This remains true on projective nonfree modules by tensoring
the embedding idempotents with L. A degree-D substitution gives (3).
Gaussian component extraction is valid because the final polynomial
coefficients lie in K, even though the intermediate tensor uses all
absolute embeddings. In particular C and C' have the same rational row
space and agree at every odd Gaussian prime.

After selecting independent columns and multiplying by the inverse of an
acquired square Gaussian basis of C', the actual coefficient module lies
between (2e)^D A^h and A^h. The transformed columns are globally
coefficient-integral. As in the holomorphic proof, ideal-weighted natural
products have polynomial bit height, and normal-form minors bound the
height of each compressed module in those fixed coordinates. One does
not iterate an uncontrolled height exponent through the embeddings.

The global acquisition cost is (k+1)^O(R) times a polynomial in n, the
bank size, and original written coefficient/ideal heights.

## A local transfer allowing different polynomial layers

Let B/Z_p be an unramified extension of degree f, with residue field
F_(p^f), lifted p-Frobenius sigma, and a fixed output precision p^T.
Consider columns of the more general form

    V_j(z)=product_(a=0)^(f-1) sigma^a(F_(j,a)(z)),
    deg F_(j,a)<=k,                                    (4)

where sigma^a acts on coefficients and on the argument z. Equivalently,
on Teichmuller variables X it replaces X by X^(p^a). Different layers
may use different coefficient polynomials. An acquired output subring
may be used if all values of (4) are known to lie there.

Known fractional local coefficients are first cleared in each layer;
their resulting column scalings are retained and transported with the
corresponding extra output precision. This does not alter the input
degree or the representative-grid size.

The carry proof needs only the bound on each layer's exponent vectors.
It never requires their coefficient arrays to be identical. In each
Teichmuller torus it uses cyclic base-p carries bounded by
floor(k/(p-1)), output-digit masks excluding the all-(p-1) representation,
and zero-coordinate strata. Replacing field row-space reduction by
Howell module compression gives the same exact coefficient-row module
over B/p^T. The Teichmuller Vandermonde is a unit matrix change, so this
is exactly the evaluation-row module. See
[TEICHMULLER_DIGIT_VALUE_MODULES](TEICHMULLER_DIGIT_VALUE_MODULES.md)
for the carry, torsion, and faithful component-descent arguments.

The complete representative-grid lemma applies in ordinary Z_p
coordinates to (4), whose degree is at most fk. Consequently only

    a=ceil(log_p(fk+1))                                (5)

input digits are needed for the ENTIRE local value module, independently
of the output precision. Substitute z=sum_(b<a) p^b X_b and run the
layer-dependent transfer on aR variables. This costs

    (k+1)^O(aR) * poly(P,f,T,log p,written bits).        (6)

Known denominators add output precision only. Fractional polynomial
mixtures satisfy the same representative-grid lemma; division is done
after the raw module is acquired at the enlarged precision.

When p>k, one input Teichmuller digit already gives coefficient/value
equality at every precision. Each exponent digit in a layer is <p,
so the independent-layer coefficient indices encode injectively as
base-p exponents in 0,...,p^f-1. The full Teichmuller Vandermonde, with
zero included, is invertible. The endpoint k=p-1 is allowed: zero
separates exponents zero and p^f-1. This proof works for arbitrary
layer-dependent coefficient arrays.

## Odd split and inert Gaussian primes

At an odd rational prime all absolute E-blocks are unramified.

If p=1 mod 4, A tensor Z_p is Z_p times Z_p. The two conjugate base
components of the physical input L tensor Z_p are independent. On each
absolute Frobenius orbit, p-Frobenius fixes the chosen image of i, so
all layers use F_j or all use G_j. Apply the local operation separately
to every orbit and combine their row modules by Hadamard products.
CRT independence supplies exactly the actual joint value module at
the chosen Gaussian prime. Forgetting the conjugate input component
would give an incorrect holomorphic restriction of the physical bank.

If p=3 mod 4, A_rho/Z_p is the unramified quadratic extension.
Every absolute residue orbit has even length f_total. Choose its
embedding so that the zeroth layer has the desired image of i. Then
its contribution to (1) is

    product_(a even) sigma^a(F_j(z))
       * product_(a odd) sigma^a(G_j(z)),               (7)

with a=0,...,f_total-1. The product is fixed by sigma^2, hence its
values lie in A_rho. The correct transfer has base-p digits and
alternating F/G coefficient layers. Its component descent is from
B to A_rho, of degree f_total/2, NOT from B to Z_p.

All local blocks can again be assigned independently. Their Hadamard
product gives the full value module. Integral module bases, Frobenius
actions, coefficients, and every block are acquired and charged. The
argument is valid at every output precision and for nonfree global L.

This explains why the sufficient large-prime condition is p>k.
At inert primes the Gaussian residue size is Q=p^2, but Q>k alone
does not provide the no-carry argument for the alternating layers.

## Complete odd saturation and dyadic scope

After the global column normalization (3), the coefficient module at
every odd Gaussian prime is A_rho^h. For rational p>k, the preceding
one-digit equality gives the complete value module A_rho^h as well.
Only rational odd p<=k, and their Gaussian primes, require local work.
They can be enumerated with polynomial cost in numerical k; no large
input determinant or ideal norm must be factored.

At each remaining prime, the degree bound (2) gives

    D! A_rho^h subset M_rho subset A_rho^h.

Output precision v_rho(D!)+1 therefore determines the full local module.
Acquire it by (5)--(7), adding the known denominator precision of the
global matrix change, and take its exact local dual. Combine the local
corrections using Gaussian normal forms and denominators supported at
their respective odd primes. This preserves integrality at two and at
all other places. The result is sound globally and complete after
localization at EVERY odd Gaussian prime.

For polylogarithmic R and numerical k and P at most quasipolynomial in
n, the cost is QP(n)*poly(original written coefficient bits). A large
known mixture denominator changes arithmetic precision, not the input
digit exponent. Output degrees and numerical precision remain charged.

Combining this theorem with the complete dyadic two-norm-coordinate
operation gives global complete normalization for polynomials in two
shared linear norm coordinates AND their conjugates: first compress
the underlying linear image to E-rank at most two, then apply the
two local operations. Zero forms are removed or treated as scalar
branches. This strengthens the formerly holomorphic-only global
corollary in [DYADIC_TWO_NORM_COORDINATE_MODULES](DYADIC_TWO_NORM_COORDINATE_MODULES.md).
It does not extend the two-coordinate dyadic theorem to an arbitrary
larger shared-variable bank.

The parent proposed the all-embedding construction and the split/inert
distinction. The proof auditor independently checked the coefficient
comparison, alternating-layer carries, faithful A-descent, prime cutoff,
precision transport, and height/cost claims. No new external algorithm
beyond the linked, previously audited module operations is required.

The root then independently read the complete note and checked the
absolute Fourier denominator, real-coordinate coefficient module,
layer-independent carry support, inert sigma-squared invariance and
B-to-A descent, p>k cutoff, factorial precision, and global rank-two
consequence. That second review found no required mathematical correction.
