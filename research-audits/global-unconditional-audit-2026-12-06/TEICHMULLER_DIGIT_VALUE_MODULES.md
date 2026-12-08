# Complete unramified norm-value modules with logarithmically many input digits

The [finite-field carry construction](SPARSE_LOCAL_NORM_VALUE_SPANS.md)
extends to finite unramified rings. A logarithmic input-digit lemma then
gives the COMPLETE prime-power value module of a written norm bank,
at every output precision. In particular, it handles divided mixtures
without treating them as new raw norm products. The structural cost is
quasipolynomial for small module rank and written local degree, with
polynomial dependence on original coefficient heights.

This completes the higher-layer acquisition operation at UNRAMIFIED
places. In the dyadic cyclotomic application these include every odd
Gaussian prime. It does not supply a ramified dyadic norm contraction,
or assert that the fully normalized polynomial bank acquires a useful
short-vector certificate. No experiment is run here.

## A logarithmic representative-grid lemma

Let O be a finite extension valuation ring of Z_p. Give finitely many
polynomials P_i in Frac(O)[x_1,...,x_d], of total degree at most D.
Let u satisfy p^u>D, and let S be ANY complete set of representatives
of Z_p^d modulo p^u Z_p^d. Then

    span_O{(P_i(x))_i:x in Z_p^d}
       =span_O{(P_i(s))_i:s in S}.                    (1)

The representatives may have arbitrary higher p-adic digits. The
assertion holds for fractional polynomial coefficients and concerns
the complete value module, not only its reduction modulo p.

Expand the polynomials in the multivariate binomial basis

    b_alpha(x)=product_j binomial(x_j,alpha_j),
    alpha in Z_(>=0)^d, |alpha|<=D.

Every b_alpha is integer-valued on Z_p^d. Moreover its value modulo p
depends only on x modulo p^u: in each coordinate alpha_j<p^u, and
the binomial congruence follows from Vandermonde's identity and
binomial(p^u,j)=0 mod p for 0<j<p^u. The congruence for all Z_p inputs
follows by continuity, equivalently by Lucas's binomial congruence.

For each simplex point beta with |beta|<=D, select its representative
s_beta in S. These residues are distinct because D<p^u. The square
matrix (b_alpha(s_beta)) is congruent modulo p to the usual simplex
matrix (b_alpha(beta)). Ordered by total degree, the latter is
unitriangular: b_alpha(beta)=0 unless alpha<=beta coordinatewise,
and its diagonal entries are one. Its determinant is therefore a unit
of O. The binomial coefficient rows of the entire bank are O-linear
combinations of these selected value rows. Conversely every value row
is an O-linear combination of binomial coefficient rows. This proves
(1), including fractional coefficient rows.

This is an existence proof for a unit minor; the algorithm below does
not construct the expanded binomial basis, the simplex or that minor.
It acquires the whole representative-grid span by a compact transfer.
The lemma sharpens the use of [Newton evaluation](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md)
by showing that arbitrary lifts of a sufficiently fine residue grid
already generate the exact local module.

## Local norm input and input versus output precision

Let A be the valuation ring of a completion of Q(i), with Gaussian
uniformizer rho, residue field F_Q and rational residue characteristic
p. Put e_A=v_rho(p), so e_A is one at odd Gaussian primes and two
at 1+i. Let B/A be an acquired unramified extension of degree f;
its residue field is F_q with q=Q^f, and sigma denotes lifted
Q-Frobenius. Give P local integral polynomials

    F_i in B[Z_1,...,Z_R], deg F_i<=k,
    P_i(z)=Norm_(B/A)(F_i(z)).

The degree-zero case is direct. Otherwise put

    D=fk,
    u=ceil(log_p(D+1)),
    a=e_A*u.                                          (2)

The P_i have total physical degree at most D in any integral Z_p-basis
of B^R. Since rho^a B=p^u B as ideals, a full representative grid
for B^R/rho^a B^R satisfies (1). Thus EXACTLY a input digits suffice
for the entire value module, independently of requested output
precision and input coefficient height.

Use the Teichmuller representatives Teich(F_q), consisting of zero
and the lifted (q-1)st roots of unity. The points

    z_r=sum_(h=0)^(a-1) rho^h X_(h,r),
    X_(h,r) in Teich(F_q),                             (3)

form a complete representative grid. Its cardinality q^(aR) may be
enormous. It will not be enumerated.

Fix any output precision T>=1. All arithmetic below takes place in
B/rho^T and A/rho^T. The input count a in (2) is NOT replaced by T.
Teichmuller lifts and their Frobenius action are defined at this output
precision; sigma(X)=X^Q is used only for Teichmuller variables, while
sigma is applied as an automorphism to general coefficients.

## The finite-ring carry transfer

Substitute (3) into each F_i. This gives an integral polynomial G_i
of degree at most k in aR variables. The joint norm values are

    product_(j=0)^(f-1) sigma^j(G_i)
                  ((X_(h,r)^(Q^j))_(h,r)).            (4)

Run the earlier cyclic-carry construction on these aR variables,
over B/rho^T rather than a field. At each zero-coordinate stratum,
the remaining Teichmuller variables are (q-1)st roots of unity.
Reduce their exponents to 0,...,q-2. The unique carry paths, their
bound floor(k/(Q-1)), the per-coordinate nonmax masks, and the
alphabet bound min(Q-1,k+floor(k/(Q-1))) are combinatorial identities
unchanged by this coefficient-ring extension.

Replace vector-space compression by exact submodule compression over
the finite DVR quotient. At each layer/mask the module lies in a free
module of dimension P times the squared carry-state count, and has
at most that many generators. Multiplication by each next transfer
tuple is linear, so Howell/Smith module compression preserves the
exact reachable module even when it has torsion. Apply the trace
functionals only after cyclic closure, exactly as in the field proof.

On a Teichmuller torus, the Vandermonde for exponents 0,...,q-2
has unit determinant: distinct roots have distinct residues. Thus
coefficient-row modules and evaluation-row modules agree over the
finite ring. Add the zero strata. Every actual joint norm value lies
in A/rho^T; expanding acquired generators in an A/rho^T-basis of
B/rho^T and taking component rows descends the exact value module,
by the same faithful free-extension argument as in
[the coefficient-module theorem](UNRAMIFIED_NORM_COEFFICIENT_MODULES.md).

Combining this exact transfer with (1)--(3) proves that the returned
module is the span of ALL local word values modulo rho^T, not just a
finite approximation or a first-layer relation module.

The complexity is

    (k+1)^O(aR) * poly(P,f,T,log Q,written bits),       (5)
    a=e_A*ceil(log_p(fk+1)).

The polynomial coefficient arrays after (3), all zero strata, all
carry masks and all module normal forms are charged. For polylogarithmic
R and numerical k,P at most quasipolynomial in the conductor degree n, and
f<=n, this is QP(n)*poly(original written coefficient bits). Numerical
k and output precision T are charged; there is no dependence on T
in the structural exponent. No large-field random evaluation or
unpriced Witt-coordinate expansion is used.

## Mixtures, complete saturation and global composition

Known fractional column scalings and linear combinations can be applied
AFTER acquiring this complete raw value module. For a common
denominator rho^b, compute raw values at precision T+b, multiply by
the acquired integral numerator matrix, then divide by rho^b to obtain
the transformed value module at precision T. If integer-valuedness of
the transformed bank is not already known, the divisibility of its
entire transformed module supplies an exact test. The input-digit
count (2) is unchanged by b, since the fractional-polynomial version
of (1) uses only degree, not coefficient size or denominators.

At a Gaussian prime with several unramified E-blocks, apply the
procedure to each block. CRT independently assigns the local word
components, so iterative Hadamard products of their value-row modules
give the exact global norm-bank value module. Known primitive divisors
and mixtures are then transported as above. This includes nonfree
global O_E-modules, since their acquired local modules are free.

For an independent integral bank, acquire a nonsingular matrix E of
actual evaluation rows by the [capped grid procedure](SPARSE_LOCAL_NORM_VALUE_SPANS.md#a-complete-saturation-acceptance-criterion-using-only-first-layers).
Its determinant bounds every local value-module index. At rho put
b_0=v_rho(det E); output precision T=b_0+1 determines the complete
local module by lifting the returned residue module and adjoining
rho^T times the standard module. Its exact local dual is the full
integer-valued coefficient lattice. This works whether or not the
earlier one-layer Smith acceptance criterion passes.

Factor the sampled determinant and charge every local factor and
precision. Quantum integer factoring with verified products can be
used, as in the earlier interface. The determinant and required
output precisions have polynomial written size in the bank data;
their original-height contribution is polynomial in (5). This
acquires complete saturation at ALL unramified Gaussian primes.
For a dyadic cyclotomic field, the remaining local place is the
ramified prime 1+i. The small-local-degree Newton branch can still
handle it when its charged dimension permits, but (4) does not
silently apply to a ramified norm: its conjugates do not act only
by Teichmuller Frobenius on the chosen uniformizer digits.

The cheaper [Q>k coefficient equality](UNRAMIFIED_NORM_COEFFICIENT_MODULES.md#when-coefficients-give-the-complete-value-module)
remains useful: one Teichmuller input digit then suffices directly
at every output precision. Formula (5) handles the remaining small
base-residue cases without a uniform bound on their precision.

## Review and scope

The parent and proof auditor independently checked the logarithmic
representative-grid lemma, the finite-ring carry transfer, faithful
module descent and the separation between input digits and output
precision. The proof auditor also verified the Q>k shortcut, including
the endpoint k=Q-1. Their review is recorded in the
[independent module audit](UNRAMIFIED_MODULES_INDEPENDENT_AUDIT.md).

The representative-grid proof is elementary Newton/binomial arithmetic;
the compact module acquisition uses the previously proved norm carry
structure. It neither assumes a favorable high-precision sample nor
expands all physical monomials. Full integer-valued normalization is
an acquisition operation for a WRITTEN bank. It supplies no theorem
that a universal sparse dictionary contains a successful certificate,
nor an unrestricted exact-SVP algorithm. No frozen artifact is changed.

