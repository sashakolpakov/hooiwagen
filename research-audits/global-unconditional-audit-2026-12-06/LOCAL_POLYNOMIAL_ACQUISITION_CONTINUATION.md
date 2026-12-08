# Acquired local coefficients and the next tensor operation

The unrestricted quasipolynomial exact-SVP target remains open. This
continuation strengthens arithmetic acquisition from a supplied local
polynomial to its entire coefficient bank, and tests the resulting
geometric selection mechanism. It preserves every previous frozen run.

## Complete coefficient acquisition

The [joint E-value theorem](Q_ORDERING_JOINT_E_VALUE_MODULES.md) acquires

    V = span_OE { F(x) : x in L }

for any written ordinary E-polynomial bank of numerical degree K on an
arbitrary nonfree rank-R module. The lower Newton simplex has
binomial(R+K,R) points. After normalizing the coefficient module, precision
w_q(K)+1 suffices at residue size q; only primes with q<=K matter.
Actual global lattice words supply every local evaluation, and finite
integer normal forms reconstruct V. The bit-height exponent is fixed.

For common-degree homogeneous binary banks, only K+1 projective points
are necessary. The successive denominator valuations are

    nu_j(q) = b + sum_(a>=1) floor(b/q^a),
    b = floor(j/(q+1)).

This specializes classical projective P-ordering interpolation, credited
to [Johnson--Patterson, printed pages 5--6](https://math.colgate.edu/~integers/l21/l21.pdf#page=5).
The new repository composition includes joint modules, nonfree sources,
actual-word acquisition and written-bit accounting; it does not claim
novelty for that interpolation construction.

The bilinear dual V# is the complete lattice of O_E-integer-valued
coefficient combinations. For every later coefficient c, its value ideal
is exactly c.V. Its relative ideal norm supplies the full Gaussian
normalization of Norm(c.F), with all scalar and ideal factors retained.
Consequently sums BEFORE the norm can introduce new factor directions.
This does not acquire the joint Gaussian module of sums AFTER norms.

## A precise geometric restriction

The [independent geometric audit](Q_ORDERING_GEOMETRIC_SELECTION_AUDIT.md)
checks the full coefficient determinant, then tests more than its mean
slope. Extend the certified unitary ideal U193 through the dyadic tower
and put the constant metric [[4,1],[1,5]] on I direct_sum I. The minimum
is 12 and every minimum lies on y=0.

For every nonzero homogeneous E-polynomial f of degree K, after FULL
value normalization, the sharp whole-real-ball squared capacity at B is
at least

    exp(Ke * (log(B/11) - eta_e(K))),
    eta_e(K) = 2 log(2)/(3e)
                 + log(K)/(2e) * H_floor((K-1)/(4e)).

At B=12 this exceeds one for every quasipolynomial degree bound once
e is sufficiently large. The same audit bounds every E-stable
coefficient-submodule slope and excludes the proposed sufficient trigger
nd_min < 12^(-K/2) in that regime.

These are limitations of single homogeneous relative-norm polynomials
and the stated whole-ball/slope tests. They do not constrain Gaussian
mixtures of norms, affine or conjugate-variable polynomials, arithmetic
conditioning, boundary readout or other structural branches. The example
itself is easy by an explicit positive decomposition. It establishes no
hardness result for the input problem or for unrestricted tensors.

## Socratic exchange and practical test

**Root:** Does acquiring the entire E-valued coefficient module remove
the need to guess the new linear factor?

**Peer:** It removes the arithmetic coefficient guess. Projective
interpolation acquires the exact admissible lattice. A suitable short
coefficient still needs a geometric argument or an effective search.

**Root:** Can tensor degree absorb the paper algorithm's approximation
factor, perhaps using a favorable proper-submodule slope?

**Auditor:** It can absorb approximation overhead when a sufficient
margin exists. The explicit unitary-ideal family blocks both proposed
strict tests for every quasipolynomial degree, even though the minimum
line is already isolated. Other operations remain available.

**Root:** Then test genuine coefficient discovery and move the theorem
search to operations outside that restriction.

The new [local coefficient control](local-before-norm-acquisition/README.md)
uses the fixed bank (x^2 y, x y^2). Its producer receives only G, J and an
energy cap. It recovers the metric, acquires V and its correct O_E-bilinear
dual, computes an exact rank-eight coefficient LLL, and tests all eight
rows with full image-ideal normalization. A passing row supplies its own
new line, which must be saturated and read out in original coordinates.
The second fixed input is an analytically proved decline for the whole
bank. The single sealed run passed in 2.076799750 seconds, including the
independent checker. Constructor and prepublication sealing cost an
additional 0.292273042 seconds, excluding that interpreter's startup
and final publication. All 13 sealed hashes and 31/38 inventory entries
passed read-only postreview; no historical computation was rerun.

The positive input acquired x=(1+sqrt(2))*y. Its selected polynomial's
coefficient-only score exceeds one, about 1.32685; its full-value score
is about 0.66343 and passes. All eight returned rows were tested per
input. The three saturated line children and original word
(1,1,0,-1,1,0,0,0) certify minimum 3. The isotropic input retains UNKNOWN
for this bank, with upper bound one; two energy-two values already span
the whole value module, proving universal bank decline. The checker also
examined its complete 129-word ball and rejected three corruptions.
The [post-run review](local-before-norm-acquisition/INDEPENDENT_REVIEW.md)
preserves this constructed control's scope and all unsuccessful rows.

## Conjugate variables and exact prime corrections

The [nonholomorphic theorem](COMPLETE_NONHOLOMORPHIC_NORM_RAY_DIVISORS.md)
rewrites f(z,bar z) over F=E+ using 2R source variables. Explicit maximal
order data and nonfree pseudo-HNF price this restriction. The first-value
module and Hermitian pair-value module are acquired once, at degrees K
and 2K. For every later E-coefficient vector they give

    J=<f_c(L)>_OE, K_c=<f_c(L) bar(f_c(L))>_OF,
    I=Norm_(E/Q(i))(J),
    D=Norm_(F/Q)(K_c)/Norm_(Q(i)/Q)(I).

The baseline I is exact at split Gaussian primes and at two. Its missing
inert rational-prime exponent is v_ell(D)/2. The integer D divides
((2K)!)^[F:Q]; only inert ell with ell^2<=2K can contribute. Thus the
complete correction needs neither a large factorization nor a scan of
high-precision source words. This is full normalization of every later
local combination, not complete saturation of Gaussian post-norm mixtures.

**Root:** Can we simply reuse the old E-source CRT argument?

**Peer and auditor:** Conjugation couples prime components. Restrict the
source to F and preserve those pairs. The degree-2K product has a unit
value when its residue field is larger than 2K, which bounds every extra
correction.

**Root:** Does the norm-square gcd give the missing divisor by a square root?

**Peer and auditor:** Only its inert part. A Gaussian example has D=5 but
value divisor one. A quartic-field example has D=9 and needs the factor
three. Both examples and the corrected small-prime rule check exactly.

## Tensor on a small field block, then combine

The [Galois-block composition](SMALL_GALOIS_BLOCK_VALUE_MODULES.md) takes
a dyadic E/F extension of small degree h with Q(i) contained in F.
Restrict L to O_F-rank hR and acquire partial norm polynomials
g_i=Norm_(E/F)(f_i), of degree at most hK. The complete joint O_F-value
module of the g_i is affordable with binomial(hR+hK,hR) local grid points.
It acquires all integer-valued combinations inside the block before the
remaining outer norm. That outer norm can represent functions outside
the Gaussian span of the original full norms.

This is a concrete structured version of tensoring over smaller subsets.
It uses Galois blocks; arbitrary embedding subsets are not claimed to have
the same descent or cost. The remaining tensor is contracted through the
existing local kernels. The metric uses (1/h) Tr_(E/F)(h_E), preserving
the original energy. Taking h all the way to the full Gaussian norm can
make the displayed cost exponential and is not asserted affordable.

Root full-read both extensions and their
[independent audit](NONHOLOMORPHIC_AND_GALOIS_BLOCK_VALUE_AUDIT.md).
These are complete arithmetic operations on their written input banks.
They do not rely on a conjectured successful-certificate premise to
compute the stated modules or divisors.

The [four-block construction](FOUR_BLOCK_ESCAPE_OF_HOMOGENEOUS_RAY_LIMIT.md)
then succeeds on the SAME family used in the homogeneous E-ray limitation.
Restricting E/F to degree four gives rank eight and coordinate product
f=X_0 X_1 X_2 X_3. Its full value ideal has absolute norm one. The fifth
same-variable power has exact local cap score

    chi=(60/19)^20 / (20!/(5!)^4) < 1.

The full score is chi^([F:Q(i)]). This proves f=0 throughout the original
through-12 lattice ball and gives four saturated F-rank-seven children.
Fifteen partial-norm columns polarize to f; the four coordinate-norm
product is an equivalent representation. Both agents checked the exact
integer inequality and all coordinate, metric and ideal factors. Thus a
constant small block and tensor power genuinely escape that restricted
limitation. The family is a known ideal extension and was already easy;
the construction supplies no uniform chart/capture theorem or new
hard-family benchmark.

## Exact outstanding global implication

The arithmetic gap has narrowed. A remaining uniform theorem must show
that, for every original marked input and required energy threshold, an
input-derived schedule of small blocks, local banks and conditioned
branches produces either a valid exclusion of all nonzero through-cap
words or equations whose zero set has an already-priced readout. Every
recursive child and unsuccessful branch must fit the total QP budget.

For the existing powered sparse-mixture optimizer, this specifically
requires a polylogarithmic support with an inverse-QP whole-domain margin,
or a different priced certificate that avoids that margin requirement.
The new E-coefficient value modules do not make the norm/ideal objective
in those coefficients convex. A sparse true equation after isolation is
not yet a bound for this acquisition test. The homogeneous-ray obstruction
shows that increasing just that family's degree cannot prove the missing
implication; the conjugate, block-mixture and conditioned operations are
available alternatives whose uniform geometric behavior remains to prove.
