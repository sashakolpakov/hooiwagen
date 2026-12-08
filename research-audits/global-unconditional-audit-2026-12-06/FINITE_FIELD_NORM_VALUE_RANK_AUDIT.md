# Exact rank certificates for a finite-field norm-value bank

This independently audits the root's first-residue-layer norm-product
proposal and supplies an exact stopping certificate for its large-base-
field sampling branch. It does not acquire higher p-adic value divisors,
prove full integer-valued saturation, or resolve unrestricted SVP. No
new numerical experiment is used here.

## The large-base-field operation

Let explicit finite fields F_Q contained in F_q, q=Q^f, be given. Let
f_1,...,f_p be polynomials in R variables over F_q, of total degree at
most k<Q. In the intended application each f_i is a written product of
at most k homogeneous linear forms, but the argument applies to any
supplied local polynomials with this degree bound. Define

    v(x) = (Norm_(F_q/F_Q)(f_i(x)))_(1<=i<=p),
    V = span_(F_Q){v(x): x in F_q^R}.

Put D=binom(R+k,k), and pad the local coefficient vectors a_i to the
same list of D monomials, including the constant monomial. There is a
deterministic exact computation of dim_(F_Q) V and its annihilator in
poly(f,p,D,log q) bit operations, using the given field arithmetic.
In particular it need not enumerate F_q^R or materialize degree
k(q-1)/(Q-1) polynomials.

For a polynomial g, write g^[Q^j] for coefficientwise Frobenius. The
formal polynomial whose evaluations give Norm(f_i(x)) is

    N_i(X) = product_(j=0)^(f-1)
                f_i^[Q^j](X_1^(Q^j),...,X_R^(Q^j)).       (1)

This is an identity on F_q^R by the finite-field norm formula. Every
local exponent in a factor is at most k<Q. Therefore two different
lists of local monomials produce different exponent vectors in (1):
each variable's exponent has the unique base-Q digits specified by
those monomials. The coefficient matrix with columns N_i is consequently
the tensor-column matrix

    a_i tensor a_i^[Q] tensor ... tensor a_i^[Q^(f-1)],     (2)

with its rows merely relabeled by physical exponents. There are no
unpriced coefficient collisions in this step.

Compute the row space of (2) without constructing its rows. Start with
the single row (1,...,1). At block j, take the entrywise product of every
current basis row with each of the D rows
(a_(i,nu)^(Q^j))_i, and replace these at most pD rows by an exact row
basis over F_q. The basis always has at most p rows. Row-space equality
at each step follows by distributing entrywise multiplication over a
linear combination of old rows. Induction proves that the final rows
span exactly the coefficient-row space of (1).

The desired combinations have coefficients in F_Q, not arbitrary F_q.
Expand each entry of the final at-most-p rows in a fixed F_Q-basis of
F_q. The resulting at-most-fp F_Q-linear row equations acquire
precisely

    {c in F_Q^p : sum_i c_i N_i is the zero polynomial}.   (3)

No linear-disjointness or nondegenerate finite-field Gram pairing is
assumed. In particular, an ordinary bilinear Gram could be isotropic
and is not substituted for this row-space computation.

Each variable's exponent in (1) is at most

    k(1+Q+...+Q^(f-1)) <= q-1.

The standard evaluation map from polynomials with every individual
degree below q to functions on F_q^R is injective, by repeated univariate
interpolation. Thus (3) is exactly V's annihilator. This proves the
claimed rank certificate even when total degree is not small enough
for a constant sampling probability.

When Q>2k and k>=1, total degree is at most

    k(q-1)/(Q-1) <= (q-1)/2.

If sampled vectors span a proper subspace of V, choose an F_Q-linear
functional which kills them but not V. Its nonzero polynomial (1) is
nonzero at a uniform x in F_q^R with probability greater than one half,
by the polynomial zero bound. Therefore uniform evaluation sampling
reaches the already certified rank after at most 2 dim(V) samples in
expectation. It is a Las Vegas acquisition: reaching that rank proves
completeness; no guessed rank or quiet-period stopping rule is used.
A fixed O(p+log(1/epsilon)) sampling budget has failure probability at
most epsilon, and a failure returns an explicitly incomplete span.
The case k=0 consists only of constants and is direct.

The full charge includes constructing the D-entry local polynomials,
f Frobenius blocks, elimination on at most pD by p matrices at each
block, final F_Q elimination, actual norm evaluations, and random field
elements. For polylogarithmic R and k, D<= (k+1)^R is quasipolynomial;
there is no claim of polynomial dependence only on log k or R.

## Exact carry compression when Q is small

Root and peer independently proposed an exact extension which removes
the need for sampling or the Weil branch when only the value span is
required. The complete theorem is recorded in
[Sparse local norm-value spans](SPARSE_LOCAL_NORM_VALUE_SPANS.md).
The following is an independent check of its main steps.

First restrict to a coordinate stratum: set a subset of the R variables
to zero and require all remaining r variables to lie in F_q^*. This
specializes each local f_i before applying (1). The 2^R strata cover the
whole domain, and their resulting value spans are added over F_Q.

For one remaining coordinate let E=sum_j nu_j Q^j be its unreduced
exponent. The canonical exponent on F_q^* is D in [0,q-2], represented
by f base-Q digits d_j. Each monomial sequence in (1) has a unique
cyclic carry path satisfying

    nu_j + t_(j-1) = d_j + Q t_j,
    0 <= t_j <= C=floor(k/(Q-1)).                         (4)

Indeed, summing (4) with weights Q^j forces the initial cyclic carry
t_(f-1)=(E-D)/(q-1). This is a nonnegative integer at most C, since
E<=k(q-1)/(Q-1). Thereafter
t_j=floor((nu_j+t_(j-1))/Q) is uniquely determined; since
k+C<Q(C+1), it remains in [0,C]. Conversely, any cyclic path for the
canonical digits represents the unique reduction of E. Thus summing
automaton paths does not add an incorrect multiplicity to a coefficient.
Different monomial sequences may give the same canonical exponent,
and their coefficients must of course be summed.

Use r carry slots, giving W=(C+1)^r states. At digit layer j and output
digit vector d, the i-th column has a W by W transfer matrix. Its entry
from a to t is the Frobenius coefficient a_(i,nu)^(Q^j) when
nu=d+Q t-a is a legal local exponent, and zero otherwise. Taking the
trace of the product over f layers imposes cyclic closure in every
coordinate and gives the coefficient at the reduced exponent vector.

The all-(Q-1) digit string represents q-1 and must be excluded separately
in EVERY coordinate. Maintain a bit mask recording which coordinates
have already seen a digit below Q-1. Propagate matrix-tuple spans
separately for each mask, starting with the single tuple of p identity
matrices at mask zero, and at the end retain only the full mask.
Deleting one vector from a merged span would not implement this
restriction correctly. A matrix tuple consists of the p blocks for
the p norm columns and has dimension at most pW^2. Multiplication by
the next fixed tuple is linear, so row-space compression within each
mask loses no possible final coefficient row. Final traces are also
linear. Expand their F_q entries in an F_Q basis exactly as in (3).

Reduced polynomials with individual degrees at most q-2 evaluate
injectively on (F_q^*)^r, so this computes exactly that stratum's value
span. Adding the zero-coordinate strata restores the exact span on
F_q^R. In particular it retains functions supported only on coordinate
hyperplanes, which a generic nonzero sample could miss.

For Q<=k the digit alphabet has Q^r<=k^R elements, the mask count is
at most 2^R, and W<=(k+1)^R. All transfer construction, tuple-span
elimination, and final descent therefore cost

    (k+1)^{O(R)} poly(f,p,log q).

For Q>k, the earlier digit-injective tensor method applies directly.
Together these provide exact value-span acquisition for every Q without
q^R enumeration. The output may be a basis of the span certified through
coefficient identities; it need not be a list of individual attained
value vectors with explicit preimages. Acquiring such preimages, where
an application needs them, is a separate requirement. The first-layer
and unramified-field scope limitations remain unchanged.

## The valid alternative small-field Weil route

The construction below remains a valid alternative for sparse distinct
linear forms, and it supplies a useful preimage density. It is no longer
needed for the exact-span cost just proved.

For s homogeneous input forms, enumerate the intersections of subsets
of their kernels, deduplicating equal flats if desired. On a flat, first
remove identically zero restrictions and merge proportional nonzero
restrictions, retaining the exact norms of their scalar ratios. The
origin is a separate possible stratum. A column containing a forced-zero
factor vanishes; a degree-zero column does not.

For the t remaining nonproportional restrictions, choose a line a+zb
whose slopes are nonzero and whose t roots are distinct. The product of
these slope and pairwise-root conditions is a nonzero polynomial of
degree at most s^2 in 2 dim(flat) variables. If q>s^2, a deterministic
grid of s^2+1 field elements per coordinate finds such a line in
s^{O(R)} tests. This claim requires the proportional restrictions to
have been merged first.

The fibers of F_q^* -> F_Q^* under the norm are multiplicative cosets of
index Q-1. For Q>2, the shifted-coset bound in Even-Zohar, Farber and Mead,
[Lemma 6.6 and Appendix A](https://link.springer.com/article/10.1007/s40879-021-00521-5#Sec7),
gives at least

    q/(Q-1)^t - (t-1)sqrt(q) - t/(Q-1)

points for each prescribed nonzero norm tuple on the chosen line.
The root's conservative cutoff q>64(s+1)^2 Q^(2s) implies positivity
and density at least 1/(2(Q-1)^t). For Q=2 every nonzero norm is one;
avoid the finitely many roots directly. The proof of surjectivity is
enough to enumerate the exact value-vector span from all nonzero norm
tuples without producing a preimage for every tuple. If actual preimages
are required, sample them with the stated density and verify each norm;
finite-budget failure is retained.

Below that cutoff, exhaustive F_q^dim(flat) enumeration costs
Q^{O(sR)}, with the s factors absorbed explicitly in the exponent.
There are at most 2^s flats. For Q<=2k this provides the declared
small-numerical-Q branch. Zero strata are necessary: values on the
generic nonzero stratum alone need not span all value vectors.

These arguments assume the explicit residue-field forms and reductions
are already acquired and valid. They do not justify dividing a number-
field polynomial by a further prime power, handling a ramified norm
algebra as a field, or extrapolating a first-residue-layer calculation
to a full p-adic value module.

## Individually primitive product columns and calibration

The subsequent section of
[Sparse local norm-value spans](SPARSE_LOCAL_NORM_VALUE_SPANS.md)
also passes independent review for the dyadic application. It extends
the residue interface to columns Norm(F_j)/g_j where F_j is a product
of at most k nonzero linear forms and g_j is the already acquired EXACT
Gaussian value-ideal generator of that product. It does not assume that
an arbitrary divided linear combination retains this representation.

At an E-prime p, normalize each form by its image-ideal valuation, using
a common local basis of L and a local uniformizer. Each resulting linear
form has integral coefficients and a unit coefficient. Its product
Ftilde_j has extra fixed-divisor valuation delta_j. For q=Norm(p)>k,
the product is nonzero on a grid of k+1 field elements per coordinate,
so delta_j=0 and the finite-field theorem applies. For q<=k the local
expectation bound gives delta_j<k_j/(q-1)<=k/(q-1) for every nonconstant
column. Consequently the common T=ceil(k/(q-1)) satisfies
T>=delta_j+1. Constant columns are direct.

Enumeration of L/p^T L determines every normalized leading residue
Ftilde_j/pi^delta_j mod p: at excess valuation it is zero; at minimum
valuation it is the exact leading product. The shared table has
q^(RT)<=exp(O(kR)) entries. Primitive maps need not be independent.
Both the minima and a residue attaining each minimum are acquired.

The global norm's valuation at rho is the sum, over p above rho, of
residue-degree times local valuation. Because g_j is the exact value
ideal generator, its rho valuation is exactly the sum of these local
minima, including the individual form-image valuations. It follows that
the residue of Norm(F_j(x))/g_j is a fixed nonzero scalar gamma_j times
the product of the normalized local residue norms. A local excess
valuation makes both sides zero. At simultaneous minima both sides are
nonzero. Local norm reduction includes the ramification exponent.

Module CRT combines one minimizing residue at every p above rho into
an actual x_j in L. Evaluating the original normalized column at x_j
and dividing by the known nonzero product of local residue values
therefore determines gamma_j exactly. This needs one explicit word and
one norm evaluation per column, not an oracle for a local norm unit or
a short word. The CRT modulus, representatives, local coefficients and
norm evaluations have their written bit costs charged. Hadamard
composition of the joint local value spaces then acquires the joint
primitive-bank residue span.

The stated exp(O(kR))*poly(P,[E:Q],written bits) cost has the intended
dyadic-field scope: odd primes are unramified, and at rho=1+i the base
residue field is F_2, where any positive ramification power is the
identity on residue values. For a general non-dyadic ramified extension,
the large-q branch must separately charge the increased local polynomial
degree k*e', where e'=1+((e-1) mod(Q-1)). The residue formula remains
valid, but this additional degree must not disappear from its cost.

The accompanying Smith-index acceptance criterion also checks. If E is
a nonsingular matrix of actual evaluation rows and M the full value
module, then E generates a submodule of M. At a prime rho, with residue
rank r and d columns,

    d-r <= v_rho(det M) <= v_rho(det E).

Thus r=d or equality v_rho(det E)=d-r certifies the complete local dual
using at most one annihilator division layer. Passing every prime of
det E gives the full integer-valued coefficient lattice by localization.
It remains an acceptance criterion with explicit declines. For example,
over Z[i] the individually primitive columns X and X+rho^2 Y have value
module with Smith factors 1,rho^2. Their first residue rank is one, but
the determinant valuation is two. This simple case demonstrates why
first-layer acquisition alone cannot silently justify all deeper
multicolumn divisions.

## Large multiplicities: every minimizer and the full residue function

The added distinct-factor corollary also passes independent review.
Positive weights are essential. At any residue-recursion node, the
remaining affine forms have primitive linear coefficient rows. Their
weighted minimum is strictly less than the sum W of active weights.
The branch in which all active forms vanish costs at least W before
any later contribution, so no minimizing continuation can use it.

This applies to EVERY global minimizing word. After fixing any prefix
of such a word, its remaining coordinates must minimize the residual
subproblem: replacing them by a better continuation would preserve the
valuations of already dropped factors and decrease the global cost.
Thus at least one active factor drops at each residue decision. With
at most t active distinct factors initially, every minimizing word has
each primitive-factor valuation at most t-1. The argument is stronger
than existence of one shallow representative in a minimum catalog.

It follows that the divided product residue is determined on all of
L/p^t L. If any primitive factor is zero modulo p^t, every lift has a
factor valuation at least t and therefore fails to attain the weighted
minimum; its normalized product residue is zero. Otherwise every factor
valuation and leading unit is known exactly from this precision. The
weighted sum is compared with the acquired minimum. A larger sum gives
zero, while equality gives the product of the leading units to their
positive written powers. These are exhaustive cases, and a smaller sum
would contradict the certified minimum.

Consequently the shared small-q table acquires the COMPLETE normalized
residue function, not only its minimizing points. For q<=t its size is
q^(Rt)<=t^(Rt); leading-unit powers have polynomial cost in the binary
weight lengths. With the previously charged local arithmetic and prime
list this gives t^{O(tR)} search work independent of numerical total
multiplicity. For q>t the extra fixed divisor is zero and the powered
finite-field bank still carries its numerical degree cost. Explicit
divisors, calibration evaluations and contracted outputs may likewise
have bit length proportional to that degree. Nothing in this corollary
removes those charges or covers a general divided linear combination.
