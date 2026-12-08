# Complete local value modules for bounded trace-product representations

A supplied bank with a bounded number of normalized trace factors admits
complete dyadic value-module acquisition at arbitrary output precision.
Precision enters polynomially, not in a support exponent. Coordinate
norm characters and their conjugates can be included. A logarithmic
representative-grid argument reduces ALL nonunit inputs to a fixed
quasipolynomial number of valuation strata, independently of precision
and original coefficient height.

This is an operation for a WRITTEN representation. It does not prove that
arbitrary normalized norm jets, or their later divisions, possess such
a representation. It does not bypass the exponential affine-norm action
span or establish uniform SVP certificate coverage. No experiment is run.

## Input and degree

Let A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], pi=1-zeta_(4e), with e dyadic.
Write tau=Tr_(B/A)/e and N=N_(B/A). The common input is x in B^R.
Give P polynomial columns as written sums of expressions

    c * chi_(gamma,delta)(x) * product_(l=1)^v tau(H_l(x)),
    chi_(gamma,delta)(x)
       = product_r N(x_r)^gamma_r conjugate(N(x_r))^delta_r. (1)

Exponents are nonnegative binary integers. The H_l are explicit local
polynomials over the written cyclotomic field; tau(1)=1 pads products to
a common v. The OUTSIDE scalar c lies in Q(i), hence in Frac(A), whereas
the coefficients inside H_l may lie in E. Known local denominators are
retained. Thus the displayed columns are Gaussian-valued. Allowing an
outside scalar in E would require a different, explicitly descended
output module and is not silently included. All arithmetic and output
bits are charged.

Let M count the UNION of local monomials appearing after expanding all
the H_l; one may take M<=binomial(R+D,D). A circuit is permitted only
with this expansion cost charged. Let C_0 count the union of written
character patterns (gamma,delta) across the bank. The number of output
sum terms is also charged. Let D
bound TOTAL ordinary physical degree, including the norm-character degree
e*sum_r(gamma_r+delta_r) and all trace-factor degrees. Numerical D is charged.

Fractional coefficients and later rational mixtures are handled by known
denominator clearing and a corresponding output-precision shift. Neither
the degree nor the input-stratum count changes with that shift.

## A finite linear feature representation

For each character pattern and monomial tuple alpha_1,...,alpha_v, use

    chi_(gamma,delta)(x)
        * (x^alpha_1 tensor_A ... tensor_A x^alpha_v)
        in B tensor_A ... tensor_A B.                       (2)

The direct sum has A-rank at most L=C_0*(eM)^v. Products of traces
are A-linear functionals on it: apply tau after coefficient multiplication
in each tensor slot. Expanding the H_l supplies an explicit output map
to the bank, integral after the declared denominator clearing.

Coordinate multiplication x_r -> u_r x_r, for u in (B^*)^R, acts on a
block by tensor products of multiplication by u^alpha_l, times the scalar
chi_(gamma,delta)(u). These are invertible A-linear maps. Norm characters
add diagonal scalars, not tensor dimension. Use A-modules, NOT B-modules:
a B-span before applying tau could introduce values not in the actual
base-ring span.

## Unit generators and exact orbit-module acquisition

At output precision rho^T, input units modulo pi^(eT) suffice. Since
the residue field of B is F_2, the elements 1+pi^j, 1<=j<eT, generate
B^* modulo 1+pi^(eT)B: they cancel each successive principal-unit digit.
Use this list in each source coordinate. There are at most R(eT-1)
generators, acquired without enumerating the group.

For a fixed base point a in B^R, start with the A-span of its feature
vector (2), modulo rho^T. Close under the generator action matrices,
compressing by exact finite-ring module normal forms. The ambient length
is LT, so at most LT strict enlargements occur. Positive generator
products include inverses in the finite group. Equivalently, an injective
generator action on a stable finite submodule is bijective there.

The result is exactly the A-span of features at a*(B^*)^R. Apply the
integral output map to acquire the bank's exact value module on that
orbit. Action matrices, module normal forms and field norms have polynomial
cost in L,e,R,T and written heights. Exponentiation uses binary exponents.
No numerical enumeration of multiplicities is required.

An exact acquisition certificate can record the initial feature vector,
the final module basis and its normal form, and membership of every
generator image of that basis. These prove that the entire orbit lies
in the proposed module. A straight-line provenance DAG using A-linear
combinations and generator actions proves the reverse inclusion. The
DAG does not expand the unit group. Applying the recorded output map
certifies the resulting value module and its dual divisions.

## All nonunit strata without a precision-dependent exponent

The [logarithmic representative-grid lemma](TEICHMULLER_DIGIT_VALUE_MODULES.md)
applies to EVERY polynomial of physical degree at most D, including
fractional polynomials. Put

    u=ceil(log_2(D+1)),    a=2eu.

Any complete representatives of B^R modulo 2^u B^R generate the complete
A-value module, at every precision. Since 2^u B=pi^a B, the set

    S={0} union union_(0<=j<a) pi^j B^*

contains complete representatives of B/pi^a B. Therefore values on S^R
span the ENTIRE value module on B^R. The reverse inclusion is automatic,
since these are actual input subsets. This is not an approximation by
small valuations.

There are at most (a+1)^R valuation patterns. For each choose a_r=0 or
pi^j as its base coordinate, and apply the preceding unit-orbit operation.
Zero coordinates cause no difficulty: x^0=1 and positive powers vanish.
Intermediate tensor entries are actual features of that stratum. Sum the
resulting output modules.

This gives exact values modulo rho^T with cost

    (1+2e ceil(log_2(D+1)))^R * poly(L,e,R,P,T,written bits). (4)

In particular the number of valuation strata does NOT contain T or an
original-height denominator. For known fractional mixtures, increase raw
output precision by the known denominator shift and apply the matrix
afterward. The representative-grid lemma still uses degree D, not that
shift. Constant-degree-zero banks are handled directly.

## Exact identities in the same structural budget

The required physical identity quotient is priced, not assumed as an
oracle. After extending to the cyclotomic splitting field,

    tau(H(x))=(1/e) sum_sigma sigma(H)(sigma(x)),

where sigma runs through the e relative embeddings. A product of v
traces expands into at most (eM)^v embedding monomials. Coordinate norm
characters are SINGLE monomials in the relative and conjugate embedding
coordinates, even when their exponents are large.

Merge identical exponent vectors and perform exact linear algebra on
the coefficient rows. The complete absolute embedding change is
invertible in characteristic zero, so scalar extension preserves the
physical polynomial rank. This acquires an independent column subset
and all dependencies. Their coefficients lie in Q(i); membership there
and each displayed identity can be checked exactly in the cyclotomic
coefficient representation. Denominators and large exponent bit lengths
are retained and charged.

## A deterministic precision supplier for full saturation

Quotient the exact identities, retain h independent columns, and clear
a known common scalar denominator so all ordinary physical coefficients
are Gaussian integers. Write M_val for their A-value module. Ordinary
interpolation proves that evaluations on

    {0,...,D}^{2eR}

have rank h: a degree-at-most-D polynomial vanishing on this entire
grid is zero. Consequently some h evaluation rows form a nonsingular
Gaussian-integer matrix E_0. We do NOT enumerate this grid or acquire
that particular minor.

Instead acquire a uniform archimedean bound 2^V for every bank value on
the grid directly from the written expression. Every conjugate of each
source has magnitude at most 2e(D+1). Bound monomials by their degrees,
traces by their normalized averages, norm characters by products of
conjugates, and sums by their written term counts. This supplies V with
a fixed polynomial dependence on the original coefficient heights and
numerical degree D; all structural representation sizes are charged.

Gaussian Hadamard gives

    v_rho(det E_0) <= log_2 |det E_0|^2
                  <= 2hV + h log_2(max(1,h)).

For example take the integer

    b = 2h ceil(V) + h ceil(log_2(max(1,h))) + 1.

The adjugate identity then yields

    rho^b A^h subset row_A(E_0) subset M_val subset A^h.

Run (4) at T=b+1. Lift its finite module and adjoin rho^T A^h; the
result is EXACTLY M_val, because this added module was already contained
in M_val. Its local dual, followed by the recorded denominator and
dependency transforms, is the complete integer-valued polynomial lattice
in the supplied span. This also handles any further divided mixtures
within that span. No factorization, unknown rank oracle, random supplier,
or physical-grid enumeration is used.

For R and v polylogarithmic, and numerical D, M, C_0, P and the written
term count quasipolynomial, the resulting cost is quasipolynomial in the
structural parameters times a FIXED polynomial in original coefficient
height. The depth b enters polynomially. Binary encoding of a norm
character exponent does not by itself remove the numerical-D cost in
this precision supplier; large output values and exponent-dependent
valuation bounds must still be priced.

## Representation boundary and provenance

After splitting E over Q(i), each tau(H) is a sum of polynomials in one
embedding block. A product of at most v such traces has no monomial
touching more than v blocks. Therefore the exact polynomial N(z), which
touches all e blocks, needs v>=e in the PURE trace-product model. This
argument permits arbitrary local polynomial degrees and coefficients,
but no hidden conjugates or norm operators inside H.

The explicitly supplied coordinate norm characters in (1) separately
include N(x_r). They do not include N(x+y) or N(1+x) automatically.
The exponential affine-norm orbit-span issue remains. The theorem is
complete for its representation, not a bounded-trace rewrite theorem
for every norm bank or an unconditional SVP capture theorem.

The unit-generator/module-closure method is the same finite-module
mechanism as [the unit-order theorem](DYADIC_UNIT_ORDER_VALUE_MODULES.md).
The nonunit step uses the existing logarithmic representative lemma,
and the exact identity quotient uses the already written compact tensor
contractions' embedding expansion. Root supplied the deterministic
minor-existence/height precision bound; proof_audit supplied and checked
the tensor action and nonunit-stratum integration. No numerical run was
performed.

## Exact low-index coordinate polarizations

There is a useful high-physical-degree corollary when the leading forms
are ACTUAL source coordinates. Consider N(x+Ty)^s, with x,y among the
independent coordinates of B^R, and coefficient index h<=J. On x!=0,

    N(x+Ty)^s = N(x)^s exp(
        es sum_(k>=1) (-1)^(k+1) tau((y/x)^k) T^k/k).

The coefficient of T^h is a sum over partitions sum k m_k=h of

    N(x)^s (es)^w product_k tau((y/x)^k)^m_k
       * product_k (-1)^((k+1)m_k)/(k^m_k m_k!),
    w=sum m_k<=h.                                         (5)

On x=pi^a u, y=pi^b v with u,v units, each trace in (5) is a
trace of the Laurent monomial pi^((b-a)k) u^(-k)v^k.
Negative exponents are now evaluated ONLY on units. The feature/action
construction extends verbatim: multiplication by u^(-k) is an invertible
A-linear multiplication matrix, and known powers of pi are recorded
as scalar coefficient denominators before applying the output map.
Use the original POLYNOMIAL degree D=es in the representative-grid
argument; no claim that a rational Laurent function has that grid lemma
is needed. The Laurent formula is only a chartwise implementation of
the original polynomial evaluations.

For exact identities, merge the Laurent embedding monomials on the
dense unit torus. Equality there is equivalent to equality of the
original physical polynomials: multiplying by a common monomial
denominator preserves rank, and the torus is Zariski dense. This prices
the dependency quotient without expanding the high-degree norm power.

For the deterministic height supplier, bound the ORIGINAL polynomial
coefficient, not a Laurent expression near a zero denominator. On the
physical grid, every conjugate of x and y has magnitude at most
U=2e(D+1). The coefficient-l1 norm in T of a mixed norm product is at
most (2U)^(e sum_i s_i), so each B_h satisfies this same bound. Products,
written sums, and recorded scalar divisions add their explicitly
charged height factors. This gives the required V even at x=0 or y=0.

At x=0 the coefficient is zero unless h=es, when it is N(y)^s.
At y=0 it is zero unless h=0, when it is N(x)^s. These branches include
the origin and all endpoints explicitly. Products and mixed families
with total coefficient-index budget J have at most J trace factors.
Known divisors such as es/gcd(es,h) are scalar transforms and can be
followed by COMPLETE further saturation of their supplied span.

For several coordinate pairs sharing the common R sources, first
collect their logarithms: the trace polynomial at index k is a sum of
s_i times coordinate Laurent monomials of exponent size at most k.
The union of possible Laurent monomials has at most (2J+1)^R elements;
partition expansion costs exp(O(J log(J+1))) times the written family
size and exact coefficient arithmetic. Binary weights affect scalar
bit heights through O(J log(max s_i)), and their unit-action powers
are computed by repeated squaring. Thus the trace-factor count depends
on J, not on e or the multiplicities.

This gives all-precision acquisition and complete subsequent divisions
for low-index, potentially high-degree coordinate polarizations, with
the numerical original degree D and output heights still charged by
the precision supplier above. It is QP times fixed-polynomial original
height when J,R are polylogarithmic and numerical D is QP. It does NOT
establish a uniform poly(log s_i) precision bound for arbitrarily large
binary weights. Nor may arbitrary correlated forms ell_1(x),ell_2(x)
be substituted for independent coordinates without separately pricing
their joint input image. An acquired integral coordinate isomorphism
is sufficient; a mere rational chart with a nontrivial image lattice
is not automatically sufficient.

For comparison, N(1+T ell(x))^s at index h already has physical degree
at most h. Its similar Newton expansion has <=h trace factors and
poly(log s) coefficient heights, but ordinary low-degree physical
interpolation already prices that case. It is not claimed as a new
high-degree coverage theorem.

## Final review

Root independently read and checked the complete main theorem and the
coordinate-polarization corollary. The scalar-output, union-support,
dense-unit identity, and original-polynomial height qualifications above
record that review. No source execution or numerical experiment was
performed for this theorem.
