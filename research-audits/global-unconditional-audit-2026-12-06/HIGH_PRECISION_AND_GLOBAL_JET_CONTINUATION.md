# Higher precision and global norm-jet saturation

The subsequent [projective-tensor continuation](SPARSE_PROJECTIVE_TENSOR_CONTINUATION.md)
prices complete binary product divisors through small universal residue
trees and acquires tensor multiplicities by convex optimization. The
practical compiler below is now complete, with its final results retained.

This continuation advances the acquisition of arithmetic corrections.
It gives a uniform higher-precision support bound, a precision-efficient
operation for exact bounded-trace representations, and complete GLOBAL
value saturation for low-index coordinate norm jets. These are proved
operations for specified banks. The unrestricted exact-SVP goal remains
open: no uniform theorem yet forces a successful bank and useful
minimum-bearing readout within the required total budget.

## Beyond the two retained layers

The [higher-precision theorem](HIGHER_PRECISION_POLYNOMIAL_NORM_JETS.md)
continues the [previous two-layer checkpoint](SPARSE_NORM_JET_SECOND_LAYER_CONTINUATION.md).
Let A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], and give integral affine
B-linear coefficient forms on a common source z in B^R:

    F_i(T,z)=sum_j f_ij(z) T^j,
    product_i N(F_i(T,z))^s_i=sum_h b_h T^h,
    Phi_h=b_h / [eg/gcd(eg,h)],  g=gcd_i s_i.

The trace derivative proves these specified divisions coefficient-integral.
Binary weights are allowed. The numerical parameter degrees, written
factor counts and output representations remain charged.

For a product of at most v such jets, modulo 2^a the Boolean degree on
the 2aeR physical pi-coordinate bits is at most

    d_a = 2R + [2(a-1)+v]*(log_2(e)+1).                    (1)

The key valuation is not inherited physical degree. A Newton partition
with w traces has 2-adic scalar valuation at least w-1; for a proper
characteristic coefficient its valuation is at least w. Multinomial
carry valuations then bound high-support coefficients. After fixing the
common low 2R bits, every nonconstant high-support coefficient of a raw
norm is even. This gives a multiplicatively stable filtration, so large
binary powers do not multiply the support exponent.

Characteristic four is handled explicitly. Coefficient extraction uses
Frobenius only modulo two, then lifts by repeated squaring. Literal
coefficient powers give carry width O(2^a eK), where K is the sum of
numerical parameter degrees. The odd multiplier in the derivative
branch must actually be inverted at higher precision. Thus exact
low-support evaluation acquires the entire A/(2^a) value module at cost

    P*(1+2aeR)^O(d_a) * poly(2^a e(K+1), written bits).     (2)

This is QP(conductor)*poly(original height) for polylogarithmic a,R,v
and QP numerical degrees and bank size. It is NOT polynomial in
unrestricted a.

Random acquisition has a proved mass bound rather than an assumed
inlier fraction. Every nonzero maximal-submodule test M->F_2 has Boolean
degree at most d_a. There are at most 2^P such tests, by Nakayama and
dim(M/rho M)<=P. Hence O(2^d_a(P+log(1/epsilon))) uniform samples
generate the whole module with probability at least 1-epsilon. The
ambient module at characteristic four is not incorrectly treated as
an F_2-vector space; exact low-support evaluation certifies completeness.

A new linear combination known to be divisible by rho^b can be divided
and its residue acquired whenever b+1<=2a. Its Boolean coefficients are
finite differences of divisible values. Repeated linear divisions in
the original span are therefore priced by their TOTAL depth. Products
after division change the product count and denominator depth; neither
is free. The [independent review](HIGHER_PRECISION_NORM_JET_INDEPENDENT_AUDIT.md)
checks the filtration, extraction and sampling arguments.

## Complete local modules with polynomial precision cost

The complementary
[trace-product theorem](ALL_PRECISION_TRACE_PRODUCT_VALUE_MODULES.md)
handles written sums of

    c * product_r N(x_r)^gamma_r conjugate(N(x_r))^delta_r
        * product_(l=1)^v tau(H_l(x)),  tau=Tr/e,

with c in Q(i) and local polynomials H_l over E. Coordinate norm
characters are explicitly included. For C_0 character patterns and M
local monomials, an A-linear tensor feature space has rank at most
C_0*(eM)^v. Unit multiplication acts linearly on it. Acquired principal-
unit generators and exact finite-ring module closure therefore price
all unit values with POLYNOMIAL dependence on requested precision.

The nonunit step is also complete. For physical polynomial degree D,
the logarithmic representative-grid lemma reduces all inputs to at most

    (1+2e ceil(log_2(D+1)))^R

valuation patterns, independently of output precision and original
coefficient height. Unit actions handle every pattern, including zero
coordinates. A deterministic minor-existence and archimedean height
bound supplies sufficient precision for full local saturation; it does
not enumerate the physical grid or assume a favorable sample.

Thus exact dependencies and ALL further divided linear mixtures in this
written span are acquired with fixed-polynomial height dependence when
R,v are polylogarithmic and the numerical degree/representation sizes
are QP. This removes precision from the support exponent for this
representation. It does not prove that arbitrary norm banks admit a
bounded-trace rewrite. Pure trace products touching fewer than e embedding
blocks cannot equal the full field norm; coordinate norm characters
handle that particular norm separately but do not automatically include
arbitrary affine norm correlations.

## High physical degree with low coordinate index

There is an exact transition into the preceding representation for
low-index COORDINATE polarizations. On nonzero coordinate strata,

    N(x+Ty)^s
      =N(x)^s exp(es sum_(k>=1) (-1)^(k+1)
                       tau((y/x)^k) T^k/k).

The coefficient at h uses at most h traces. Products with total index
budget J use at most J. Variable denominators are Laurent monomials
in units on each stratum; known powers of pi are recorded separately.
Zero-coordinate branches shift indices or give direct norm characters.
The representative-grid argument uses the ORIGINAL polynomial degree,
so it is not mistakenly applied to a rational Laurent function.

For genuine coordinate polarizations, even a coefficient of small index
h generally has physical degree es. This is the high-degree regime
served by the transition. In contrast, the h-th coefficient of
N(1+T ell(x))^s has physical degree at most h. Ordinary low-degree
physical interpolation already prices that latter case; it is not
claimed as new high-degree coverage. Numerical es remains charged in
the high-degree precision supplier.

## Global saturation, including nonfree modules

The [global theorem](GLOBAL_LOW_INDEX_NORM_JET_SATURATION.md) now
composes this dyadic procedure with the existing unramified one. Start
from the original O_E-module L. Choose R GLOBAL lattice words lifting
an F_2-basis of L/pi L. Nakayama proves that they form a dyadic local
basis, so their E-linear coordinate map identifies the completed
module with B^R. Global freeness or a principal ideal is not assumed.
At odd primes retain the actual acquired local image and its basis.

Acquire identities and an independent bank, then clear a known global
Gaussian denominator. Capped sampling of actual integer lattice words
produces a VERIFIED nonsingular evaluation matrix E_0 with a declared
failure bound. Its determinant identifies a finite complete set of
relevant Gaussian primes. Quantum integer factorization, primality and
product verification acquire that set, including both split-prime
orientations. At p, precision v_p(det E_0)+1 determines the complete
local module. At omitted primes the evaluation matrix is invertible.

At the dyadic prime use the coordinate Laurent-trace operation. At odd
primes interpolate each coefficient over its FULL parameter degree.
There are at most J positive-index parameters and a QP product grid.
Every grid column is a raw norm of a written product polynomial. The
existing all-precision unramified algorithm accepts correlated forms
after an acquired local-basis substitution. Combine raw block modules
by CRT/Hadamard products FIRST, then apply coefficient extraction,
normalization and scalar changes at sufficiently shifted precision.
Interpolation before the global block product would be incorrect.

Gaussian HNF intersects the exact local value lattices; the bilinear
evaluation dual gives the complete global integer-valued polynomial
lattice in the declared rational span. Coordinate, interpolation and
written scalar denominators are all charged. The physical degree and
the full interpolation degree are distinguished; both are QP in the
stated genuine-coordinate regime.

For polylogarithmic R,J and QP numerical degrees/explicit bank sizes,
this is quantum-assisted QP(conductor)*poly(original bits), including
nonfree L and every subsequent divided linear mixture in the span.
Accepted normalization is exact. Capped suppliers can return no output;
that failure is not an SVP exclusion. No quantum implementation or run
is claimed. The [independent global audit](GLOBAL_LOW_INDEX_NORM_JET_SATURATION_AUDIT.md)
checks domains, prime acquisition, dependency transport and all costs.

The three operations are complementary:

| Operation | Written bank | Precision scope |
| --- | --- | --- |
| Higher-precision sparse acquisition | Arbitrary-parameter affine norm jets and bounded products | Explicit cost (2); QP at polylogarithmic total depth |
| Exact trace/unit-action acquisition | Bounded trace products plus coordinate norm characters | Polynomial precision cost; complete dyadic saturation |
| Global low-index coordinate acquisition | Locally checked coordinate polarizations, total index J | Complete global saturation, with charged quantum factorization |

## Socratic checks retained in the proof

**Root:** Can another division be handled without inheriting an enormous
physical-degree or denominator bound?

**Peer and auditor:** Newton-partition valuations and Boolean carry
valuations give (1). Raw norms are even in every nonconstant high-input
coefficient. This filtration survives arbitrary powers, while the
characteristic-four coefficient extractor pays an explicit 2^a cost.

**Root:** Does this make arbitrary precision cheap?

**Peer:** No. The norm-power fixed-divisor examples have depth growing
linearly with their numerical degree. The generic sparse algorithm
prices that depth; it does not bound it uniformly by polylogarithms.

**Auditor:** A supplied bounded-trace representation admits a different
unit-action algorithm with polynomial precision dependence. The
logarithmic representative grid covers all nonunit strata as well.

**Root and peer:** Low-index coordinate jets enter that representation
exactly. Global dyadic basis selection, complete odd-prime interpolation,
and the finite determinant-prime supplier then give full normalization.
The successful SVP-bank selection theorem is still a separate obligation.

## Completed sparse-divisor compiler

The new [compiler](joint-divisor-geometry-compiler/README.md) completed
its single sealed run with independent checking in 1.154209167 seconds.
It starts from original G,J only, recognizes an existing metric family,
and constructs its six-factor dictionary. All 6 singleton and 15 pair
subsets fail the first residue test. Exactly 8 of the 20 triples pass;
their 4 complementary partitions supply a choice without a supplied
divisor or partition. Tensoring the two acquired rho divisions gives
the product division by rho^2, unit-equivalent to division by 2.

For M=2^64 the raw geometric scores at relative degrees m=2,4 are
16/9 and 256/81; the acquired divisions improve them to 4/9 and 64/81.
Both now pass the strict bound. The compiler constructs all six
saturated original-coordinate line children in each case, proving exact
minimum 2^65. At m=8 the divided score 16384/6561 still fails and the
answer remains UNKNOWN. A valid unsupported metric also remains UNKNOWN.

The independent checker uses recursive quadratic field norms and a
different diagonal-coordinate kernel contraction. Main-case checking
uses 306 field norms; the corruption checks bring the total to 510.
A complete 6,561-word reference for the first input contains exactly
the origin and eight minima through the cap; inverse-Gram bounds prove
that reference is complete. Three corruptions are rejected. All 13
frozen hashes and 10/16 initial/final inventory entries match in the
[read-only post-review](joint-divisor-geometry-compiler/INDEPENDENT_REVIEW.md).
No old solver, checker or reference was imported or rerun.

The family and its minimum already have earlier SOS and tensor-power
proofs. This establishes sparse value-division acquisition, transport
into the geometric kernel, and finished line readout for that family.
It does not establish a new hard family or uniform certificate coverage.
The measured seal/input/hash acquisition adds 0.002743208 seconds outside
the wrapper; nested producer/checker times must not be added again.

## The remaining uniform exact-SVP theorem

Full value saturation removes an arithmetic acquisition gap for the
declared spans. It does not force an integer polynomial with a strict
whole-ball bound, a useful PSD boundary, or a decoded proper E-linear
locus. Nor does it supply a universally successful coordinate change or
low-index bank. The exact representation hypotheses in the table cannot
be dropped because another bank is sparse or presented as a tensor.

The global requirement is still: for every marked input and relevant
cap, acquire banks, tensor products and arithmetic corrections whose
certified output either excludes the cap or gives a priced readout
containing a required minimum, while controlling ALL failed proposals,
degrees, support, precision, coordinate changes, branch counts and
recursive rank/field descent. Below-minimum caps require certified
resolution too. The whole process must fit
QP(conductor)*poly(original bits).

Isolation proves a small true minimum locus in appropriate coordinates;
polynomial rigidity can decode certain acquired relations. Neither
forces the affordable corrected bank to capture those relations.
Likewise the fixed-bank normalization theorems do not by themselves
give a uniform rank-cut theorem. This continuation narrows the remaining
obligation without claiming that it has been met.

## Review and record status

Root and proof_audit independently checked the higher-precision theorem.
The peer full-read the all-precision trace-product theorem, including its
deterministic precision supplier and coordinate Laurent branch. The
peer independently checked the complete global composition; its global-
lift clarification is incorporated in the theorem. The linked source
notes and audits contain the exact scope and derivations.

The peer created the mathematical integration draft; root filled the
practical section only after reading the completed run and independent
results. Practical_check implemented the producer, proof_audit supplied
the independent checker, and both reviewed the other's source before
sealing. The read-only post-review preserves all frozen artifacts and
both UNKNOWN outcomes. The global goal remains active and unproved.
