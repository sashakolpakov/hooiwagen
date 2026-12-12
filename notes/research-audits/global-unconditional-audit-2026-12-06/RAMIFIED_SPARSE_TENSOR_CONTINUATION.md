# Sparse ramified tensors and complete two-coordinate corrections

The later [norm-coefficient and exact-readout continuation](SPARSE_NORM_JETS_AND_EXACT_READOUT_CONTINUATION.md)
adds complete randomized coefficient acquisition, uniform sparse residues
after trace division, and the exact energy-44 fallback. This note retains
its earlier scope and frozen full-cap UNKNOWN result.

The global unconditional quasipolynomial exact-SVP goal remains open.
These new arithmetic operations and the bounded numerical experiment do
not count as completion. Conditional or restricted-family results remain
separate from the requested theorem.

The later [two-layer linearization](DYADIC_TWO_LAYER_NORM_LINEARIZATION.md)
also gives a UNIFORM small-support guarantee within its precise scope.
The relative norm induces a ring isomorphism B/pi^2 -> A/rho^2: trace
divisibility makes the norm additive modulo 2, and N(pi)=rho. For R local
variables, a linear norm bank therefore has a complete two-layer value
module given by an R-by-P matrix. Its entire congruence kernel is generated
by rows supported on at most R+1 columns, including torsion at precision
two. No favorable random index is assumed. General raw polynomial norm
banks reduce to 4^R evaluations at this precision. Further divisions can
require more precision; this does not yet bound all later layers.
The [independent audit](UNIT_ORDER_AND_TWO_LAYER_INDEPENDENT_AUDIT.md)
checks this sparse generating theorem and the unit-order construction below.

## Exact acquisition on small Boolean supports

Write A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], pi=1-zeta_(4e), with e
dyadic. The [ramified Boolean theorem](RAMIFIED_BOOLEAN_NORM_VALUE_MODULES.md)
implements the user's sparse-subset tensor direction at output precision T.
If z is integral of degree at most k in Boolean variables, then

    Norm(1+pi z)=sum_S c_S b_S,
    v_rho(c_S)>=max(1,2 ceil(|S|/k)-2), S nonempty.

Only supports of size at most k ceil(T/2) are needed modulo rho^T.
Boolean differences on those subsets recover the ENTIRE joint value
module of the large input grid, including torsion. The support cutoff
is independent of the ramification degree. This is exact compression,
not a claim that one randomly selected tensor index is likely to work.

The proof combines trace divisibility with Kummer valuations. Its
exponential is formal in an auxiliary variable and truncated at degree e;
it does not discard torsion units through an analytic logarithm. Root and
auditor checked the peer's proof; the [independent audit](RAMIFIED_BOOLEAN_NORM_INDEPENDENT_AUDIT.md)
records the trace, grid, normalization and support arguments.

For P raw norm columns of local degree k in R variables the cost is

    2^(RT) (2+eR log(ek+1))^O(kT) poly(P,e,T,written bits).

Primitive-normalized products with at most t distinct affine factors
admit a stronger bound. Every near-minimizer with weighted valuation
excess below T has active factor valuations below t+T. One common
partition modulo pi^(t+T) therefore suffices. On retained cells the
weighted unit products have Boolean support degree at most
floor(3(T-1)/2), independently of multiplicities. With maximum weighted
degree K the cost is

    2^(R(t+T)) (2+eR log(eK+1))^O(T)
      * poly(P,e,T,log K,normalization/input/output bits).

This is quasipolynomial when R,t,T are polylogarithmic and numerical K
is at most quasipolynomial. Unrestricted binary weights still incur
(log K)^O(T), and expanded output bits are charged. An arbitrary divided
mixture need not be a primitive product: denominator rho^b can require
precision T+b, which remains in the structural exponent.

## Complete corrections without a precision loop

The [global odd-prime construction](GLOBAL_ODD_NORM_VALUE_SATURATION.md)
acquires ideal-weighted coefficient modules for a written norm bank,
including nonfree modules. Relative Fourier inversion proves

    d^D C' subset C subset C',       d=[E:Q(i)], D=dk.

C is the physical coefficient module; C' is acquired by compact
Hadamard products and Gaussian normal forms. Since d is dyadic, C=C'
at every odd Gaussian prime. After this normalization only primes of
norm at most k need further correction; precision v_rho(D!)+1 suffices
there. The earlier unramified contraction acquires their complete local
modules. No factorization of a large sampled determinant is needed.

At two, the [exact scalar relative-norm image](DYADIC_RELATIVE_NORM_IMAGE_MODULES.md)
retains Gaussian phase:

    H_m={0} union union_(v>=0) rho^v U_m,
    U_m={u in A^*: u bar(u)==1 mod 2^m}.

Polynomially many unit cosets and valuation strata, with exact Newton
sampling, acquire every bounded-degree scalar value module.

The [two-coordinate theorem](DYADIC_TWO_NORM_COORDINATE_MODULES.md)
extends this to two shared linear norm coordinates. Their acquired
local linear image is dependent or, after normalization, has the form

    {(u,a u+pi^b w): u,w in B}.

For r=v_pi(u)<b its norm image consists exactly of

    (rho^r U,Norm(a)rho^r U V),
    U in Norm(B^*), V in Norm(1+pi^(b-r) B), independently.

The tail is rho^b(H_m x H_m), including zero axes. Principal-unit norm
groups have polynomial-sized shallow descriptions; for d>2e,

    Norm(1+pi^d B)=1+rho^(2 log_2(e)+floor(d/e)) A.

Four-variable Newton sampling on each acquired coset pair generates the
whole polynomial value module. Cost is polynomial in e, degree, bank
size, b and original written bits, with no exponential precision loop.
Arbitrary divided mixtures and conjugate features are covered locally.

For holomorphic polynomials in these two norm coordinates, composition
with the odd theorem acquires the complete GLOBAL integer-valued
polynomial lattice in the written span. First acquire the global image
of the two forms, of E-rank at most two regardless of original rank.
Zero/dependent forms use scalar branches. This is complete acquisition
for the declared bank, not uniform successful SVP certificate capture.
Global conjugate features require a separate odd-prime argument.

That argument was subsequently completed in the
[odd-prime conjugate extension](ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION.md).
Use all absolute embeddings and ordinary integer physical coordinates;
Fourier inverse denominators divide 2e. At inert rational primes the
carry computation alternates holomorphic and conjugate factors along
the full p-Frobenius orbit and descends to the Gaussian base. Different
layers preserve the same carry bound. The shortcut is p>k, so only
rational odd p<=k need additional correction. Root and auditor checked
the proof. Thus the global pair result now INCLUDES conjugate features,
with the same polynomial original-height dependence. The general
high-precision dyadic joint-bank and SVP coverage questions remain.

The [combined independent audit](GLOBAL_AND_DYADIC_PAIR_NORM_AUDIT.md)
checks the odd, scalar dyadic and pair constructions, including image
compression to rank at most two and exact transport of divided mixtures.

## Large depth is real; compact image processing can handle it

The [unit-order construction](DYADIC_UNIT_ORDER_VALUE_MODULES.md)
gives another precision-efficient joint operation. When the acquired
coordinate lattice is a full unital B-order in B^t, its unit group has
at most etT acquired generators relevant modulo rho^T. Coordinate-norm
monomials turn multiplication into Hadamard multiplication, so their
value module is acquired by closure with at most PT strict length gains,
without listing the group. A conductor coset and a Newton determinant
bound then give the complete value module at all precisions, including
conjugates and arbitrary divided mixtures, in QP(n)*poly(original bits)
for polylogarithmic t and quasipolynomial numerical degree/bank size.

The multiplicative order condition is checked on the input. This theorem
covers its UNIT stratum; arbitrary linear images and nonunits require
additional work. Translating arbitrary words into units changes their
norm observables and does not automatically preserve the Hadamard action.
This is a new complete operation within a testable family, not a proof
of uniform SVP coverage.

The bank 1,N(X),...,N(X)^K has full physical coefficient module
A^(K+1). Let a_j have rho-adic digits equal to the binary digits of j.
The monic polynomial product_(0<=j<K)(Y-a_j) maps A into
rho^(K-s_2(K))A. Substituting Y=N(X) leaves a coefficient-primitive
polynomial. Residual correction depth can therefore be linear in K,
even after complete coefficient normalization.

This refutes a uniform polylogarithmic-depth assumption when K is
polynomial in the conductor. It is not an acquisition lower bound:
the scalar image algorithm handles this bank in polynomial K time.
The target is precision-efficient JOINT acquisition, or a sufficient
bank family with a proved affordable degree/depth bound.

The [joint re-saturation example](JOINT_NORM_RESATURATION_BOUNDARY.md)
also identifies a necessary composition step. For coordinates N(x_j)
and N(sum x_j), every proper subset has independent scalar norm images.
Yet their full tuple satisfies a new divisibility relation. Every sum
and product of proper-subset integer-valued corrections stays integral
on the larger Cartesian image, so cannot supply that new joint division.
This particular example is repaired by the already priced first-residue
joint module; a trace identity even gives a coefficient-integral /2
correction. It is not a post-coefficient-saturation depth example or
a failure of adaptive tensors. Re-acquire joint congruences after tensor
merges instead of treating separate marginal saturation as complete.

There is also an adaptive direction repair in the quadratic extension.
For x=a+b*zeta and y=c+d*zeta with zeta^2=i, add N(x-y) and apply the
complete pair algorithm to (x+y,x-y). It acquires

    (N(x+y)-N(x-y))/4 = a*c-i*b*d,

the correction missing from the original fixed-coordinate pair portfolio.
The example therefore motivates both joint division and changes of
direction; it does not establish a universal direction-bank bound.

## One full-cap implicit-graph run

The [threshold-44 run](coupled-implicit-closure/README.md) passes
independent verification and remains

    UNKNOWN: 34 <= minimum squared length <= 45.

It freshly acquires 1,329,427 positive anchors and 2,139,655 signed
nodes, streaming all 26,595,698 retained edges without a global edge
file. Nonnegative cost certifies 327,007,404 omitted suffix prefixes;
55,867,572 prefixes are processed, accounting for the full schedule.

A path to the negative of its start must stay in a negation-invariant
rank fiber containing an internal edge. The independent checker
verifies the monotone rank inequalities, all anchors and rank entries,
and the survivor counts. One large cyclic fiber remains: 2,008,661
signed nodes survive, including 1,250,692 positive anchors. This test
does not enforce total length 16 and energy, so gives no new exclusion.

The wrapper including compilation/checking takes 8.370310 seconds;
the seal takes 0.059183 seconds. Explicit graph buffers use 132,038,880
bytes, below the 192-MiB cap; this is not an RSS measurement. The final
23 artifacts occupy 20,701,697 bytes. Three corruptions are rejected.
The [postreview](coupled-implicit-closure/INDEPENDENT_REVIEW.md) checks
41 frozen hashes and both inventories without another run. All six
bound stages and seals total 50.720771 seconds, or 50.783717 including
precise original metric preparation. Timings are composed, not a cold
portfolio replay. No quantum circuit was run; seven of eight inputs
remain exact.

The [next exact-readout design](coupled-implicit-closure/EXACT_CLOSURE_READOUT_DESIGN.md)
is unimplemented/unexecuted. Bounded original-Gram enumeration would
be exponential numerical calibration. The surviving sparse graph alone
does not bound a length-preserving meet-in-the-middle join. No honest
cost prediction yet guarantees the proposed enumeration budget.

## Socratic result and the quantified remaining statement

**Root:** Can small tensor supports acquire the full ramified module,
rather than only preserve a supplied certificate's norm?

**Peer:** At fixed precision, trace divisibility bounds Boolean support
independently of extension degree. Primitive weighted products improve
the cutoff further, independently of multiplicity.

**Root and auditor:** The proof checks. But the monic norm-power bank
shows that coefficient normalization cannot guarantee small depth.

**Peer:** Exact scalar and pair images process large depth with
polynomial written-height dependence, including divided mixtures.

The remaining GLOBAL guarantee is quantified: for EVERY input and
threshold, an input-acquired sparse tensor bank within total
quasipolynomial cost must yield certified equations whose common zero
set supplies exclusion or a fully priced finite locus containing all
required surviving minima. Degree, factor support, coefficient search,
arithmetic divisions and locus readout must fit the same budget.
Isolation gives a true field-line equation; rigidity and JL price
useful searches and readouts. Uniform affordable certificate strength
is not yet proved.

The normalization boundary is now narrower: all odd primes,
fixed-precision ramified product banks, complete two-coordinate ramified
banks, and multiplicative-order unit strata are covered. General
high-precision correlated norm
banks remain open. This separates a concrete acquisition question
from the distinct universal coverage theorem.

The [root's read-only verification](../../../code/research-audits/global-unconditional-audit-2026-12-06/ramified_implicit_verification.json)
passed once: 41 frozen hashes, 15 initial and 23 final inventory entries,
source ASTs, saved counter identities, 17 documents and 210 local links,
in 0.115177 seconds. It executed no solver, independent checker or edge
traversal. Document hashes are point-in-time snapshots; this report link
was added afterward. All prior reports and frozen runs remain unchanged.

After the conjugate, unit-order and two-layer extensions, a separate
[document-only verification](../../../code/research-audits/global-unconditional-audit-2026-12-06/ramified_extension_document_verification.json)
passed on 13 current documents and 198 local links in 0.021567 seconds.
It binds the earlier verification without repeating its arithmetic or
artifact checks. The proof checks are independently reviewed arguments,
not machine-checked formal proofs. Its report link was added afterward.
