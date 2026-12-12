# All-rank tensor kernels and acquired arithmetic certificates

This continues the [tensor composition audit](TENSOR_COMPOSITION_AND_GLOBAL_SELECTION_CONTINUATION.md)
and preserves the user's correction: low-degree SOS limitations do not dismiss
compact tensor products, shared arithmetic identities, or Gram corrections.
The new results below are unconditional operations and checked finite proofs.
The requested unrestricted quasipolynomial exact-SVP algorithm remains unproved.

## A global tensor operation beyond rank one

For every integral marked input (G,J), dyadic n>=2 and dimension rn, put

    h(x,y)=sum_(k<n) <x,J^k y> zeta^k,
    P_u(x,t)=Norm_(K^+/Q) h(x+t u,x+t u).

The root proposed the half-norm construction; both other mathematical agents
independently checked its normalization. P_u has degree n and an exact signed
Pfaffian representation. If delta is the square root of the product of the
first n Smith invariants of G, then P_0/delta is an integer polynomial,
coefficientwise. This requires no principal ideal or free integral module chart.

The [Pfaffian audit](ALL_RANK_PFAFFIAN_NORM_AUDIT.md) proves the divisibility
and extends the compact field-SOS/matrix-SOS construction to q^(n/2)-P_0.
Its scalar bound is still the Smith floor. Its additional output is a globally
acquired integer polynomial with a compact positivity relation, available for
further exact arithmetic composition.

The [all-rank tensor theorem](ALL_RANK_HERMITIAN_TENSOR_KERNEL.md) computes
the dual pairing of two P_u by one real-field norm of a quadratic polynomial.
Products of s explicitly written factors reduce to local polynomials in 2r
variables and another field norm. The operation costs (s+1)^O(r) field work
with polynomial coefficient heights and polynomial additional factors in the
written inputs. It does not expand the ambient degree-sn symmetric space.

This is a genuine global operation on arbitrary marked modules, including
nonfree ones. It is not a theorem that a successful portfolio always exists
in that cost, or that an algorithm can find one within that cost.

## Practical evidence, with acquisition distinguished from verification

| Artifact | Frozen result | Scope |
| --- | --- | --- |
| [All-rank single kernels](all-rank-norm-kernel/README.md) | 42 kernels, 450 independent norm evaluations, 24 explicit small tensor pairings, seven basis transports; 1.926 seconds total | Implements the input-derived contraction; constructed fixtures are free modules |
| [Product and floor-sum controls](product-and-floor-controls/README.md) | Two independently expanded product kernels and 13,200 literal level counts; 6.319 seconds total | Checks mixed-factor normalization and exact arithmetic aggregation |
| [Gaussian certificate acquisition](gaussian-energy-certificates/README.md) | Six fixed outcomes, complete minimum-18 proof and checked witness; 0.145 seconds total | Acquires a lower certificate in a fixed Gaussian graph class, with numerical-energy cost |

All timings include process startup and the respective independent checks.
All runs were frozen before execution; no timing rerun or source correction
was needed. The Gaussian panel retains an invalid input, and all deliberate
certificate corruptions were rejected. No quantum routine was run.
The final [saved-record verification](../../../code/research-audits/global-unconditional-audit-2026-12-06/all_rank_continuation_verification.json)
checked 16 frozen hashes, 11 Python sources, 19 documents and 101 local links,
as well as the stored independent outcomes, without rerunning any benchmark.

For y=(1+4i)x+16k, the acquired Gaussian proof improves the determinant and
energy-grid floor 2 and the two-energy relaxation 4 to the exact minimum 18.
It checks 170 energy contexts, leaving three Gaussian gcd leaves whose
generator norms exceed the proposed first-coordinate energies. The boundary
query returns x=1,y=1+4i. This upper witness was already a public basis column;
the main new executable result is acquiring its optimality proof from input.

The proof auditor then proposed a symbolic extension, and the root broadened
and independently checked it for every even k>=4. The
[constant-branch alignment theorem](HEIGHT_INDEPENDENT_GRAPH_ALIGNMENT_CERTIFICATE.md)
proves E>=k^2+2 for y=(I+kJ)x+k^2z whenever G is integral positive definite
and J is an integral G-isometry with J^2=-I. A supplied norm-one base vector
attains the bound. Equal-energy congruences force y=x or y=-x; coordinate
divisibility rejects both below the claimed minimum. This removes the
numerical-energy loop on a recognizable family, in every dimension, with
polynomial written-bit work. It does not assume a norm-one vector is cheaply
found in an arbitrary metric, and it does not cover arbitrary graph rows.

The proof shares the identities ST=R^2+I^2 and Sy=(R+iI)x with exact
integrality and Bezout certificates. It is an integer-interval proof DAG,
not a claimed flat SOS/SA certificate. On this fixture the correlation
intervals also follow from squared-norm inequalities. Thus the experiment
does not prove that quartics are uniquely necessary among all arithmetic
quadratic methods. Its useful advance is retaining global compatibility
and acquiring the rejection proof rather than supplying its branches.

## The Socratic challenges that changed the result

**Root:** Can the compact norm construction be made global in ring rank,
without silently assuming the module is principal?

**Peer and proof auditor:** Yes. The Hermitian half-norm has a signed
Pfaffian formula in the original marked basis. Alternating Smith divisors
give coefficientwise integrality after normalization. Strict positivity
holds on nonzero rational vectors; it must not be asserted on every nonzero
real vector, which may occupy only some embedding planes.

**Root:** Does multiplying these polynomials reintroduce a generic permanent?

**Peer:** Their local embedding blocks have dimension 2r. Expand only the
local products, contract with the exact Hermitian inverse metric, then take
the real-field norm. The factorial normalization survives this composition.
The explicit two-factor checks agree with full small polynomial contractions.

**Root:** Verification is now priced. Can exact arithmetic acquire a useful
certificate above the determinant floor?

**Practical agent:** In the Gaussian graph class, derive the shared
energy/correlation identities and Gaussian divisibility from input. A surviving
gcd branch directly produces a word of no greater energy; no separate norm
representation search is required. The min18 experiment validates that compiler.

**Root:** Does this already remove numerical threshold dependence or growing
conductor difficulty?

**Peer and practical agent:** No. The current complete compiler enumerates
numerical energy/correlation levels. Fixed Gaussian dimension is a restricted
class. In a growing cyclotomic field, a supplied Hermitian tuple determines
a computable saturated coefficient ideal, but acquiring a compatible tuple
and a suitable element is not priced by its compact encoding alone.

**Proof auditor and root:** The special alignment family above does admit
a constant-branch proof at arbitrarily large written height. This is a
concrete successful composition to preserve, without treating its graph
form or supplied norm-one witness as available on unrestricted inputs.

**Root:** Can at least one arithmetic layer avoid that numerical scan?

**Peer:** Yes. The strongest scalar two-energy congruence is acquired by
coefficient gcds. Signed Euclidean floor sums count its level pairs and find
its exact relaxation minimum in polynomial written bits. The 257-bit modulus
controls validate that this operation does not enumerate residues.

See the [two-energy aggregation theorem](TWO_ENERGY_CONGRUENCE_AGGREGATION.md).

## Selecting a variable-conductor norm relaxation without scanning levels

The peer initially identified curved norm-cost counting as an unpriced step,
then found that minimization can bypass that count. For positive integer
norms A,B satisfying B=cA modulo M, the cost A^(1/m)+B^(1/m) is concave.
Reduce the coordinates to [1,M], acquire the integer hull of the associated
two-dimensional polygon, and evaluate its vertices. The established
[planar integer-hull algorithm](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Harvey.pdf)
prices this hull in polynomial written bits. Exact algebraic-root comparisons
price the objective and ties. The root and practical agent independently
checked this selection argument and its source.

The [norm aggregation theorem](NORM_RECTANGLE_AGGREGATION.md) also imposes
the necessary odd-part congruences on absolute K-norms by polynomially many
dyadic valuation strata. A public graph word gives a finite bound on all
strata without an outer numerical energy loop. This is genuine selection
inside the specified relaxation. It does not optimize separately rounded
root costs or realize a selected norm pair by field elements. The hull
procedure has not been implemented or timed in this stage.

The proof auditor sharpened the acquired congruence from Q, through 2Q,
to the [sharp universal modulus nQ](SHARP_DYADIC_NORM_CONGRUENCE.md) for
even Q. The root then extended the derivative-trace argument to every
marked-rank half-norm P: P(x+Qu)=P(x) modulo nQ. The independent audit
also checked the normalized form Z=P/delta, whose guaranteed modulus is
Q*n/gcd(n,delta). Thus shifted compact certificates have stronger shared
integer relations, acquired without expanding their coefficients.

Combining those results extends the basic norm-pair selection to graphs
over arbitrary marked ranks and metrics: scalar multiplication by H(J)
multiplies Z by Norm_K(H). The same planar hull minimizes the scaled
norm cost; exact stable-kernel sublattices supply valid zero-axis floors.
The peer checked this all-rank extension. Principal absolute-norm valuation
strata must not be silently imposed on these general Hermitian half-norms.

These scalar aggregates still retain a concrete gap. For H=1+4i,Q=16
and every dyadic extension, the stronger absolute-norm congruence admits
A=B=2, with real norm cost at most four, while the actual graph minimum is
eighteen. This is a reason to preserve correlations and alignment in the next
construction, not a refutation of compact tensor proofs. No timing run was
made for this theorem-forced weak norm-only case.

## Remaining global obligation

Find a sufficient set of jointly compatible arithmetic constraints or
certificates for every written marked input, and bound all acquisition,
contraction, unsuccessful search and original-basis witness extraction by
exp(polylog n) times a polynomial in input bits. Compact high-degree proofs
remain a live route; degree lower bounds and full tensor dimensions do not
settle their acquisition cost. The new operations make that route more
concrete but do not supply the missing universal selection theorem.
