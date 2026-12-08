# Exact ramified binary value catalog: proposed fixed protocol

Status: source preparation only. No fixture arithmetic, source import,
compiler, oracle or checker execution precedes independent/root source
review and an exclusive seal. No earlier runner or checker is rerun.

The new operation specializes the existing
[weighted distinct-factor normalization](../WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md)
to binary forms over the dyadic local ring of E=Q(zeta_(2n)), n=4 or8.
The earlier [integer-residue catalog control](../weighted-content-catalog/README.md)
is an antecedent, not a new theorem claimed here. The new implementation
acquires number-field projective root digits and uses their disjoint
partitions to produce a linear-size universal valuation catalog.

## Inputs and exact output

An input consists of n, a list of nonzero binary forms
ell_i=a_i*x+b_i*y with integral zeta-power-basis coefficient vectors, and
four lists of positive binary-encoded weights. Put pi=1-zeta and rho=1-i.
First acquire c_i=min(v_pi(a_i),v_pi(b_i)) and divide each row by pi^c_i.
Each resulting row has a local unit coefficient. No global principality
or unit-recognition oracle is used.

Primitive projective sources have three first residue classes. A normalized
row has one projective root: finite root -a/b if b is a local unit, otherwise
infinity-chart root -b/a. Acquire unit inverses exactly in E, checking the
original multiplication identity. Extract root digits only as needed.
At a nonempty cluster S, the next root digits partition S into two groups.
If a child is empty, its valuation vector componentwise dominates every
continuation in occupied children; emit its actual finite pi-prefix and
stop that entire cluster. Otherwise visit both children. At the initial
three-way split the same empty-class rule applies. Ties between empty
classes use lexicographic order.

Emit ALL terminal witnesses and their actual uncapped original-row
valuation vectors. The catalog is universal for positive weights. For
each supplied weight list, minimize the exact dot product over this
catalog and report a minimizing original pair (x,y). The scalar is the
exact dyadic norm-value divisor exponent: v_rho Norm_(E/Q(i))(ell)=v_pi ell
because the residue degree is one. Ramification is not an extra factor.
Nonprimitive sources add a nonnegative common multiple of the total
weight, so restricting to primitive projective sources preserves minima.

The result is a compressed exponent and witness certificate. Never form
the weighted product, its norm, or rho raised to the reported exponent.
Binary weights may have129 bits; no numerical-weight loop is permitted.
No lattice shortest-vector or geometric coverage claim is made.

For t rows there are at most t terminal clusters and at most t-1 genuine
branching nodes. Charged root-digit acquisition has at most t(t+1) offers.
Precision and branching do not depend on close-root separation or weights.
Coefficient-content valuation and exact unit inversion depend polynomially
on written coefficient height and field degree and are charged separately.

## Ten fixtures fixed before execution

Write R_b={sum_(j=0)^(b-1) e_j*pi^j:e_j in{0,1}}, in increasing binary
digit-code order. The full projective cover at depth b consists, in order,
of y-r*x for r in R_b, followed by x-s*y for s in pi*R_(b-1).
It has t=3*2^(b-1) distinct rows.

1. n=4, full cover b=1.
2. n=4, full cover b=2.
3. n=4, full cover b=3.
4. n=8, full cover b=1.
5. n=8, full cover b=2.
6. n=8, full cover b=3.
7. n=8, b=3 full cover, each row multiplied on the right by
   U=[[1,c],[pi,1+pi*c]], c=1+zeta+2^1024*zeta^2. Its determinant is one.
8. n=8, the six rows y, y-pi*x, y-x, y-(1+pi^2)*x,
   x-pi*y, x-(pi+pi^3)*y, respectively scaled by
   pi^(0,1,2,0,1,2). This combines mixed-depth roots and nonzero content.
9. n=8, the six Gaussian rows x,y,x+y,x-i*y,x+(1-i)*y,(1+i)*x+y,
   using i=zeta^4. Deep ramification must not force unnecessary digits.
10. n=4, rows y-r*x for r=0,pi,1,1+pi^5. One first residue class is absent.

All cases receive exactly four weight lists, in this order: all1; allW;
W+j+1 at zero-based row j; and weights1 on the first two rows and W on
all remaining rows, where W=2^128. There are70 rows and40 weight queries.
The40 explicitly written query lists contain24,600 weight-magnitude bits
in total; their maximum weight has129 bits.
The unweighted full-cover exponents are2^b-1; case8 has content6 and
primitive excess2; case9 has excess2; case10 has exponent0. These are
independent fixture checks, not constructor inputs. The skew case8 query
also forces the deeper first cluster to be useful.

## Independent complete oracle

The checker imports no producer/historical arithmetic. It uses the pi
power basis with defining polynomial (1-pi)^n+1, exact integral pi division,
and original-row evaluation. At T=t+1 it enumerates the entire finite
P1 modulo pi^T: points(1,r), r in R_T, and(s,1), s in pi*R_(T-1).
For each normalized row it caps the valuation at T, adds independently
acquired row content, and evaluates all four weighted sums. These are
lower bounds for the unrestricted minimum. An actual uncapped producer
witness attaining every reported minimum supplies the reverse inequality.
Thus the oracle does not assume the producer tree's optimality.
It additionally checks that every capped oracle vector componentwise
dominates at least one returned catalog vector. Together with each leaf's
actual uncapped witness this certifies the universal catalog for all
nonnegative weights, beyond the four supplied positive weight queries.
Gray-code updates of original linear-form values may avoid repeated field
multiplication while retaining every prescribed source point.

Across the10 fixed cases the oracle visits37,728 points and computes
447,312 per-row truncated valuations. The40 queries require150,912
point/query comparisons and1,789,248 weighted terms. Actual uncapped
catalog/winner checks, field-basis conversion, fixture reconstruction,
transcript validation and corruptions are additional charged work.
The full projective quotient is enumerated only in this tiny-control
checker, never in the constructor. The1024-bit shear is retained as written.

Check every content division, local inverse, digit partition, terminal
prefix and original valuation vector, plus the linear-size/depth bounds.
Reject separate corruptions of a minimum, a terminal witness, and a tree
partition. Record all outcomes, exact oracle/query counters, arithmetic
instrumentation, serialized bit sizes, source bindings and timings.

## Fixed execution envelope

After all source reviews, seal once and execute once. Producer30seconds,
checker60seconds and outer95seconds include process startup; seal/input
construction/hash time is separately measured. Completed case records
are exclusive and atomic; retain interrupted cases, logs and orphan files.
No retry, fixture replacement, bound increase or post-outcome algorithm
change. Producer and checker share the panel process group and spawn no
subprocesses, so the outer deadline covers process-registration races.
Sources, inputs, checkpoints and final inventory are hash-bound. A partial
catalog or missing oracle case cannot be reported as a complete PASS.
The initial inventory excludes only the mutable active-process handle.
The final inventory includes both mathematical results and the now-stable
handle, but excludes itself and the later completion/outer-process records.
Field-work counters and mathematical query counts are reconstructed by
the checker; inverse-elimination pivot values and timings are auxiliary
producer instrumentation. Magnitude-bit counts refer to recorded integers,
not peak intermediate bit height or arithmetic memory.
