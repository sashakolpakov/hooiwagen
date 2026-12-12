# Dense energy readout from an acquired reciprocal

The proposed energy-register composition passes. It turns the acquired
interval grid and its exact membership residual into a small written
defect whose zero set includes the exact energy. The existing reciprocal
learner then supplies an input-acquired acceptance tensor, charged by its
actual inverse ranks. Once that tensor is acquired, dense energy needs
no additional fiber oracle or numerical-energy enumeration.

This is a composition of prior operations, not a uniform inverse-rank
theorem. No experiment, mathematical executable or frozen edit was used.

## Prior credit

[FULL_INPUT_ROOT_READOUT.md](../../FULL_INPUT_ROOT_READOUT.md) already
puts integral energy in binary output bits and treats those bits as an
additive reading, including for an arbitrary dense rational Gram matrix.
[LEARNED_NATIVE_INVERSE_TENSOR.md](../../LEARNED_NATIVE_INVERSE_TENSOR.md)
already learns the canonical reciprocal by exact equivalence queries.
[NATIVE_INVERSE_COMPLETIONS.md](../../NATIVE_INVERSE_COMPLETIONS.md)
explicitly admits ANY rational defect and native values left free.
[BITLIFT_SPECTRAL_WINDOWS.md](../../BITLIFT_SPECTRAL_WINDOWS.md) already
gives greedy independent-prefix minimization with additive costs.

The concrete composition here uses the newly acquired interval residual
directly, avoiding a separate dense-energy readout premise once the
reciprocal has been learned. Compact acceptance does not imply compact
reciprocal: [EXACT_NATIVE_RECIPROCAL_RANK.md](../../EXACT_NATIVE_RECIPROCAL_RANK.md)
already provides strong exact-rank obstructions for compact defects.

## Exact finite source and energy bits

Use the acquired independent reading chart y=Dx and its finite product
grid Q. Its nonnegative rational SOS residual F satisfies:

* F(y)=0 implies that x=D^-1 y is an original lattice word.
* Every original word through the protected cap belongs to this grid and
  has F(y)=0.

Clear the original Gram denominators by an integer c>0, so
Q_0(x)=c q(x) is integer-valued on the original lattice. Write
Q_0(y)=c y^T D^-T G D^-1 y in the reading chart. Its coefficients may
be rational and large; their written bit costs are retained. At a rational
cap B use the integer endpoint B_0=floor(cB). If B_0<1 the nonzero cap is
empty. Otherwise append a fixed-length binary register e and a comparator
graph enforcing 1<=e<=B_0. Its depth is O(log(B_0+1)) and its state count
per bit is constant. No counter of numerical width B_0 is introduced.

Define on these actual graph paths

    g(y,e)=F(y)+(e-Q_0(y))^2.                          (1)

Nonnegativity gives g=0 exactly when F=0 and e=Q_0(y). Thus zero paths
are precisely the original nonzero through-cap words, one path per word:
the energy register has a unique ordinary binary encoding. This remains
true on the foreign grid points where Q_0(y) is not integral.

The acquired F has a written train. A dense quadratic form in N variables
has a direct train of width O(N): keep the previous linear contributions
and the accumulated quadratic value. The binary e reading has width two.
Direct sums and Kronecker products therefore give g a polynomial written
train size. All operations use original rational data; no cap-word search
is used to construct (1).

## Exact acquisition, without a bounded-defect assumption

Set U=1/g at nonzero g, and U=0 at zeros. A value query is exact rational
evaluation and inversion on one named path. For a candidate train C put
A=1-gC. The prior canonical equivalence test is

    sum_paths [(gA)^2+(CA)^2].                         (2)

It vanishes exactly when C=U, and a positive value supplies a failing path
by successive positive prefix sums. The proof uses no upper bound on g
and no positive-gap estimate. The existing actual-prefix/suffix learner
therefore applies unchanged to (1), with work polynomial in written graph
and train size, depth, and the sum of actual rational cut ranks of U.

The approximate-width inequalities in the older filtered setting DO use
g in a prescribed interval. They are not transferred to this compiler.
Only the exact learner is invoked here.

A free reciprocal completion is another sufficient rank supplier by the
prior result: if V=1/g off zeros with arbitrary zero values, then g V^2
is the canonical U, of width at most w_g times the square of V's width.
An early native hit from the free-completion learner may have nonminimal
energy; it must not be reported as a minimum. Learning the canonical
indicator and applying the next step avoids this issue.

## Additive exact minimization and original-bit cost

After (2) certifies U, the train A=1-gU is the exact zero indicator.
Give y-digit edges cost zero and give the j-th energy-bit edge cost
2^j times its bit. The total path cost is exactly e. At each graph
vertex retain a minimum-cost independent basis of actual prefix row
vectors of this train, storing their physical predecessors. A discarded
row is a linear combination of no-costlier retained rows. Against any
common accepting suffix, at least one retained row still accepts; the
suffix adds the same cost. Therefore the cheapest accepting complete
path survives. This is precisely the earlier greedy-basis argument, now
with the explicit energy bits rather than a diagonal physical metric.

The resulting path gives the exact original minimum under the incumbent
cap; its x=D^-1 y, original membership and original energy are verified.
No monotone partial-energy pruning, approximate integer lift, exact-CVP
oracle or unary determinant inference is involved.

Every energy weight is written with O(log B_0) bits. Values of g on paths
have polynomial bit height in its written coefficients, depth and graph
labels. Inverting a nonzero rational exchanges numerator and denominator,
so U queries have the same kind of uniform bit bound even if g is tiny.
Pivot minors bound all learned transition heights as in the prior learner;
they are recomputed from actual path values, not recursively approximated.
Exact graph contractions and greedy comparisons then have fixed polynomial
dependence on original bit length, in addition to polynomial factors in
the written sizes and acquired ranks.

Consequently inverse ranks bounded quasipolynomially in dimension yield
QP(dimension) times a fixed polynomial in original bits for this complete
compiler, including the dense-energy readout. An explicit work/rank cap
can retain failure honestly. There is no claim that these inverse ranks
are uniformly small, nor that the scalar isolation score bounds them.
The indicator can be compact even when the forced reciprocal is costly.

## The inverse-rank hypothesis fails even on an easy dyadic input

The prior reciprocal-rank mechanism has a direct instantiation for (1).
This is a scoped application of the positive Laplace-kernel argument in
[EXACT_NATIVE_RECIPROCAL_RANK.md](../../EXACT_NATIVE_RECIPROCAL_RANK.md),
not a new general tensor-rank obstruction.

Let n>=16 be dyadic, h=n/4, w_j=2^j for 0<=j<h,
W=sum_j w_j, and c=4W+1. On the original power basis of O_E, with its
signed negacyclic shift J, take

    G=c I+sum_(j=0)^(h-1) w_j (J^(h+j)+J^(-h-j)).

This integral invariant Gram has eigenvalues at least c-2W>c/2.
Its diagonal is c, so its exact minimum is c, attained precisely at
the signed coordinate vectors: any other nonzero integer word has
Euclidean squared norm at least two and energy greater than c.
The original input has polynomial written size.

Use D=I, grid {-2,-1,0,1,2}^n, and the sum of squared interval
polynomials f_2(t)=t(t^2-1)(t^2-4)/120. This is an honest compact
membership residual. On q(x)<=c one has ||x||^2<2 and
|f_2(x_i)|<=|x_i|/30, so its sum is less than 2/900<1.
Pin the energy bits to e=c and consider grid words

    x_b=e_0+sum_(j=0)^(h-1) b_j e_(h+j),   b_j in {0,1}.

Differences between active sites are smaller than h and contribute
no selected lag. Therefore

    q(x_b)=c+sum_j a_j b_j,   a_j=c+2w_j,
    g(x_b,c)=(sum_j a_j b_j)^2.

All subset sums of the a_j are distinct: c>2W separates different
cardinalities and binary weights separate equal cardinalities.
In EVERY variable order, take a cut balancing the h active sites and
pin all other coordinates and energy bits. On nonempty subsets on
both sides the reciprocal unfolding has entries 1/(a_A+a_B)^2.
Every square submatrix with distinct positive side sums is nonsingular
by the cited positive Laplace-kernel determinant proof. Thus a cut
rank is at least 2^floor(h/2)-1, independently of variable order.

By contrast, the exact accepted shell is the explicitly known signed
coordinate shell, with the two-state local-cardinal construction in
[SPARSE_LEAF_TENSOR_FIRST_SHELL.md](SPARSE_LEAF_TENSOR_FIRST_SHELL.md).
The example refutes a uniform inverse-rank bound for this compiler.
It does not refute direct acceptance acquisition, another acquired
coordinate system or defect, controlled-error tensors, or global SVP.

## Review status

This note records the independent proof auditor's derivation and prior
cross-check of the parent's proposed compiler. Root read and checked the
complete compiler text. The explicit dyadic inverse-rank example was
derived by root and independently checked by the proof auditor; it uses
the previously recorded rank mechanism. No frozen theorem or executable
source changed.
