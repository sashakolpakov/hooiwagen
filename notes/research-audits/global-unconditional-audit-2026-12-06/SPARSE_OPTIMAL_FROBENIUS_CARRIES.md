# Acquiring optimal formal carries on sparse, very long class orbits

This supplies the optimal certificate within one precisely specified carry
lattice. It does not assert a uniformly small residual, a complete modular
identity search, or the global exact-SVP theorem. No quantum circuit or
numerical control of this construction has been executed.

The prior [modular Frobenius method](../../MODULAR_FROBENIUS_FIBERS.md)
allows an exhibited signed carry schedule, without assuming that a greedy
schedule is optimal. The construction below replaces that supplier by an
exact finite-state optimization. Long unoccupied intervals are contracted
by matrix powering; neither the ambient class group nor a long orbit is
enumerated. This is a concrete sparse contraction in the direction of the
user's sparse-subset tensor proposal.

## Exact problem and finite carry bound

Let H be a finite abelian group with an acquired explicit Smith
presentation, and let ell>=2 be coprime to |H|. Multiplication by ell
permutes H. On one orbit choose g_j=ell^j*g_0, with indices modulo its
length L. A sparse integer array b_j specifies the original signed
exponents. Write B=sum_j |b_j| and s=|supp(b)|. For B=0 return zero.

Find the minimum

    k = min_(t in Z^L) sum_j |b_j + ell*t_j - t_(j-1)|.       (1)

This is the formal Frobenius carry lattice, with c_j the expression inside
the absolute value. The choice t=0 proves k<=B. For any minimizing t,
choose j at which |t_j|=T. Then

    (ell-1)T <= |ell*t_j-t_(j-1)|
              = |c_j-b_j| <= ||c||_1+||b||_1 <= 2B.

Consequently an optimum uses only the integer states

    -C <= t_j <= C,   C=floor(2B/(ell-1)).                   (2)

This bound is independent of L. It bounds every optimum, so restricting
the optimization to these states loses no solution. The case C=0 is
included. Numerical B, rather than merely log B, is charged throughout;
this is not a polynomial-bit algorithm for arbitrarily large binary-
encoded multiplicities.

## Sparse min-plus contraction

For each occupied position form the D-by-D transfer matrix, D=2C+1,

    M_b[a,t] = min(B+1, |b+ell*t-a|).

The zero-position matrix is Z=M_0. Multiply matrices in cyclic position
order over the min-plus semiring, with all costs saturated at B+1.
The minimum diagonal entry of the full product is exactly k. Diagonal
closure imposes t_(L-1)=t_(-1); an open path would solve a different
problem. Saturation cannot alter an optimum at most B.

Store the occupied positions in binary, sort them, and replace a gap of
d zero positions by Z^d. Binary matrix powering takes O(log(d+1))
products. A conservative bound for the whole cycle is

    O((s+1) D^3 log(L+1))

small-integer min-plus operations. Input scanning, sorting and output
label arithmetic are additional polynomial costs in the written data.
Each cost has O(log(B+2)) bits. Even if L is exponential in the class
presentation length, this computation does not expand its L positions.
An empty gap uses the identity matrix. A length-one cycle is treated by
the same diagonal formula.

Keep minimizing intermediate states for the matrix products. Backtracking
through an occupied-position leaf yields its c_j. In a zero gap, recursively
expand only subblocks of positive cost. Every nonzero integer c_j costs at
least one, and the total is k<=B. At most B such output positions occur;
their paths in the powering trees have total O(B log(L+1)) nodes, in
addition to the occupied-position product tree. A zero-cost subblock need
not be expanded.

For independent verification, a zero block of length d has the recurrence

    a = ell^d*t,

where a and t are its endpoint carry states. If ell^d>C, this forces both
endpoints to be zero. Otherwise the small power can be computed exactly.
Compare d with floor(log_ell C), taking C=0 separately, before computing
any power. Thus a compressed transcript over the union of the nonzero
b and c positions verifies the entire formal carry equality without an
integer having L digits. It has O(s+B) events and binary gap lengths.
The optimum itself can be independently checked by replaying the small
min-plus matrices; a sparse equality certificate alone certifies validity,
not optimality.

Apply the construction independently to every orbit meeting supp(b).
Other orbits have optimum zero. Summing their optima is the optimum for
the complete formal carry lattice; no interaction between cycles is lost.

## Acquiring the sparse orbit coordinates

The preceding algorithm is deterministic once the occupied positions and
orbit lengths are given. These need not be supplied by a successful target
allocation. In the explicit Smith group, compute o=ord(g_0) by gcds and
lcm. To test whether another input label h belongs to <g_0>, solve the
coordinate congruences

    a_i*v = h_i (mod d_i)

by division by gcd(a_i,d_i) and generalized CRT. A consistent system gives
the unique scalar v modulo o. The label is on the multiplication-by-ell
orbit precisely when v belongs to <ell> in (Z/oZ)^*. Nonunits fail
immediately. The zero class, of order one, is handled directly.

Quantum order finding gives L=ord_o(ell); the standard quantum abelian
discrete-logarithm/subgroup-membership computation tests v=ell^j mod o
and returns its position j when present. Modular multiplication and
exponentiation have polynomial log o cost. These are applications of
[Shor's order-finding and discrete-logarithm algorithms](https://arxiv.org/abs/quant-ph/9508027),
not a new quantum primitive. For composite o one can equivalently factor
o, use the usual explicit unit-group presentation, and solve the resulting
linear congruences in discrete-log coordinates. The noncyclic unit group
must not be assumed cyclic.

Testing against at most s current representatives needs at most s^2 such
tests. Assign a fixed total error epsilon across all order/membership
operations and charge amplification and finite arithmetic precision.
Reported memberships are checked by modular exponentiation. A wrong
negative membership can split a true orbit, so global optimality has the
joint bounded-error qualification of this acquisition; successful residual
equalities remain directly checkable. Once these orbit coordinates are
correct, all optimization and transcript checks are exact classical work.

For a recovered index j, its output group label is obtained from
(ell^j mod o)*g_0 with binary modular exponentiation. It does not require
j repeated class additions. Existing dyadic class-presentation acquisition
and bit bounds remain charged; see the
[class counting interface](DYADIC_CLASS_COUNTING_BIT_INTERFACE.md).

## What this supplies to modular readout

When ell is a coefficient prime, the relation (1) describes the signed
exponent changes generated by (1 +/- X^g)^ell=1 +/- X^(ell*g).
For odd ell on odd H the plus factors are units, so the direct signed
exponent interpretation is valid. For minus factors, or at characteristic
two, use the appropriate character summands and retain every omitted
idempotent/augmentation correction, as required in the prior modular
readout. An exponent optimization does not dispose of those corrections.

The new result acquires the best formal carry mass k, as opposed to
assuming a good carry order. If k and the separately counted correction
parameters are small, the earlier bounded-dimensional readout and minority
pin arguments apply with their full costs. Their target-fiber bound and
normalization requirements are unchanged.

The [physical height preflight](PHYSICAL_CLASS_RECIPROCAL_PREFLIGHT.md)
proves that, for a squarefree dictionary on distinct physical prime pairs,
small mass in this formal carry lattice already forces the original binary
box to have quasipolynomial size at polylogarithmic profile cap. Its separate
virtual-digit extension handles padded high-multiplicity prime intervals,
while retaining their clipping constraints. Auxiliary composite factors
and identities outside this lattice need separate treatment. The sparse optimizer is
still a genuine acquisition procedure, but its existence alone does not
prove a new uniform hard-input lattice decoder.

## Socratic review

Root proposed the finite carry bound and min-plus contraction. The peer
independently checked the bound, cyclic closure, sparse reconstruction,
and zero-gap verification. The peer's simultaneous physical height test
prevents a small residual in the restricted squarefree family from being
misreported as a new global advance. Neither result rejects more general
sparse tensor representations on the basis of their expanded dimension.
