# Exact local energy tables in a complete orbit frame

This note gives a scoped failure of reconstruction from small marginal
energy tables, together with an explicit compact global repair. The
measurement bank is already a complete integral basis and closed under
the cyclotomic marking. Every local witness is an original integer word,
so replacing continuous projected energy by exact integer-fiber energy
does not repair this particular join rule.

The cap in the example is of order the allowed subset size, **above the
true minimum**. Nothing here proves a limitation on near-minimum joins,
globally energy-filtered contractions, other acquired measurements, or
general sparse/full-support tensors. No arithmetic experiment was run.

## Antecedents and scope of the addition

The integral matrices below are the existing Cayley transform from
[SCALAR_SCHUR.md](../../SCALAR_SCHUR.md), in its discussion of optimum
retention. The new consequence is the simultaneous cheap integer lift of
the all-ones tuple on **every** small subset, in every dyadic dimension.

[SHORT_FULL_DUAL_FRAME_GLUING.md](SHORT_FULL_DUAL_FRAME_GLUING.md) already
acquires full image membership and energy, gives the coordinate-plus-sum
marginal example, and prices a certified bag-energy compiler. Its example
can be repaired by adding marking translates. Here the bank already is
one complete marking orbit, and its full image is the product lattice.
[FIRST_SHELL_TRANSFER_AUDIT.md](FIRST_SHELL_TRANSFER_AUDIT.md) concerns a
different restriction: preserving a complete boundary response, even at
the first shell. Its stronger near-minimum scope is not asserted here.
The positive automaton below is a coordinate-transformed version of the
elementary support counter in
[SPARSE_LEAF_TENSOR_FIRST_SHELL.md](SPARSE_LEAF_TENSOR_FIRST_SHELL.md).

## A full integral orbit frame

Let n>=4 be a power of two. Use the original power-coefficient lattice
L=Z^n=Z[zeta_(2n)] with q(x)=sum_i x_i^2, and let J be the signed shift:
J e_i=e_(i+1) for i<n-1 and J e_(n-1)=-e_0. Put

    U=sum_(j=1)^(n-1) J^j=(I+J)(I-J)^(-1),
    V=sum_(j=1)^(n-1) (-J)^j=U^(-1).                 (1)

The finite sums define integral matrices; the rational expressions are
identities. Indeed, the geometric sums and J^n=-I give (1), including
UV=VU=I. Thus U is unimodular and commutes with J. In increasing
coefficient order its entries are

    U_ij=1 if i>j,  U_ii=0,  U_ij=-1 if i<j.        (2)

The readings y=Ux consequently form a full integral dual basis, their
image is exactly Z^n, and y(Jx)=J y(x). Each row has squared dual norm
n-1. This is a short complete marked frame of polynomial normalized
width. It is not claimed to be a forced output of any particular
preprocessing algorithm.

For S contained in {0,...,n-1}, define the actual integer-fiber price

    psi_S(a)=min { q(x): x in Z^n, (Ux)_S=a }.        (3)

All these fibers exist because the full image is Z^n. Their minima are
attained, since q is positive definite.

## Every small table accepts a globally over-cap tuple

For an even subset S={s_1<...<s_k}, put x_(s_i)=(-1)^(i-1) and put all
other coordinates equal to zero. The principal matrix U_SS is precisely
the size-k matrix (2). Its product with the alternating vector is the
all-ones vector: the total alternating sum is zero, and its ith output
is twice the preceding partial sum plus x_(s_i), which equals one.
Therefore

    (Ux)_S=1_S,                 q(x)=k.              (4)

For an odd k<n, extend S by one index and apply (4) to that even subset.
In particular, for every nonempty S of size k<n,

    psi_S(1_S)<=2 ceil(k/2).                         (5)

Fix an integer 1<=d<=n-2 and set

    B=2 ceil(d/2)<n.

Let Z_S(B) be the exact set of integer tuples with psi_S<=B. Then the
single global tuple y=1 lies in the natural join of all these tables:

    1_S in Z_S(B) for every |S|<=d.                 (6)

This statement remains true when tables retain the exact prices (3),
provided the join only requires each local price to be at most B and
agreement of shared coordinates. All local witnesses in (4) are nonzero
original words; no rational relaxation or missing congruence is involved.

The full tuple has a unique original lift. Applying (4) to the whole
even set gives

    V 1=(1,-1,1,-1,...,1,-1),
    psi_all(1)=n>B.                                 (7)

Thus (6) does not imply full-cap feasibility. There is no missing
integrality relation to add: the bank has full image Z^n and already
contains all its marking translates up to sign. What is missing from
this marginal-only rule is a common low-energy completion.

The scope of the cap is important. Here mu(L)=1 and B is approximately
d. At B=1, for example, the pair of readings {0,n-1} already excludes
(1,1): the only nonzero through-one words are the signed axes, whose
two endpoint readings cannot both be one. This note does not establish
the same failure at a minimum cap or after arbitrary global pruning.

Nor may exact fiber prices be summed using only a projector identity:
the costs of their independently chosen completions can overlap. A
valid bag-energy decomposition, such as the already priced compiler
in the gluing note, is an additional condition rather than the join
used in (6).

## An acquired bond-four first-shell repair

The original minimum words are exactly +/-e_j. Their y-strings are

    (-1,...,-1,0,+1,...,+1)

and the opposite orientation, with exactly one zero. This language is
acquired directly from (2) and the identity q(x)=sum x_i^2. It does not
require knowing an unknown minimum or querying an acceptance oracle.

On any bounded integer alphabet containing -1,0,1, define

    M_+(a)=[[1_(a=-1), 1_(a=0)],
            [0,        1_(a=+1)]],

    M_-(a)=[[1_(a=+1), 1_(a=0)],
            [0,        1_(a=-1)]].                  (8)

Use block-diagonal local matrices diag(M_+(a),M_-(a)), initial row
(1,0,1,0), and final column (0,1,0,1)^T. The resulting bond-four tensor
is exactly the indicator of the 2n first-shell strings. The two
orientations are disjoint for n>=2. All other alphabet symbols kill
both branches. Construction uses O(n) constant-size symbolic factors;
prefix contraction and backtracking recover an accepted string in
polynomial work. Applying the explicit integral V then yields an
original signed axis, whose energy is checked directly.

There is also an elementary full-cap carry description. Equation (1)
is equivalent to

    x_i+x_(i-1)=y_i-y_(i-1)       (1<=i<n),
    x_0-x_(n-1)=y_0+y_(n-1).                         (9)

For q(x)<=B, restrict |x_i|<=floor(sqrt(B)) and
|y_i|<=floor(sqrt((n-1)B)), and accumulate sum x_i^2. Fixing the first
pair, retaining the preceding pair and accumulated integer cost, and
checking the signed closing equation gives a finite transfer with
polynomial(n,B) states and work. Every accepted y has its unique
original lift; every capped original word follows a valid path.
For the numerical caps B<n used above this is polynomial in n.
Fixing any prescribed reading coordinates in this same transfer computes
their exact fiber price when it is at most B, and otherwise reports
overflow. There are n^O(d) subsets and label tuples of size at most d
in the displayed bounds. Thus all the truncated exact local tables in
this example can themselves be acquired in n^O(d) work; their existence
is not being substituted for an unpriced fiber oracle.
This is the standard local-carry composition, not a uniform theorem
for dense arbitrary metrics or numerically large caps; compare
[NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md](NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md).

The example therefore asks for more than additional marginal tables:
one needs a verified global energy description or compatible auxiliary
states. Here those states are explicitly acquired and small. The
failure of (6) is not a failure of that positive construction.

## Review status

Analytic derivation only; no mathematical execution. Root and proof
auditor independently checked the construction before writing and both
completed full saved-text reviews with PASS and no corrections. Those
reviews include the cap scope, bond-four indicator, signed carry, and
n^O(d) acquisition of all truncated local tables.
