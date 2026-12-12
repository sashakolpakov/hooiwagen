# Exact six-slot transfer for the acquired coupled graph

This is an algebraic continuation of the frozen
[coupled-graph diagnosis](coupled-graph-structure/README.md). It changes no
frozen source or record and runs no optimizer. The acquired degree-16 graph is

    U y - V x = 0 mod 8 in Z[X]/(X^16+1),
    U=1+X+...+X^6,
    V=3+2X+4X^2+2X^3+3X^4,

with physical squared energy

    q(x,y)=sum_j [(x_j+x_(j-1))^2+(x_j+y_j)^2+y_j^2].       (1)

All coefficient sequences have negacyclic extension, so x_(-1)=-x_15.
The saved original-coordinate incumbent has energy 48; exclusion through
47 remains unperformed here. The ten previous-residue registers in the
literal recurrence can be replaced by six pending-check registers. This
is a state representation improvement, not a bound of 8^6 on the complete
closed-trajectory search.

## State definition and exact boundary bijection

Put z_j=(x_j,y_j), a_k=(-V_k,U_k), padding V_k=0 beyond degree four.
The state before emitting z_j is s_j in (Z/8)^6. Its entries represent
already emitted contributions to the next six parity checks. Enforce

    s_(j,0)+a_0 dot z_j=0 mod8,
    s_(j+1,r)=s_(j,r+1)+a_(r+1) dot z_j,  0<=r<5,
    s_(j+1,5)=a_6 dot z_j.                              (2)

The exact boundary condition is

    s_16=-s_0.                                         (3)

For every graph word the unique state sequence is

    s_(j,r)=sum_(k=1..6-r) a_(r+k) dot z_(j-k) mod8,      (4)

where z is extended negacyclically. Formula (4) obeys (2), and its
first check is precisely the coefficient of U y-V x. It also obeys (3).

Conversely let z_0,...,z_15 and a state path obey (2)--(3). Before
eliminating y, the state transition has nilpotent shift matrix N, with
N^6=0. Unrolling 16 steps makes s_16 depend only on the last six emitted
z's. Then s_0=-s_16 is exactly (4) at j=0. Induction gives (4) at every
step, so all original negacyclic check coefficients vanish. Thus graph
words and closed state paths are in bijection, including zero. No arbitrary
initial state introduces an extra word or multiplicity.

The previous integer x value p is a separate metric state. Initialize
p_0=-x_15, update p_(j+1)=x_j, and require p_16=-p_0. Together with (3)
this produces exactly (1), including its boundary term.

## Eliminate y for exact minimum search

The first relation in (2) gives

    y_j=3x_j-s_(j,0) mod8.

For fixed state and integer x=x_j, all such y have the same next residue
state. Moreover y has no neighbor interaction in (1). Its exact cheapest
representative is therefore obtained independently at each step. Define
d to be a representative of 7x-2s_(j,0) modulo 16 of least absolute value.
Then d has the parity of x and

    y=(d-x)/2,
    min_y [(x+y)^2+y^2]=(x^2+d^2)/2.                    (5)

Keep both signs when d=8 is tied if all minimizing words are requested;
one representative suffices for a witness. The local edge cost is

    c(s,p,x)=(x+p)^2+(x^2+d^2)/2.                       (6)

Thus minimum search needs neither a loop over y lifts nor a cumulative
energy counter: store the least path cost in each state, discarding costs
above the requested cap. Full theta coefficients would still require
the y lifts, their multiplicities, and energy bookkeeping.

The feedback state transition after (5) is

    s'=A s+b x mod8,
    b=(1,-1,1,0,3,3)^T,
    A s=(s_1-s_0,s_2-s_0,...,s_5-s_0,-s_0)^T.           (7)

Its characteristic polynomial is U, so A^7=I. At length 16,
A^16+I=A^2+I is unimodular: its determinant is
product_(omega^7=1,omega!=1)(1+omega^2)=Phi_7(-1)=1.
Consequently each x-residue word has exactly one initial state compatible
with (3). Equivalently U is an integral unit modulo X^16+1. Computing the
initial state from a fully supplied x word is polynomial time; selecting
the unknown word and its closed trajectory remains the optimization.

There is one nonzero-condition caveat in eliminating y. If x=0, the unit
U forces y in 8R, whose least nonzero energy is 128. For x nonzero, choosing
the local minimum in (5) preserves nonzeroness. The exact graph minimum is
therefore the lesser of 128 and the minimum of (6) over closed paths with
x nonzero. Below 128 one may either keep a Boolean nonzero flag, or use
signed scalar rotation to require x_0>0. The latter covers a representative
of every nonzero x word and is appropriate for one-witness optimization,
not for counting every word with its original multiplicity.

## Finite alphabet and full cost

Completing the square in the last two terms of (1) gives

    q>=sum_j y_j^2,  q>=sum_j x_j^2/2.

At cap B put X=floor(sqrt(2B)) and P=2X+1. The metric register p and
each x choice range over [-X,X]. The y chosen by (5) is retained only
when its resulting cost is affordable. At B=47, X=9 and P=19.

One completely explicit deterministic algorithm loops over initial
(s_0,p_0), runs the min-plus transfer (6)--(7), and checks the negated
terminal registers. With M=8^6 its conservative bounds are

    work O(n M^2 P^3) polynomial-bit operations,
    working memory O(M P) costs per initial state.

A nonzero flag changes these by a constant factor. Backpointers for a
single initial state cost O(n M P); alternatively retain only the best
initial state and replay its layers for witness extraction. All costs
are integers through B or infinity. The factor M for possible starting
syndromes and the factor P for the starting metric boundary are included.
This bound is still large for the recorded instance and is not a proposed
timing claim. Sparse reachable-state tables, certified lower bounds,
bidirectional contraction or another exact trace computation can improve
it, but must price closure as well as their intermediate states.

## A guaranteed low-cost boundary slice

Scalar rotation preserves the graph, metric and negacyclic conventions.
Every word through B has some edge of cost at most floor(B/n). At B=47,
rotate such an edge to position zero and require its cost to be at most
two. The exact numbers of integer triples (p,x,y) with
(x+p)^2+(x+y)^2+y^2<=2, grouped by x=-2,-1,0,1,2, are respectively

    1, 6, 5, 6, 1.

For example x=1 allows y=0 or -1 and p=-2,-1,0; x=0 allows
y=0 with p=-1,0,1 and y=+/-1 with p=0. The two extreme x values
each have one completion. Thus there are nineteen triples in all.
Each fixes s_(0,0)=3x-y mod8, leaving 8^5 possible initial syndrome
vectors. Emit this prescribed first edge, then use the exact closed
transfer above. Its conservative work bound becomes

    O(19 n 8^11 P^2) polynomial-bit operations.

This is an eightfold improvement over the preceding displayed bound at
P=19, still without a small practical runtime claim. Keep the nonzero
flag on this variant: a cheap edge need not itself have x nonzero, so
the separate x_0>0 rotation convention cannot also be assumed.

For a length-l cyclic window, the same averaging gives a rotated window
cost at most floor(lB/n). Define V_0(s,p)=0 and compute V_l backwards
using (6)--(7), with the globally valid x alphabet. This prices the
cheapest unconstrained l-step continuation from every boundary in
O(l M P^2) operations. Retaining only boundaries with
V_l(s,p)<=floor(lB/n) preserves at least one rotation of every minimum
through B. For l<=6, explicitly supplied digits of such a window also
determine the first l initial syndrome coordinates by the triangular
check equations; the remaining coordinates are free until closure.
Neither form of the filter asserts that few boundaries survive.

## Scope of the memory and an unconditional family bound

Six is optimal among primitive single polynomial check rows for the
recorded degree-16 graph. Modulo two, V=1+X^4=(1+X)^4, whereas U(1)=1,
so gcd(U,V)=1. If a valid row U' y-V' x had both degrees at most five,
then U'V-V'U would vanish modulo X^16+1. Its degree is at most eleven,
so it is the zero polynomial over F_2. Coprimality forces U to divide
U', hence U'=V'=0 modulo two. Thus no such row has a nonzero binary
reduction, in particular none has a current coefficient that is a unit
modulo eight. Entirely even rows can discard information and are not
equivalent graph presentations. This does not exclude other state
representations, tensor contractions, multiple rows, or nonlinear methods.

There is also a full growing-degree consequence within this declared
coefficient graph family. Keep Q=8, U, V and the local metric fixed and
let n>6 range over dyadic degrees. U remains an integral unit since
N(1-zeta^7)/N(1-zeta)=1. The same boundary bijection applies, and the
pure-y vector 8X^j has energy 128. Consequently exact minimum search
only needs the nonzero-x transfer through 127, followed by comparison
with 128. Its x alphabet has 31 integers. The displayed conservative
cost is O(n*8^12*31^3) times polynomial written-bit work: linear in n
with a large fixed constant. This is the usual finite-memory dynamic
programming consequence, not a new general lattice algorithm. It takes
the coefficient graph chart as input, or charges its independent
acquisition and verification. No uniform recovery of this chart from an
arbitrary marked Gram is asserted. No instance of this decoder was run.

More generally a single degree-D polynomial check row has D pending
residue slots, regardless of the sum of its individual input memories.
For n>D, the same nilpotent unrolling proves the negacyclic bijection.
When one current output coefficient is a unit modulo Q and that output
has no temporal energy interaction, exact local minimization can remove
its lift choices as above. These facts do not establish a quasipolynomial
algorithm when Q^D or closed-transfer contraction is large.

Root and independent proof review checked the boundary signs, local
minimization, nonzero exception, full closure price, nineteen-edge filter,
primitive-row degree argument and fixed-family bound. No decoder was run.
