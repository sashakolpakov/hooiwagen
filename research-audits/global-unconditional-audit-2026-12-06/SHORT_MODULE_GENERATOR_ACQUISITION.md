# Two short orbit-seed families for the full original dual

This note composes the existing random quotient-generator operation from
[PRIMITIVE_PAIRED_FRAMES.md](../../PRIMITIVE_PAIRED_FRAMES.md) with the ordered
approximate-minima theorem on the FULL original input. It does not claim
novelty for few module generators. The refinements are a rank-independent
success bound, a direct full-input height bound, and the resulting compact
global interval certificate. No experiment or arithmetic probe was run.

## Statement and source inputs

Let `E=Q(zeta_(2n))`, with n dyadic, `O=Z[zeta]`, and let an original
marked lattice L have O-rank r, ordinary dimension `N=rn`, rational positive
Gram G and integral isometry J satisfying `J^n=-I`. Put `mu=lambda_1(L)^2`
and `a=11N`. The published ordered approximate-minima theorem supplies a
nonzero original incumbent with cap

    B <= a^2 mu

and, on the metric dual, N independent integer covectors whose j-th length
is at most `a lambda_j(L*)`. Sorting by length preserves these inequalities.
The dual input `(G^-1,J^-T)` is valid; original covectors may equivalently
be rotated on the right by J. The two actions generate the same ring and
both preserve the dual metric. The source theorem and its zero-error
failure semantics are checked in
[GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md](GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md).

The construction below obtains at most `2r` integer covector seeds whose
n signed rotations generate ALL of L*, and every resulting row u obeys

    sqrt(B) ||u||_(G^-1) <= 121 N^4.                    (1)

Acquisition has the inherited quantum approximate-minima cost followed by
expected polynomial exact arithmetic in N and written input/output bits.
Every accepted result is checked exactly. A fixed trial cap gives an explicit
failure outcome with arbitrarily small failure probability. The usual
quasipolynomial-in-n, polynomial-in-original-height regime includes fixed
or polylogarithmic ring rank, as in the published step bound.

## A free orbit frame with a height-independent index bound

For any radius, the rational span of dual lattice vectors of at most that
length is J-stable. Since `Q[J]` is the degree-n field E, this span has
dimension divisible by n. Thus dual successive minima are constant on
each n-sized block.

Inductively select E-independent covectors `b_1,...,b_r`. The i-th one can
be chosen among the first `(i-1)n+1` sorted approximate outputs, outside
the E-span of its predecessors, and satisfies

    ||b_i|| <= a lambda_((i-1)n+1)(L*).

Their complete signed orbits form a rationally independent N-row integer
matrix D. Let F be its row lattice, equivalently `sum_i O b_i`, and set
`I=[L*:F]=|det D|` in the original dual basis. Hadamard's determinant bound
and Minkowski's second theorem give

    I <= a^N product_j lambda_j(L*) / covol(L*)
      <= a^N 2^N / vol(Ball_N)
      <= a^N N^(N/2).                                  (2)

For the last estimate, the Euclidean unit ball contains the cube of side
`2/sqrt(N)`. Consequently `log_2 I <= N(log_2(11N)+(log_2 N)/2)`.
This bound is independent of the original coordinate height. Computing D
and its exact index uses rational field elimination and integer normal
forms, with the already acquired output lengths charged.

Transference also gives `lambda_N(L*)<=N/sqrt(mu)`. Hence every row of D
has length at most `R=aN/sqrt(mu)` and normalized width at most

    sqrt(B) R <= a^2 N = 121N^3.                        (3)

## Uniform quotient samples generate with rank-independent probability

Compute the finite additive group `M=L*/F` by Smith normal form. If I=1,
the first r seeds already suffice. Otherwise take r independent uniform
samples from M, lift them to original integer dual rows, and test whether
their O-orbits together with F generate L*. Uniform additive sampling needs
only independent uniform coordinates in the Smith cyclic factors. It
enumerates neither M nor its primes.

For each prime ideal P supporting M, the residue space `M/P M` has dimension
`c_P<=r` over its residue field of cardinality q. This follows from local
freeness of the original projective O-module L*. CRT makes simultaneous
reductions to these residue spaces surjective; uniform additive samples
therefore give independent uniform reductions. Nakayama's lemma says that
generation is equivalent to spanning each of these residue spaces. At P
the probability is

    product_(i=0..c_P-1) (1-q^(i-r))
       >= product_(j>=1) (1-q^(-j)).                    (4)

The lower bound is independent of r. At the unique dyadic prime, q=2;
the first two factors contribute 3/8 and the remaining product is at least
`1-sum_(j>=3)2^(-j)=3/4`. The dyadic contribution is therefore at least
`9/32>1/4`.

At an odd prime, `q=1 mod 2n`, since reduction retains the primitive 2n-th
root. The inequality `log(1-u)>=-2u` for `0<=u<=1/2` gives a logarithmic
lower bound `-2/(q-1)` for (4). At most n prime ideals have any one norm.
If T distinct odd norms occur, their ordered values are at least `1+2nj`,
`1<=j<=T`; hence

    sum_(odd P supporting M) 1/(Norm(P)-1) <= H_T/2.

The joint success probability is at least `exp(-H_T)/4`, and for `T>=1`
this is greater than `1/(12T)`. Since `T<=log_2 I`, including T=0 gives
the uniform convenient bound

    Pr[complete generation] >= 1/[12(1+log_2 I)].        (5)

Thus expected trials are `O(1+log I)`, polynomial in N by (2), independently
of r. A cap proportional to `(1+log I) log(1/epsilon)` gives failure at most
epsilon. Each trial checks the integer HNF of at most 2N orbit rows against
the whole original integer dual; no factorization or unverified local
generation assertion is used.

Exact uniform sampling of each Smith cyclic coordinate uses rejection from
a binary interval with constant expected overhead. For a bounded-time
interface, cap these inner rejection samplers too, returning explicit failure
on exhaustion. Allocate separate failure budgets to all inner samples and
to the outer generation trials, then use a union bound. Repeat-until-accept
instead has the stated zero-error expected-time bound.

## Centering, exact generation, and coefficient heights

For each accepted sampled lift g, write `g=c D` over Q and replace c by
its coordinatewise centered representative modulo `Z^N`. This subtracts
an element of F and does not change the sampled quotient element. Every
centered coefficient has absolute value at most one half. Consequently

    ||g|| <= (N/2)R,
    sqrt(B)||g|| <= (a^2 N^2)/2 <= 121N^4.               (6)

Rotating a centered seed preserves the same estimate. In D-coordinates
the action `D J D^-1` is a signed block permutation, since D consists of
complete seed orbits. Thus its rotated coefficient rows are just signed
permutations of c. This proves (1) for the original r seeds and the r
additional centered seeds.

The second family need NOT be E-independent or form an invertible frame.
Neither is needed: the combined O-span is exactly L*. The older paired-frame
construction adds a multiple of the first frame when a second invertible
frame is required; that addition and its extra width are omitted here.

There is also a strong coefficient-height statement in the D-grid. Since
D is integer with determinant of absolute value I, the coordinates of any
integer dual row in this basis have denominators dividing I. After centering,
their numerators have absolute value at most I/2. All c entries therefore
have `O(1+log I)=O(N log(N+1))` bits, independent of original metric height.
The same is true after every signed rotation. In original coordinates, D
and the seed rows retain their charged output heights; this assertion does
not discard that cost.

## A globally acquired invariant SOS with only 2N scalar summands

Put `m=121N^4`, `d=2m+1`, and

    f_m(T)=product_(k=-m..m)(T-k)/d!.

Let the at most 2r accepted seeds be `u_1,...,u_s`. Use the circuit

    F_J(x)=sum_(a=1..s) sum_(k=0..n-1) f_m(u_a J^k x)^2. (7)

There are at most `2rn=2N` scalar summands. The interval proof gives

    0<=F_J(x)<=2N/[16(2m+1)^2]<1    whenever x^T G x<=B.

All measurements are integer-valued on the original lattice, so F_J is
integer-valued there. The polynomial f_m is odd, and `J^n=-I`; therefore
`F_J(Jx)=F_J(x)` exactly. Its degree is `4m+2=484N^4+2`.

Over R its zero set is precisely the vectors for which EVERY rotated
measurement is an integer in `[-m,m]`. The rotated seeds generate the full
integer dual, so such a vector is an original lattice point. The first
frame already has full rational rank, making this real locus finite.
Conversely (1) shows that every original lattice point in the cap satisfies
all intervals. Hence the zeros inside the cap are EXACTLY `L intersect
{q<=B}`, including zero. The independent first-frame equations together
with (7) give the radical split ideal described in
[FINITE_GRID_RADICALITY_AND_SKETCH_READOUT.md](FINITE_GRID_RADICALITY_AND_SKETCH_READOUT.md).

Evaluating all dense measurements and their univariate products takes
`O(N(N+m))=O(N^5)` arithmetic circuit operations. In coordinates `y=Dx`,
the first measurements are coordinates and the others have the centered
coefficient rows c and their signed shifts. These coefficients have the
height bound above, and `d!` has `O(m log(m+1))` bits. Thus the MEMBERSHIP
circuit in this grid has polynomial coefficient bit height in N independent
of original input height. Its transformed dense objective

    y^T (D^-T G D^-1) y

retains its own written height and must be charged. No low-width or
low-support presentation of that quadratic objective is inferred.

An accepted certificate can be verified from the integer seeds, the exact
orbit-generation HNF, the original incumbent B, and all rational checks
`B u_a G^-1 u_a^T<=m^2`. Unknown successive minima do not enter this
verification. The approximation theorem proves the acquisition bound.

## Scope of the positive composition

The same operation works directly on the full nonfree input. No unknown
minimum, favorable chart, ideal factorization, or numerical-index bound is
supplied to the algorithm. Compared with the prior paired-frame construction,
the present argument avoids its cap-retaining filtration and tight-frame
preparation when the desired output is only short module generators and
the interval certificate. Formula (5) also removes the rank dependence
from the generation-probability estimate.

The result does not bound exact readout from the finite locus. Only 2r
orbit seeds are needed, but their complete translated scalar data still
have ordinary rank N, and compatible minimum-energy selection can retain
a large separator or difficult integer fibers. Small K-trace images and
their joint saturation remain valid operations; no uniform geometric gain
from one such image is asserted here.

This is a composition of the published approximate-minima theorem, classical
geometry of numbers, and the already documented random quotient-generator
method. The parent and independent auditor completed full saved-text review,
including the probability constants, exact acceptance, centered-coordinate
heights, signed rotations, and the 2N-term SOS. See
[FULL_INPUT_PAIRED_GENERATORS_INDEPENDENT_AUDIT.md](FULL_INPUT_PAIRED_GENERATORS_INDEPENDENT_AUDIT.md).
