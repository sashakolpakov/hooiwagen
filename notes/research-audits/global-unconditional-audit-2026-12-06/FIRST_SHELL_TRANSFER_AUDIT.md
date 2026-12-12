# An exponential transfer interface at the actual first shell

This audit concerns a proposed solver for the homogeneous two-weight integer
cycle: repeatedly compose its min-plus transfer, retain an arithmetic description
of the response, and discard branches above a physically priced incumbent. The
example below sharpens the earlier full-boundary obstruction to the **actual
global first-shell cutoff**, with only one shortest scalar orbit. It excludes
small exact min-plus factorizations of the full boundary response. It does not
exclude compact floor/residue expressions or an algorithm computing just the
global minimum.

The source reduction and the earlier full-transfer observation are in
[the homogeneous cycle](../../HOMOGENEOUS_INTEGER_CYCLE.md) and its
[independent audit](../original-target-2026-12-05/continuation/HOMOGENEOUS_CYCLE_AUDIT.md).

## An easy family with a large boundary response

Let n >= 2 be a power of two, t >= 2 an integer, h=t^n, M=1+h^2,
and Q=t^n+1. For an integer v put

    phi_h(v) = min { x^2+y^2 : x+h*y=v, x,y integers }.

Equivalently this is `(v^2+center_M(h*v)^2)/M`. In particular it is a
nonnegative integer, and it is zero exactly at v=0. The cycle objective is

    F(u) = sum_{j=0}^{n-1} phi_h(t*u_j-u_{j-1}),
    u_{-1}=-u_{n-1},  u in Z^n outside zero.

Its physical graph is

    Gamma = { (x,y) in R^2 : x+h*y in (t-zeta)R },
    R=Z[zeta], zeta^n=-1.

In the quotient R/(t-zeta)R = Z/Q, h=-1. Thus the graph equation is
`x(t)-y(t)=0 mod Q`. There is no coefficient-norm-one graph word: each
signed coordinate evaluates to a nonzero signed power t^j. The only graph
words of squared norm two are

    (x,y)=(+/- zeta^j,+/- zeta^j),  0<=j<n,

with matching signs. Indeed, two distinct signed powers cannot cancel modulo
Q except for matching powers on opposite tracks: their absolute difference
is below Q, and their sum is at most 2*t^(n-1)<Q. A single coordinate of
magnitude two has squared norm four and does not enter this argument.

These 2n words have nonzero x+h*y, so they correspond to nonzero cycle
strings. Their quotient is a signed scalar rotation of

    u=(t^(n-1),t^(n-2),...,1),
    (t-zeta)*sum_j t^(n-1-j)*zeta^j = Q.

Conversely a nonzero cycle has a nonzero physical lift and cannot have
energy below two. Hence the cycle minimum is exactly two and its complete
first shell has exactly 2n strings. The minimum and all witnesses are
computable in polynomial bit time. With t=2 the parameters have O(n) bits.

## An exact min-plus factorization needs exponentially many states

At cutoff T=2, the standard certified state interval has radius

    D=floor(sqrt(2*M)/(t-1)).

This follows from `phi_h(v)>=v^2/M` and the smallest-singular-value bound
`||(t-J)u|| >= (t-1)||u||`. Let

    L=floor(D/t)+1.

The full one-step transfer, capped above the cutoff, has entries

    K[a,b]=min(phi_h(t*b-a),3),  -D<=a,b<=D.

Take rows a_i=t*i and columns b_j=j for 0<=i,j<L. The resulting L-by-L
matrix C has diagonal zero and every off-diagonal entry strictly positive.

Suppose it has an exact min-plus factorization with k intermediate labels:

    C[i,j]=min_{1<=ell<=k}(A[i,ell]+B[ell,j]).

Each zero diagonal entry has an attaining label. If the same label ell
attains the diagonal at two distinct indices i,j, then

    C[i,j]+C[j,i]
      <= A[i,ell]+B[ell,j]+A[j,ell]+B[ell,i]
       = C[i,i]+C[j,j] = 0,

contradicting positivity. Therefore k>=L. The argument permits arbitrary
real entries and +infinity wherever the min-plus products are defined; it
does not require nonnegative factors.

For t=2, `D=Theta(2^n)` and `L=Theta(2^n)`. Thus a boundary-preserving
min-plus factorization already needs exponentially many intermediate labels
at the global minimum, even though that shell has just one scalar orbit.
This is not an artifact of an excessively loose interval radius. The exact
maximum absolute coordinate among first-shell strings is t^(n-1). Replacing
D by that smaller radius still leaves `floor(t^(n-2))+1` rows and columns in
the proof, exponential in n for t=2.

There is a corresponding linear transfer obstruction. For the uncapped
formal matrix `Z^phi_h(t*b-a)`, the same submatrix has constant coefficient
equal to the identity, so its determinant has constant coefficient one.
Its rank over a rational-function field is L. Exact linear factorizations
preserving all these boundary responses likewise need at least L coordinates.
The min-plus proof is independent of this formal-series observation.

## What this does and does not establish

Near-minimality of the global cutoff and a unique shortest scalar orbit do
not imply a small full transfer interface. In particular, pruning solely
from the cost of a local transition cannot discard the zero-cost diagonal
entries used above. They are cheap local transitions, not a claim that their
boundaries all occur on globally feasible closed paths.

After globally infeasible boundaries are removed, this example has only
the values `+/-t^j` (0<=j<n) on its first shell. Its geometric-progression
formula gives that global selection immediately. The exponential lower
bound therefore **does not persist after arbitrary global pruning**. It
cannot be promoted to a lower bound for the requested scalar minimum, for
signed-orbit aggregation, or for a general quantum algorithm.

A compact floor/residue expression already specifies the original transfer
using polynomially many bits. The unproved operation is composing and
extracting the globally compatible minimum while keeping total work
quasipolynomial in n and polynomial in the binary input length. A viable
proposal must specify its expression grammar, the cost and size after
composition, and a procedure for selecting compatible branches including
all rejected work. Matrix rank alone neither supplies nor excludes such a
nonlinear arithmetic procedure.

The key follow-up question is therefore: **what input-generated operation
removes globally infeasible boundary labels before paying for their literal
enumeration?** On this easy family the answer is explicit; no corresponding
uniform rule for arbitrary t,h is established here.

## Independent exact checks

The [standard-library replay](../../../code/research-audits/global-unconditional-audit-2026-12-06/check_first_shell_transfer.py) enumerates every
physical coefficient word through squared energy two on six instances:
`(n,t)=(2,2),(4,2),(4,3),(8,2),(16,2),(32,2)`. It checks the graph congruence,
complete shell, exact integral cycle preimage, local fiber price, and state
bound. It separately checks all entries of the indicated transfer minor
when its size is at most 200. The [recorded results](../../../code/research-audits/global-unconditional-audit-2026-12-06/first_shell_transfer_checks.json)
give exactly 2n signed minimizers in every case. A second agent reviewed the
enumeration and division formulas and independently reproduced that JSON.

The four small minors have 9, 144, 400 and 33,124 checked entries. The
degree-16 and degree-32 lower bounds use the proved diagonal argument rather
than enumeration of their enormous matrices. At degree 32 the lower bound
is 3,037,000,500 intermediate labels despite only 64 signed minimizers.
These are exact classical checks, not quantum runtime experiments.
