# A globally acquired bounded-degree lattice-membership certificate

This is an unconditional acquisition corollary of the published approximate
successive-minima algorithm. It gives a polynomial-degree, compact,
integer-valued, exactly invariant SOS whose real zero set inside an acquired
incumbent ball is precisely the original lattice in that ball. It does NOT
give quasipolynomial minimum-energy readout. No quantum execution or new
arithmetic experiment is claimed.

The [source-scope audit](PAPER_BB_DUAL_PREPROCESSING_SCOPE_AUDIT.md) records the
exact published input, rank, output and failure conventions. The earlier
[interval construction](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md)
assumed a supplied measurement frame of affordable normalized width. The
argument here acquires such a frame for every admissible marked input,
including nonfree modules and arbitrary invariant rational metrics. It uses
the actual [published theorem B(b)](../../research_sources/formal-math/lattices/proof/QL/Papers/P01/Modules.lean),
not the exact-SVP theorem sought in this repository. The
[peer audit](GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md) checks the composition.

The repository already had a bounded joint-generator operation in
[PRIMITIVE_PAIRED_FRAMES.md](../../PRIMITIVE_PAIRED_FRAMES.md). The
[full-input paired-seed refinement](SHORT_MODULE_GENERATOR_ACQUISITION.md)
reuses that operation on ordered approximate dual outputs with a
rank-independent success bound. Its 2r seeds and 2N scalar summands reduce
the circuit bound to O(N^5). The entrywise-completion proof below is a
separate simple construction; few module generators were already available
in the repository and are not claimed as a new discovery here.

## Input and the two approximate calls

Let the original lattice be Z^N with integral positive-definite Gram G,
N=rn>=2, where n is dyadic and the supplied integral action satisfies
J^n=-I and J^T G J=G. The proof also works for rational G; integrality will
only be used in the final nonzero threshold test. Put

    mu = lambda_1(L)^2,   a=11N.

Theorem B(b), with its zero-error-or-failure output convention, supplies
N independent words y_j satisfying

    ||y_j|| <= Phi_N nd_j(L) <= Phi_N lambda_j(L),
    Phi_N=(sqrt(N)+7)^2/(2 pi)<11N.

In particular its FIRST primal word v gives an original-coordinate incumbent

    B=v^T G v,        mu <= B <= a^2 mu.                 (1)

Use the theorem a second time on the metric dual. In its integer coordinate
basis the dual input is (G^-1,J^-T). It is admissible: J^-1=-J^(n-1) is
integral, and J^-T preserves G^-1 and has nth power -I. Rational Gram matrices
are allowed by the published definition; if an auxiliary interface requires
integrality, multiplying by det(G) clears denominators without changing the
rescaled approximation guarantee. Ring degree and module rank are unchanged.

The dual output gives independent integer covector rows d_1,...,d_N with

    max_i ||d_i||_(G^-1) <= a lambda_N(L*)
                          <= a N/sqrt(mu).              (2)

The final inequality is Banaszczyk's length-unit transference bound
lambda_1(L) lambda_N(L*)<=N, source-checked in the
[degree preflight](SMALL_MEASUREMENT_DEGREE_PREFLIGHT.md).

Each published call is bounded-time and correct or an explicit failure,
with success probability at least 1/2. Repetition of failed calls has constant
expected overhead; a fixed O(log(1/epsilon)) repetition cap gives failure
probability at most epsilon for the two-call acquisition. There is no false
certificate on failure. All calls, including failures, are charged.

## Completing the full dual without enumerating its index

Put the independent d_i in the rows of the nonsingular integer matrix D.
Compute C=D^-1 exactly, round each entry to a nearest integer with a fixed
tie convention, and call the resulting integer matrix K. Then

    R=I-KD=(C-K)D                                       (3)

is an integer matrix. The nonzero rows of D and R, denoted a_1,...,a_M,
generate the ENTIRE original dual Z^N, since I=KD+R. Here M<=2N.
No index enumeration, principality assumption or free cyclotomic basis is
needed. In particular a generating frame, rather than a short lattice
basis, is sufficient.

The triangle inequality and |C_ij-K_ij|<=1/2 give

    ||R_j||_(G^-1) <= (N/2) max_i ||d_i||_(G^-1).

For N>=2 it follows that every retained row obeys the convenient weaker bound

    ||a_j||_(G^-1) <= a N^2/sqrt(mu),
    sqrt(B) ||a_j||_(G^-1) <= a^2 N^2 = 121N^4.          (4)

Exact rational inversion, rounding and multiplication have polynomial cost
in N and the written input/output lengths. The numerical value of det(D)
does not enter the operation count. This is full-dual generation in the
original coordinates, not replacement by a saturated primal superlattice.

## The compact invariant SOS

Set m=121N^4, d=2m+1, and define the odd univariate polynomial

    f_m(T)=binom(T+m,2m+1)
          =product_(u=-m..m)(T-u)/(2m+1)!.

It is integer-valued at every integer, including negative integers. Its
simple real roots are exactly the integers from -m to m. The elementary
endpoint estimate proved in the interval note is

    max_(T in [-m,m]) |f_m(T)| <= 1/(4d).                (5)

Now form

    F_J(x)=sum_(k=0..n-1) sum_(j=1..M) f_m(a_j J^k x)^2. (6)

Every rotated row is integral and has the same dual norm as its source row.
For q(x)=x^T G x<=B, (4) bounds all its measurements by m. Thus

    0 <= F_J(x) <= Mn/(16d^2) <= 2N^2/(16d^2) < 1.       (7)

The polynomial is integer-valued on the original lattice, so every lattice
point in the cap makes it zero. This is a strict integer-valued SOS
certificate, without any assertion that its full value ideal is the unit
ideal. Moreover F_J(Jx)=F_J(x): shifting the orbit sum replaces k=0 by k=n,
and f_m(-T)^2=f_m(T)^2 because J^n=-I.

For real x, a sum of squares vanishes precisely when every summand does.
Its zero set therefore consists of points whose measurements a_j J^k x
are all in the integer interval [-m,m]. Already k=0, full-dual generation
in (3) forces x to have integer original coordinates. Conversely (4) puts
every original lattice point in the cap in those intervals. Consequently

    {x in R^N : q(x)<=B, F_J(x)=0}
       = {x in Z^N : q(x)<=B}.                           (8)

The full real zero set is finite, of cardinality at most (2m+1)^N, using the
independent rows of D. It contains v and every shortest nonzero word. Every
nonzero point in the entire real zero set is a lattice word, so minimizing
q over its nonzero points is exactly the original SVP, even without adding
the cap. For integral G and an integer 1<=T<=B, threshold feasibility is
equivalently

    F_J(x)=0,          1<=q(x)<=T.                       (9)

The lower bound excludes zero; it is valid because q takes positive integer
values on nonzero lattice words. No corresponding unit energy gap is
asserted for an unscaled rational Gram matrix.

## The joint ideal is already radical and split

Retain the individual equations f_m(a_j J^k x)=0 as a polynomial system
over Q. Its N equations from the rows of D alone admit coordinates y=Dx
and the explicit algebra decomposition

    Q[x]/(f_m(d_1 x),...,f_m(d_N x))
       = product_(u in {-m,...,m}^N) Q.                  (10)

Indeed f_m is square-free and splits over Q, and D is invertible over Q.
Adjoining all other residual/orbit equations quotients this product of
fields by an ideal, merely deleting factors. Therefore the FULL joint ideal
is radical and zero-dimensional. All its complex points are rational,
real and, by (3), integral in original coordinates. It has no extraneous
complex roots or nilpotent structure. The one SOS equation alone is only
asserted to describe its REAL locus; one must not transfer that assertion
to the complex hypersurface defined by the SOS alone.

There is also an exact N+1-generator presentation: keep the N independent
interval equations and add F_J. At every factor in (10), F_J is a sum of
squares of rational values, zero exactly when every residual equation is
zero. It deletes exactly the same factors. Thus these N+1 equations
generate the same radical ideal as the entire system, not just the same
real zero set. This gives strong algebraic rigidity, but the dimension
of the split quotient as a Q-vector space can remain exponential.

## Numerical degree, representation and independent acceptance

The degree of (6) is 2d=484N^4+2. It has at most 2Nn univariate ridge
summands and a direct product circuit of O(Nn(N+m)) arithmetic operations,
hence O(N^6) when n<=N. The factorial denominator has O(m log(m+1)) bits.
The measurements a_j J^k can be acquired by exact integer matrix products;
their written heights and all intermediate heights are charged. There is
no expansion into the N-variable monomial basis.

For fixed small ring rank, the two published calls cost
exp(O_r(log^2 n)) times a fixed polynomial in original written bits. Exact
postprocessing, including polynomial work in the acquired output length,
preserves that form. More generally the precise published rank-dependent
bound applies; it is quasipolynomial in n for polylogarithmic ring rank.
This is an algorithmic corollary of that theorem, not a practical quantum
implementation. The printed sampler hypothesis is discharged by its proved
corollary; the actual Lean export has no external sampler assumption.

The final data have a particularly simple independent acceptance test:

1. Check the original input identities and a nonzero original word v with
   q(v)=B.
2. Check integrality of D,K,R, nonsingularity of D, and I=KD+R; retain
   the nonzero frame rows.
3. Check each exact rational inequality B a_j G^-1 a_j^T<=m^2.

These facts suffice to check (6)-(8) without knowing mu or verifying an
approximation guarantee. The source theorem guarantees acquisition of
passing data; acceptance does not rely on a hidden shortest-vector oracle.

## The remaining readout obligation

This removes the earlier missing hypothesis of a supplied affordable full
measurement frame. Uniform certificate existence and acquisition are now
explicit for this finite-locus construction. The acquired real locus still
has up to 2^O(N log N) points. Generic elimination or integer-grid enumeration
has ordinary dimension N; small ring rank does not turn these real trace
equations into a system with only r scalar variables over the number field.

Polynomial multiplicity or the existence of extra complex components is
therefore not the difficulty for this construction. The remaining task is
to exploit their acquired integer compatibility and
invariant quadratic energy so as to recover the least-energy nonzero point
in exp(polylog n) times fixed-polynomial original-bit cost, including every
unsuccessful branch. Neither finiteness, the SOS norm margin, exact symmetry,
nor a compact tensor representation alone supplies that readout. The global
exact-SVP goal remains open.

The [adaptive degree refinement](ADAPTIVE_INTERVAL_FRAME_DEGREE.md) uses
the repository's existing nearest-plane completion to obtain normalized
width O(N^(7/2)). Its common-width alternative needs no further power:
it gives a J-invariant SOS of degree O(N^(7/2)) and direct orbit circuit
size O(N^(11/2)). Per-row intervals with small even powers remain an
alternative for smaller actual circuits. Both retain exact cap membership
and an unpowered split radical presentation, without asserting a new
minimum readout. The [sketch/readout audit](FINITE_GRID_RADICALITY_AND_SKETCH_READOUT.md)
specifies what sparse-span JL, residual sketches and scalar coding preserve.

## Review record

The peer independently checked the full-dual construction, published
interface, interval score and symmetry in
[GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md](GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md).
The independent auditor completed full saved-text review, including the
subsequent radical-ideal and N+1-generator section, in
[GLOBAL_MEMBERSHIP_CERTIFICATE_INDEPENDENT_AUDIT.md](GLOBAL_MEMBERSHIP_CERTIFICATE_INDEPENDENT_AUDIT.md).
The source reviewer separately checked the pinned PDF and actual Lean
statement/proof export. These are analytic/source reviews; no new theorem
build, mathematical experiment or quantum execution accompanied them.
