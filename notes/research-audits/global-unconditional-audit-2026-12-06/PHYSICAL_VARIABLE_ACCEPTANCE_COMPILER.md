# Compiling exact acceptance on the physical bit grid

An acquired Boolean verifier can be converted into an exact counting and
readout circuit at a cost controlled by the physical variables reused along
its multiplication paths. The construction uses explicit Boolean
interpolation, not a native equivalence oracle or a promised tensor train.
Once the reduced circuit is written, exact prefix counts are obtained by
one modular evaluation. No PIT or tensor-rank bound is then needed.

The parameter below is computable with a capped search. No uniformly small
bound for arbitrary cyclotomic membership-and-energy verifiers is proved.
This is an analytic construction; no mathematical executable, import,
experiment, or historical replay was run.

For exact support and witnesses without counts, the later
[affine-interface construction](AFFINE_INTERFACE_SUPPORT_READOUT.md)
conditions on shared binary linear readings and propagates actual affine
witness bases. Its height-compressed LLL composition uses an energy-only
verifier and deterministic preprocessing. Its context bound involves
circuit size, so its fixed original-bit accounting uses height compression
before compilation. Neither construction supplies a uniform cyclotomic
budget bound.

## Input, external parameters, and the measured overlap parameter

Let Y=(Y_1,...,Y_N) be the **physical** input bits. Let T denote external
parameters, in particular the bits of an energy threshold. Supply a
division-free arithmetic DAG V(Y,T), with rational constants written in
binary, of total written size s. External parameter assignments tau are
written INTEGER tuples; threshold parameters in particular are bits.
For each permitted such tau, suppose V(b,tau) lies in {0,1} for every b
in {0,1}^N and is the intended acceptance predicate. Ordinary Boolean
gates have their standard
integer arithmetizations, so a written Boolean verifier supplies this
property directly. The construction does not have to infer Booleanity of
an arbitrary rational circuit.

The T variables remain symbolic during compilation. They are never free
bits of the counted physical grid. Their number, constants, and circuits
are charged in s, even when they depend on the original input bit length.

For each gate g, compute its syntactic physical support S_g, ignoring T:
a Y_i leaf has support {i}, a T or constant leaf has empty support, and
an arithmetic gate has the union of its predecessor supports. These are
conservative syntactic supports, requiring no semantic cancellation test.
At a binary multiplication gate with predecessors g_1,g_2, put

    O_g=S_(g_1) intersect S_(g_2).

At all other gates put O_g=empty. Define

    kappa=max_path | union_(g on path) O_g |,             (1)

over directed paths from the output toward an input. Repeated occurrences
of the same variable count only once. In particular repeated squaring on
an already fixed small physical support does not raise kappa merely by
increasing depth or numerical degree. This parameter concerns the actual
written circuit; algebraically equivalent circuits can have different
values.

For a proposed budget k, propagate sets U along paths, initially empty,
replacing U by U union O_g and passing it to each predecessor. Memoize
the pair (gate,U). If a set has size greater than k, its stored predecessor
history gives a witnessed path violating that budget. Otherwise there
are at most

    s * sum_(j=0)^min(k,N) binom(N,j)                    (2)

states, up to polynomial support-set bookkeeping. This either certifies
kappa<=k or returns a genuine overflow witness; overflow is not an
emptiness or lattice exclusion certificate. Increasing k charges all
previous attempts and discovers the parameter at the same type of bound.
A simpler polynomial-time upper bound is the maximum path SUM of |O_g|,
but (1) avoids repeatedly charging the same variables.

## Constructing the reduced circuit

For a gate g and a partial assignment alpha of physical bits, construct
C_(g,alpha), the multilinear extension in the remaining Y variables of
the restricted gate function. Ignore assigned variables outside S_g and
memoize each resulting (g,alpha). T remains an unrestricted symbolic
parameter in every such circuit.

At leaves substitute the assigned physical value, or retain the leaf.
At addition and subtraction use the same operation on the two compiled
predecessors. At a multiplication gate set

    B=O_g minus domain(alpha),
    chi_b(Y_B)=product_(i in B) [Y_i if b_i=1 else 1-Y_i],

and write the interpolation circuit

    C_(g,alpha)
      =sum_(b in {0,1}^B) chi_b(Y_B)
          C_(g_1,alpha union b) C_(g_2,alpha union b).    (3)

The predecessors' remaining physical supports are disjoint after the
shared variables B have been assigned. They are also disjoint from the
variables in chi_b. Thus every term of (3) is multilinear in Y. At a
Boolean physical input exactly one chi_b survives, so (3) agrees with
the original product. Induction proves that the output C(Y,T) is
multilinear in Y and satisfies

    C(b,T)=V(b,T) for every b in {0,1}^N                 (4)

as a polynomial identity in the external parameters. Uniqueness is the
ordinary tensor-product interpolation theorem: a multilinear polynomial
vanishing on the Boolean cube is zero, by induction on its variables.

Every restriction context arises from assignments to overlap sets along
one original circuit path. Its domain therefore has size at most kappa.
There are at most

    s * sum_(j=0)^kappa binom(N,j) 2^j                  (5)

different gate contexts. Each uses at most 2^kappa interpolation branches
and polynomial(N) additional gates. Consequently the written reduced
circuit and deterministic compilation work are bounded by

    s * (N+2)^{O(kappa+1)},                             (6)

including support computation and capped discovery. The exponent on s
is fixed. This bound retains the original DAG rather than silently
unfolding all its paths. For formula input, the simpler recurrence gives
a bound s*2^{O(omega)} up to polynomial bookkeeping, where omega is the
maximum path sum of the overlap sizes.

No expanded monomial array is used. In particular, constant subcircuits
and powers with huge intermediate rational values remain circuits.
All written constants and all external-parameter circuitry are included
in s. The new interpolation constants are only 0,1,-1.

There is also an elementary ideal-circuit interpretation. For factors
A=A_0+X(A_1-A_0) and B=B_0+X(B_1-B_0),

    AB-[(1-X)A_0 B_0+X A_1 B_1]
       =(X^2-X)(A_1-A_0)(B_1-B_0).                    (7)

Applying this identity successively to the overlap variables and
propagating predecessor identities witnesses the reduction modulo the
Boolean equations. This is the existing compact equality-ideal proof
syntax; no semantic quotient-equality oracle is being invoked.

## Exact counts without expanding coefficients or integer values

Fix a permitted integer external parameter tau and a physical prefix pi. If L
physical bits remain unfixed, multilinearity and (4) give

    Count(pi;tau)
      =2^L C(pi,1/2,...,1/2;tau),
    0<=Count(pi;tau)<=2^L<=2^N.                         (8)

This is exact: the average of a multilinear polynomial on independent
fair bits is its value at their coordinate means. No positivity property
of the intermediate circuit gates is required; the final function is
the known Boolean acceptance predicate.

Let D_const be the positive product of the denominators of the original
written rational constants, with D_const=1 when all are integral. The
compiler adds no other constant denominators. Use the single modulus

    M=1+2^(N+1) D_const.                                (9)

It is odd, exceeds 2^N, and is coprime to every written denominator.
Its bit length is O(N+log D_const), polynomial in N and the written
constant bits. Invert 2 and the constant denominators by the Euclidean
algorithm and evaluate the compiled circuit modulo M, with T=tau and
the fixed/half physical inputs in (8). Multiply by 2^L modulo M.

Every rational operation is legitimate in this residue ring: all
possible denominator factors come from 2 and the written constants.
The result is congruent to the integer in (8). Its least nonnegative
representative is therefore the EXACT count, because that count is
less than M. No primality, factoring, floating-point separation, or
expanded coefficient bound is needed. Intermediate formal degrees and
numerical rational heights can be enormous without changing this
modular evaluation cost.

At a nonempty root, query the two next-bit counts and retain a positive
child. After N decisions this returns an accepted physical bit string.
Root count zero is exact emptiness for the supplied verifier and
parameter. Exact uniform sampling, if desired, uses the same counts
and ordinary finite-integer sampling with its separately specified
randomness budget. Witness or emptiness readout itself is deterministic.
The N=0 case is a single direct modular evaluation of the known Boolean
output. A rank cap or a lower bound on acceptance mass is unnecessary.

The total cost of compilation, any polynomial number of parameter
queries and physical prefix decisions is

    (N+2)^{O(kappa+1)} poly(s, written query bits).       (10)

All exponents in the polynomial factor are absolute. Unlike an existence
claim for a rank-one isolated acceptance tensor, (3) actually constructs
the representative on which (8) is evaluated.

## Compile once for original lattice energy thresholds

Use the already acquired global short-frame preparation for an original
ordinary dimension D lattice, written as Z^D with positive rational
Gram G. This preparation applies in the established fixed cyclotomic
rank scope, including nonfree modules. Separately charge its source
calls, their bit output, and their zero-error-or-explicit-failure interface.

On the successful source event it supplies an original incumbent of
energy B and an independent integral dual reading matrix A with

    mu<=B<=(11D)^2 mu,
    row_dual_norm(A)<=11D^2/sqrt(mu).

Consequently every original word through B has y=Ax in the
dimension-bounded integer box |y_i|<=m, for m=ceil(121D^3). These are
the existing bounds recorded in
[EXACT_PROJECTED_IMAGE_CERTIFICATES.md](EXACT_PROJECTED_IMAGE_CERTIFICATES.md).
There is no new approximation or Gaussian source claim here.

Before using the data, require A to be integral and nonsingular, and
require an original nonzero incumbent v with q(v)=B>0. Also verify the
exact rational inequalities

    B * (A G^(-1) A^T)_(ii)<=m^2 for every i.           (10a)

These are polynomial written-bit checks. They certify that ALL original
words through B lie in the stated box, by Cauchy--Schwarz, without
knowing mu or trusting an unchecked approximation claim. The source
bounds above guarantee (10a) on its successful output. A source failure
or failed validation returns explicit SOURCE_FAIL, not a lattice
exclusion. Every accepted preparation is sufficient for the exact
readout below, independently of how it was obtained.

Encode each integer y_i by its offset in {0,...,2m}, using a fixed bit
length and rejecting larger binary codes. Thus

    N=D ceil(log_2(2m+1))=O(D log(D+1))                 (11)

physical bits suffice, independently of the original coefficient height
beta. The exact full image and word inverse are

    y in A Z^D,                  x=A^(-1)y.

They are acquired by the previously priced integer linear algebra;
integrality of this inverse is part of the verifier, not an assumption
that every box point is an original word.

Clear G by a positive integer Q_G, so H=Q_G G is integral, and let the
threshold T be the binary encoding of an integer t in [0,t_0], where
t_0=Q_G B is the incumbent's integer energy. Construct ONE Boolean
circuit V(Y,T) accepting precisely the codes with

    y in [-m,m]^D intersect A Z^D,
    x=A^(-1)y !=0,              x^T H x<=t.             (12)

All image, divisibility, range, and original dense-energy tests are
retained. They have polynomial written-bit circuits. For example, with
a=det A and z=adj(A)y, test divisibility of each z_i by a and compare
z^T H z with a^2 t. This avoids treating a rational inverse evaluation
as an unconstrained extra variable. Original nonzero and final energy
verification remain available independently.

The threshold word may have polynomial(beta,D) bits. It is an EXTERNAL
parameter, not a free register of the counting space. Supports and
overlaps in (1) ignore these bits, and (3) compiles over Q[T] only once.
For every subsequently supplied Boolean threshold word, C(Y,T) is the
correct multilinear extension in Y. The circuit size s and all threshold
arithmetic may depend polynomially on beta; neither the context count
in (5) nor N in (11) gains a beta-dependent exponent.

Exact occupied-threshold decisions from (8), ordinary binary search
on [0,t_0], and final positive-prefix descent find the original minimum
and an original word for every accepted preparation. Only O(log(t_0+1))
threshold queries are needed, hence a fixed polynomial in written bits.
This yields the explicit cost

    source_cost
      +(D log(D+1)+2)^{O(kappa+1)} poly(D,beta).         (13)

In particular, kappa=polylog(D) would give quasipolynomial dimension
cost with a FIXED exponent on beta. No polynomial(beta)-length energy
register has been made a free input of an N^{O(kappa)} search. The
deterministic postprocessing is exact on accepted data. SOURCE_FAIL and
the witnessed kappa-budget OVERFLOW remain explicit outcomes; neither
is reported as an empty cap. Thus correctness of a returned minimum is
zero-error, while uniform quasipolynomial success still requires a
small-kappa guarantee and the priced source success interface.

## Why generic quotient evaluation is a different operation

The finite-grid algebra over a field F is a split product

    F^Omega=product_(w in Omega) F.

Its primitive idempotents delta_w are orthogonal and sum to one.
A unital F-algebra map into an extension field sends them to 0 or 1,
with exactly one image equal to 1. It therefore selects one grid
coordinate. More generally, a map into k-by-k matrices over an extension
field has at most k nonzero primitive-idempotent images: their disjoint
image spaces sum to the k-dimensional space. Hence q such classical
algebra evaluations inspect at most qk grid factors. An unknown singleton
defect outside those factors is invisible to those queries.

This is a narrow statement about algebra-preserving evaluation queries,
not a lower bound for reading a supplied circuit, quantum algorithms,
nonhomomorphic aggregation, or structured tensor contraction. In
particular it does not apply to (8). The half-point functional uses the
ACQUIRED reduced polynomial representative; it is not a homomorphism of
the Boolean quotient. For instance X^2=X in that quotient, whereas
(1/2)^2 differs from 1/2. The price paid by (3) is what makes the
aggregate (8) available without confusing formal polynomial identity
with equality as functions on the finite grid.

## Prior credit and the exact remaining structural issue

Boolean Shannon interpolation and knowledge compilation are standard.
Darwiche and Marquis, [A Knowledge Compilation Map](https://arxiv.org/pdf/1106.1819),
JAIR 17 (2002), Section 5, printed page 241, explicitly condition on all
variables shared by two factors to enforce decomposability and identify
this as generalized Shannon expansion. That primary passage was opened
and read for this note. The present work is a measured DAG-context and
lattice bit-cost composition of that operation, not a novelty claim for
the conditioning identity or recursive conditioning.
The repository already prices decomposable Boolean circuits, exact
emptiness, and prefix restrictions in
[PROJECTED_WINDOW_STATE_COUNTS.md](../../PROJECTED_WINDOW_STATE_COUNTS.md).
[FRESH_GATE_SEARCH.md](../../FRESH_GATE_SEARCH.md) gives a different
input-measured representative-family algorithm using multilinear
features and fresh external directions.
[SIGNED_ROOT_WINDOW_SELECTION.md](../../SIGNED_ROOT_WINDOW_SELECTION.md)
already obtains deterministic physical readout from written marginal
ROABPs and uses exact signed histograms for compatible views. Those
results are not replaced or claimed as new here.

The Boolean reduction identities in (7) use the existing representation
of [COMPACT_TENSOR_PROOF_CIRCUITS.md](COMPACT_TENSOR_PROOF_CIRCUITS.md).
[CIRCUIT_PREFIX_RANK_READOUT.md](CIRCUIT_PREFIX_RANK_READOUT.md) instead
uses PIT to learn a FORMAL polynomial prefix span for supplied charts.
It does not silently reduce modulo the physical grid. The native inverse
learner in [LEARNED_NATIVE_INVERSE_TENSOR.md](../../LEARNED_NATIVE_INVERSE_TENSOR.md)
supplies a genuine equivalence test by contracting squared defects, with
actual inverse ranks and contraction costs charged. The present compiler
requires neither that oracle nor its rank guarantee.

The particular composition here is the discoverable path-union/context
bound (1)--(6), exact modular count (8)--(9), and the compile-once
threshold application on dimension-bounded PHYSICAL bits in (11)--(13).
It keeps all original arithmetic and dense energy in the verifier while
holding the original bit height in a fixed polynomial factor. It does
not assert that the accepted function has small tensor ranks or that
such ranks must be learned before readout.

A polynomial-size Boolean verifier alone does not give small kappa:
one multiplication of two full-support expressions can already put all
N physical variables into O_g. Repeated powers of a small-support
expression are priced by that support rather than their depth, but a
dense linear reading generally has full physical support in this
encoding. Rewriting, conditioning, or an acquired different coordinate
representation may improve the parameter; their construction and
global minimum coverage must then be proved. No all-input cyclotomic
bound on kappa, and hence no unconditional quasipolynomial exact-SVP
theorem, is claimed.

## Review status

The root, proof auditor, and results auditor checked the principal
derivation before writing and completed final full saved-text reviews
with PASS. These include the integer-parameter clarification, explicit
source-acceptance checks (10a), fixed original-bit exponent, and exact
returned-minimum versus explicit-failure semantics. This note is an
analytic constructor, not an implementation or experiment.
