# Joint value division to geometric cover: fixed compiler protocol

Status: source preparation only. Root and independent source review must
precede sealing and the one run. No old experiment, solver or checker is
rerun. This is a new implementation of a joint arithmetic division feeding
an existing compact norm kernel and complete line readout. The family and
its minimum were already understood; no new hard SVP class is claimed.

## Four original marked inputs

For m=2,4,8 set E=Q(zeta_(4m)), n=2m, L=O_E^2, and M=2^64. Use the
linear-first Hermitian metric

    H_M = [[2M, M(1+i)], [M(1-i), 2M+1]].

The physical Gram is its normalized trace in the standard power basis.
Its dimension is4m. The marking is multiplication by zeta on both tracks.
Only G,J and an input ID are given to the compiler. The compiler validates
them, recognizes the full displayed metric identity, recovers M, and obtains
the initial word from the least-energy ordinary basis column. It receives
no product polynomial, divisor, line, minimum or expected result as input.

The fourth input is the m=2 Gram with I_n added to its first diagonal block,
with the same marking. It remains positive and marked but fails the declared
metric recognizer. It must return UNKNOWN with a checked incumbent. This
tests a genuine unsupported input, not invalid-matrix handling.

Use the incumbent B=2M as the candidate cap on recognized inputs. This covers
all words through the incumbent, including ties. No numerical-B loop is
permitted. The common energy content is recorded but gives no useful
rounding here. The fixed M is a written-height control, not a fitted value.

## Input-derived dictionary and new division

After recognizing the metric, generate its six written factors

    f=x y (x+y)(x-i y)(x+(1-i)y)((1+i)x+y),
    F=Norm_(E/Q(i))(f).

This dictionary is the existing six-factor family construction. The new
step acquires a previously unused joint value divisor by sparse-subset
tensoring; it is not a new power-reacquisition or SOS theorem.

First enumerate all20 three-factor subsets and all four source pairs over
F2. A subset is eligible precisely when its product vanishes on all four
pairs. There are eight eligible triples, comprising four unordered pairs
of complementary triples. Choose the lexicographically first such pair;
no partition is supplied to the compiler. Each eligible triple norm is
divisible by rho, so tensoring the two divided norms gives F/rho^2,
unit-equivalent to F/2. Save all failed subsets as well as all eligible
partitions. Individual factors and all15 pairs fail this first-layer test.

Put pi=1-zeta and rho=1-i. For m>=2, B_loc/pi^2 has four elements and the
norm modulo rho^2=(2) is the ring isomorphism pi -> rho. In this quotient,
i=1 and 1+i=1-i=0, so

    f = [x y (x+y)]^2.

Every x,y residue pair has xy(x+y)=0 modulo pi, hence the square vanishes
modulo pi^2. As a separate cross-check, acquire all16 low-quotient pairs,
their six individual norm residues, and their product. All products zero
certify F in2Z[i] for every original lattice word. Individual columns and
all15 pair products have a witnessed nonzero first residue; the new dyadic
division therefore is not supplied by single/pair normalization.

The quotient reduction is justified by the exact norm formula modulo2:
for z=sum a_j zeta^j, N(z)=sum i^j a_j^m modulo2. Since m is dyadic and
m>=2, this depends only on the two pi-digits and gives the stated map.
Finite evaluation is on this proved complete quotient, not a heuristic
sample of the physical lattice.

Compute F(pi,1) exactly by six relative multiplication determinants and
norm multiplicativity. Each selected triple has rho-valuation1. The product's
rho-valuation is2: x and x+rho*y each have pi-valuation1, and the other
four factors are units. This proves the dyadic division is exact and
rejects an attempted division by4. No maximal odd divisor is asserted.

Also certify physical coefficient primitivity. Restrict x,y to independent
Gaussian coefficient variables, obtaining F=f^m. Expand only this binary
restriction (degree6m), acquire its Gaussian coefficient gcd, and test
that it is a unit; do not assume a hardcoded coefficient list. Thus the
division by2 is a value correction that coefficient-content
normalization cannot supply. No full physical coefficient tensor is built.

## Corrected geometry and exact readout

Acquire the local degree-six Gaussian monomial Gram from the inverse metric
H_0^{-T}, where H_0=[[2,1+i],[1-i,2]]. Compute the full49 entries and the
pairing of f; the expected pairing1/48 is a check, not solver input.
Tensor across the m relative embeddings and use the verified identity
q_M=M q_0+q_can(y). The resulting whole-ball bounds are

    |F|^2 <= (1/48)^m (q_M/M)^(6m),
    |F/2|^2 <= (1/4)(1/48)^m (q_M/M)^(6m).

At B=2M the raw score is(4/3)^m and the newly divided score is(4/3)^m/4.
The acceptance rule is the exact rational strict comparison divided_score<1.
The main m=2,4 cases should pass with4/9 and64/81 while their raw tests fail.
The m=8 case acquires the same valid divisor but its fixed-reference score
16384/6561 fails; preserve UNKNOWN and its incumbent. No stronger SOS,
power, alternate reference or post-outcome retry is added.

On acceptance, Gaussian integrality forces F/2=0. A field norm is zero only
when its argument is zero, so every candidate lies on one of the six factor
lines. Acquire all six original-coordinate line bases using the Gaussian
primitive generators, in factor order,

    (0,1),(-1,0),(-1,1),(i,1),(-1+i,1),(-1,1+i).

Each has a unit coordinate, yielding an explicit integral complement and
unimodular completion; this proves saturation. Check marking transport and
the exact child Grams. They are scalar canonical Grams with scalars
2M+1,2M,2M+1,2M+1,2M+1,2M+2 in that order. Their coefficient minima are one, so child
bounds and the original checked basis witness certify minimum2M. This is
complete locus readout, not just a passing congruence or a low-rank module.

## Independent checks and fixed cost

The checker imports no producer arithmetic. It uses recursive quadratic
norms as an independent route to the relative determinants, verifies all20
triple tests/four complementary partitions and all16
quotient evaluations, the calibration and restricted coefficient gcd, and
checks the49 kernel entries by an exact diagonal-coordinate contraction.
It also computes all six actual factor norms on all16 quotient representatives
and reduces those independently obtained Gaussian integers modulo2; with
calibration, that is102 independent field norms per recognized case.
It verifies every original-coordinate completion/child Gram and witness.

For the m=2 input only, enumerate the fixed box {-1,0,1}^8, exactly6561 words,
as an independent ordinary reference. It is the complete ball throughB:
exact inverse-Gram coordinate bounds are below2 in squared magnitude.
This reference is verification only, never a producer input. No physical
enumeration is run at m=4 or8. Reject corrupted divisor4, a kernel score,
and a child/original-input binding. The fourth input remains a saved decline.

Proposed fixed limits: producer15seconds, checker15seconds, whole wrapper
35seconds including startup and orchestration; seal/input-copy time measured
separately. Publish each completed case atomically and preserve partials,
stdout/stderr and all failure records. Record all41 size1/2/3 subset tests,
all164 first-layer evaluations (80 from triples), all16 second-layer values, field
norm calls, determinant work, kernel contractions, coefficient-gcd work,
child constructions, reference words, maximum recorded numeric-bit sizes and times.
The field named max_rational_bits measures serialized numeric records;
it is not peak intermediate height or arithmetic memory. The initial
inventory omits the mutable active-process handle. The final inventory
includes that now-stable handle and both result records, but excludes itself
and the later completion/outer-process records. Complete cases are atomic;
an interrupted current case may leave no result, and remains unsupported.
Source/input construction and hashing are timed before the final seal write;
the wrapper times source-hash checks, process startup, producer, checker and
orchestration. Nested process timings must not be summed a second time.
The panel and both pure-Python workers share one process group; neither
worker creates subprocesses. Individual caps kill the worker process and
the outer cap kills the whole group, including the spawn/registration gap.
Launch/wait failures are written as structured failures without retry.
The run is performed only after this protocol and all sources pass review.

The scalar residue statements use
[two-layer norm linearization](../DYADIC_TWO_LAYER_NORM_LINEARIZATION.md).
The family and existing SOS/power repairs are in
[the six-factor note](../MIXED_SIX_FACTOR_ISOLATED_LINE_REPAIR.md).
[Joint norm resaturation](../JOINT_NORM_RESATURATION_BOUNDARY.md) explains
why newly coupled observables require fresh arithmetic normalization;
[relative norm acquisition](../RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md)
supplies the compact norm-kernel/readout context. Coefficient primitivity
is acquired exactly in this run. The kernel is the existing homogeneous
product reference. The new practical
connection is acquiring the joint value division, transporting its exact
scale into that kernel, and finishing its saturated line cover. Auxiliary
even-energy reasoning and the earlier SOS/power certificates also solve
this family; no separation from all richer arithmetic is claimed.
