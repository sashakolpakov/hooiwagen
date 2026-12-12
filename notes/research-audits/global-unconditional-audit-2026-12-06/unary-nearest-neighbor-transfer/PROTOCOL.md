# Fixed nearest-neighbor unitary-ideal transfer protocol

**Source preparation approved; execution not authorized.** Parent, peer and
auditor have reviewed this fixed design. New source imports, fixtures, candidate
arithmetic, compilation, sealing and execution remain forbidden until full
source/checker review and separate once-only parent authorization. Existing
producer/checker/verifier mains are never rerun. No old frozen source changes.
The mathematical reference is the [nearest-neighbor transfer theorem](../NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md).

## Four inputs, in fixed order

Controls precede the main transfer. T is the standard negacyclic coefficient
shift, with T^n=-I. Construct each control exactly from its stated formula.

| Case | n | Canonical embedding B | Original G0,J,G' | Expected intersection index |
|---|---:|---|---|---:|
| 0 | 4 | I4 | I4,T,3I4+T+T^T | 1 |
| 1 | 2 | [[3,-4],[4,3]]/5 | I2,T,3I2+T+T^T | 5 |
| 2 | 4 | (2I4−T)(2I4−T^T)^-1 | I4,T,3I4+T+T^T | 17 |
| 3 | 32 | Saved acquired embedding | Saved original G0,J and perturbed G' | 193 |

The main B and G0,J come from
[sparse-factor-unary-theta/run/case_3.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/run/case_3.json),
whose original input id is `saved-unary-6`. G',J are copied from
[unary-trace-square-acquisition/run/case_1.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_1.json),
id `perturbed_nonprincipal_degree32`. Bind both source freezes, panels, cases,
independent statuses and the exact common original basis. The earlier minimum 3,
theta prefix, representative list, short word and spectral-factor search output
are not decoder suppliers. Only B and original matrices are used arithmetically.

Fresh checks: all dimensions; invertibility; G0=B^T B positive integral; original
J integral; BJ=TB; J^n=-I; and G'=G0(3I+J+J^-1)=B^T(3I+T+T^T)B positive integral. Also bind
J^T G' J=G' and the corresponding T-isometry of the canonical metric.
For each case select the first least-diagonal original basis word and verify its
original energy: 3 for controls, 9 for main. Those are fixed expected checks,
not supplied answers to a minimum search. Source mismatch is retained as failure;
a valid unsupported index structure is a declared decline, not a substitute run.

## Complete intersection, quotient and action acquisition

Form the rational column-generator matrix [B^-T | I_n]. Clear its exact common
denominator D and acquire its full integer column lattice W by HNF. No primitive
saturation is allowed. Store generators, D,W and the rational lattice basis
K=W/D. Set H=K^-T=D W^-T. Verify H integral and B^-1 H integral, giving inclusion
in both lattices. Independently certify that W is the full image by inclusion
and the Smith determinantal index of the original generators. This proves
H Z^n=I intersect Z^n. Check both indices

    |det H| = |det(B^-1 H)| = p.

For p>1, verify p is the prescribed odd prime, pB integral, and [I:M] cyclic of
order p. Choose the first nonintegral row of H^-1 and set

    a=p*row(H^-1) mod p.

Verify a nonzero, aH=0 mod p, and hence M={z in Z^n:a·z=0 mod p}. Record the
row and full equation. Choose v as the first nonintegral original B-column.
Take its first coordinate with pv nonzero modulo p. Extended Euclid gives the
modular inverse, and a candidate lambda from the same coordinate of pTv.
Verify **H^-1(Tv−lambda*v) integral**, rather than trusting this coordinate alone.
Verify lambda^n=-1 mod p and exact order 2n by the dyadic order argument.

Acquire quotient orbits in deterministic order: zero first; repeatedly take the
least unused nonzero class and mark its complete lambda orbit. Save every orbit
and disjoint full coverage of 0,...,p−1. Expected representative counts are
1,2,3,4 in cases 0,1,2,3; the nonzero representative values are not pre-supplied.
For p=1 the quotient is trivial: a=0, v=0, lambda is not used, sole class 0.

For each representative c, center r=p*c*v modulo p in
[-(p−1)/2,(p−1)/2], and acquire the exact integer shift w=c*v−r/p.
Put b=a·w mod p. Then c*v+M consists exactly of r/p+z with a·z=b mod p.
For p=1 use r=w=0,b=0. Store every r,w,b and the original membership identities.

## Full physical box and deterministic transfer

The physical radius is fixed at 3 for every case. For coordinate i acquire

    Z_i = {z integer : −3 <= r_i/p+z <= 3},
    t_i(z)=r_i+p*z.

Enumerate every digit increasingly. There are at most seven digits per position.
The inequality q'(y)>=||y||² and the verified incumbent<=9 prove the physical
box contains a global minimum. No coordinate, syndrome, coset or first digit
may be removed using an observed cost, prior answer or a new hypothesis.

Process every representative and every first digit z0 in that order. For a
fixed context retain D_i(s,k,epsilon), with syndrome0<=s<p, current digit index
k in Z_i, and the nonzero flag epsilon in{0,1}. Store the dense flat layout
index=((s*|Z_i|)+k)*2+epsilon, even when entries are unreachable. Initialization:

    D_0(a0*z0 mod p, index(z0), [t0!=0])=3*t0²;
    all other entries = INF.

For layers i=1,...,n−1 and every finite previous state, try EVERY digit z in Z_i:

    s'=(s+a_i*z) mod p,
    epsilon'=epsilon OR [t_i(z)!=0],
    candidate=D_(i−1)+3*t_i(z)²+2*t_i(z)*t_(i−1)(previous digit).

Take the least cost; ties take the least previous flat-state index. Iterate
previous states and new digits in increasing order. At the final layer consider
every digit with s=b and epsilon=1, adding the mandatory negative wrap term

    −2*t0*t_(n−1).

Save every terminal value or unreachable flag and the context minimum.
A FINITE context minimum has an attaining path. If every eligible terminal is
unreachable, retain INF and an empty-path marker for that context; do not invent
a witness or label the complete global schedule incomplete merely for that reason. Process ALL contexts after every improvement. The overall tie
order is cost, representative order, first-digit order, terminal flat-state
index. Final zero is not accepted; epsilon cannot be omitted even for class 0.

**No partial-cost pruning.** Cross terms and closure can be negative, so a
partial value greater than the incumbent's scaled energy is still retained.
All finite costs use signed64 arithmetic. INF=2^63−1 is a separate sentinel and
never participates in addition/comparison arithmetic as a finite cost. Since
|t_i|<=3p, all finite partial or closed energies have absolute value bounded by
45*n*p²<=53,638,560 here; multiplication and subtraction are computed signed64.
No saturation, truncation or floating-point number appears.

## Compact complete certificates, not a second optimizer

For each completed context publish every layer's dense costs and predecessor
indices in one atomic binary file. A cell is little-endian signed64 cost plus
unsigned32 previous flat-state index: 12 bytes. The predecessor sentinel is
2^32−1. Initial finite and all unreachable cells use that sentinel; every other
finite cell has a valid previous-layer index. Header/manifest data bind case,
representative, first digit, all layer dimensions, input parameter digest, format
version, byte length and SHA256. A file is proof-relevant only after all its
layers are closed and atomically published. Retain orphan temporary files after
interruption; never treat a partial table as complete.

The independent checker reconstructs original rational matrices, dual image
lattice, syndrome, quotient action, all orbit coverage and every digit list
without importing producer code. Its compiled stream checks the following:

1. The entire initial layer has exactly the prescribed finite cell.
2. For every finite preceding entry and every allowed new digit, the target
   entry is finite and its stored cost is at most the exact candidate value.
3. Every finite entry after the initial layer has a valid predecessor whose
   syndrome/digit/flag transition is correct and whose candidate value equals
   the stored cost. Unreachable entries have the sentinel predecessor.
4. For every transition attaining a target's stored value, the saved predecessor
   is no greater than that transition's predecessor index, checking the tie rule.
5. Every terminal syndrome, flag and negative wrap term is checked, including
   terminals that do not minimize. Context/global minima and deterministic
   backtracking are then verified from the complete tables.

The transition inequalities give one direction of the Bellman equality; attained
predecessors give the other. The checker never minimizes into a second dynamic
programming table. It reads one context at a time and verifies a certificate.
This separation is additional to the independent rational/Smith preparation.

After each completed context, atomically publish a small summary and the current
strict-improvement physical word, if any. Such a word is not reported as an
original-lattice witness until exact readout verifies B^-1(t/p) integral and
checks its original G' energy. The separate readout stage validates every
published improved word and the final minimizing word. It may validate a saved
word after an interrupted transfer; this can improve an upper bound, never
supply a missing lower certificate. No archived witness is used.

A complete transfer over every orbit and first digit, together with the original
word check, yields EXACT minimum. Any unfinished context or skipped case gives
UNKNOWN with validated incumbents and its precise completed prefix. The main
analytic lower 7 is inherited separately from the saved-base argument and is not
used in transition pruning or representative selection. Controls retain their
own verified original basis incumbents. No positive search outcome is predicted.

## Independent controls and four corruptions

For cases 0,1,2 the checker independently enumerates ALL original integer words
in [-3,3]^n, including zero: 2401,49,2401 points respectively, total 4851. It
compares the minimum among nonzero words to the transfer and verifies minimum 3
in each case. This box is a complete reference because the original control
metric is 3I+T+T^T>=I and a basis word has energy 3. The two nonintegral embeddings
therefore test genuinely different membership/quotient presentations of the
same simple original metric. They are not claimed as hard SVP examples.

Only after validating the corresponding original certificate, reject these
fixed modifications; good-fixture assertions stay outside rejection catchers:

1. Change the acquired nonzero syndrome row in the index 5 control (change its
   first nonzero entry by 1 modulo 5), retaining the intersection/image evidence.
2. Omit the last nonzero quotient orbit in the index 17 control, retaining every
   other record. Full coverage of 17 classes must fail.
3. In the index 1 control's context with first digit +3, change the wrap term for
   terminal digit +3 and nonzero flag from −2*t0*tlast to +2*t0*tlast. That terminal
   is finite because no cost pruning occurs. Verify the actual nonzero difference
   before corrupting it; checking only the winning terminal is insufficient.
4. Report the all-zero physical/original path as an accepted minimum 0 in the
   index 1 control. The nonzero flag and original nonzero-word check must reject it.

Record rejection reasons and skipped prerequisites. No corruption triggers a
producer rerun or an independent optimizer. The main 32-dimensional box is
never exhaustively enumerated by the checker.

## Fixed allocation and operation limits

For alphabet bound A=7, prime index p and C quotient representatives, a literal
upper bound is C*n*2*p*A^3 transition offers per traversal and C*n*2*p*A²
stored cells. These are conservative shape bounds for one complete POSITIVE traversal, not
observed counts and not totals including corruption validation or the separate
4851-point original-box reference.

| Case | C | Transition-offer bound | Table-cell bound |
|---|---:|---:|---:|
| n4,index 1 | 1 | 2744 | 392 |
| n2,index 5 | 2 | 13720 | 1960 |
| n4,index 17 | 3 | 139944 | 19992 |
| n32,index 193 | 4 | 16946944 | 2420992 |
| Total | | 17103352 | 2443336 |

Fix a **20,000,000 transition-offer cap** for the complete producer, and the
same cap for the independent stream's transition checks. Count positive predecessor attainment/cell checks separately, at most the
displayed cell bound. The four targeted corruptions get a separate reserve of
at most 64 additional table-cell reads and 64 transition/closure comparisons;
they do not rerun a full table scan. All actual transition comparisons, including
that reserve, remain inside the same 20,000,000 checker cap. Syndrome/orbit
validation and the 4851 reference points have separately reported counters and
remain inside the 60s checker wall cap. This is not a cap on only retained
transitions. Also fix **32 MiB total published table
payload**: 12*2443336=29,320,032 bytes fits. Headers, JSON and logs have their own
reported sizes. Working arrays and one-context buffering are dimension-bounded;
no whole-graph edge list is constructed. The bound does not claim process RSS.

| Stage, including startup/imports | Proposed wall cap |
|---|---:|
| Input/control construction, provenance copy and exclusive seal | 10s, separate |
| Fresh matrix/intersection/quotient preparation | 10s |
| Producer C++ compilation | 15s |
| All four fixed transfers | 30s |
| Exact original-word readout | 5s |
| Independent checker, including its separate compilation and small boxes | 60s |
| Run after sealing, including all overhead | 130s |

The full allocation is at most 140s when the separate constructor/seal envelope
is included. These limits are proposals for review, not timing predictions.
Compilation uses separately frozen producer/checker sources, a recorded compiler
version and fixed optimization flags. Its cost is never hidden as setup.
No compilation, source import or arithmetic has occurred in preparing this text.

Containment uses ONE known outer process group. The outer controller starts
its panel driver in a new session; all phase processes, compiler drivers,
compiler/linker descendants and the independent native stream inherit that group
and may not detach. Preparation and original-word readout have no subprocesses;
the producer transfer is invoked directly. Compilation is synchronous, and the
checker must join its compiler/native children before successful return.

A stage timeout or launcher/wait exception ABORTS THE WHOLE OUTER RUN: retain a
best-effort atomic abort marker, start no later stage, and kill the known group.
The outer controller unconditionally kills that group in its final cleanup even
if the leader has already exited. It does not rely on registering a child PID
after Popen, and never kills only a Python launcher then continues to a checker.
A compiler failure also aborts, so no live compiler is left while inventory is
sampled. A normal producer operation-budget return is distinct: the native
producer has no children, and its completed prefix can be read and checked after
that process has been joined.

The pre-checker inventory is taken only on the normal path after all preceding
processes and their owned children have joined. Final/orphan inventory and outer
log hashes are acquired by the outer controller only after whole-group cleanup;
a timeout skips independent verification rather than racing an active writer.
These rules must be reflected in source review, including launch-failure paths.
No retry or second threshold/box/schedule follows an outcome. Partial output,
stopped counters, logs and all completed context files are preserved. Hard interruption can leave
unrecorded work after the last durable counter snapshot: wall time remains fully
charged, and counters are labeled a durable prefix rather than an exact total.
Any source/allocation/checker revision requires review before the one seal/run.

## Provenance, accounting and scope

Charge the saved canonical-embedding acquisition from its actual frozen process
and fixture records, plus its inherited original child acquisition envelope.
Record the later trace-square acquisition, power and index-four unsuccessful
runs separately as historical effort; do not silently erase them or add nested
intervals twice. The new transfer requires the saved B and original G',J, not
those earlier candidate rows or answers. After the fresh matrix identities and complete original-word certificate are
checked, a completed certificate establishes this fixed original minimum
unconditionally. The small-index/metric class does not imply an arbitrary-input
theorem.

Report all orbit visits, first digits, finite/unreachable layer cells, attempted
transitions, terminal/closure checks, tie and strict-update instrumentation,
verified original words, table bytes, explicit arithmetic-call counters and
recorded bit maxima. Producer relaxation-update counts are instrumentation;
certificate transitions/cells and quotient coverage are independently counted.
No FLINT/Fraction/library internal-operation counts are inferred from timings.

The operation extends existing separable canonical-ideal theta interfaces with
a nearest-neighbor metric, a retained last digit and exact twisted closure.
It does not rerun their old mains. Its O(C*n*p*A^3) work depends on the numerical
index and alphabet, not only their written bit lengths. It neither supplies an
arbitrary canonical embedding nor establishes the unrestricted global QP goal.
